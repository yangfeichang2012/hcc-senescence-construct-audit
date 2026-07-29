#!/usr/bin/env python3
"""Audit local core-model sources without reading expression or outcome data."""

from __future__ import annotations

import csv
import hashlib
import json
from itertools import combinations
from pathlib import Path


PROJECT = Path(__file__).resolve().parents[1]
VAULT = PROJECT.parents[2]
DATA = PROJECT / "data"
OUTPUTS = PROJECT / "outputs"
SOURCE_MANIFEST = DATA / "source_preflight_manifest.tsv"
REGISTRY = DATA / "core_model_registry.tsv"

EXPECTED_LOCAL_SIGNATURES = {
    "SenMayo": {
        "count": 125,
        "source_sha256": "812770a73c8864fc6b45e1cc7b9deabbb2e50a0fbee564aa1b4a219debb90bcd",
    },
    "ClassicalSs": {
        "count": 6,
        "source_sha256": "f96b0c151c317fb5db8c49c10479284140395e43dfb7617d6fdb84c72b77f8d2",
    },
    "HCCaging": {
        "count": 16,
        "source_sha256": "f96b0c151c317fb5db8c49c10479284140395e43dfb7617d6fdb84c72b77f8d2",
    },
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def verify_sources() -> list[dict]:
    results = []
    for row in read_tsv(SOURCE_MANIFEST):
        path = VAULT / row["relative_to_vault_path"]
        actual_bytes = path.stat().st_size if path.exists() else None
        actual_hash = sha256(path) if path.exists() else None
        status = (
            "PASS"
            if (
                path.exists()
                and str(actual_bytes) == row["bytes"]
                and actual_hash == row["sha256"]
            )
            else "FAIL"
        )
        results.append(
            {
                "source_id": row["source_id"],
                "path_exists": path.exists(),
                "expected_bytes": row["bytes"],
                "actual_bytes": "" if actual_bytes is None else actual_bytes,
                "expected_sha256": row["sha256"],
                "actual_sha256": "" if actual_hash is None else actual_hash,
                "status": status,
            }
        )
    return results


def locate_prj006_score_manifest() -> Path:
    matches = sorted(
        (VAULT / "projects" / "active").glob(
            "PRJ-2026-006-HCC*/data/score_manifest.tsv"
        )
    )
    if len(matches) != 1:
        raise RuntimeError(f"Expected one PRJ-2026-006 score manifest, found {matches}")
    return matches[0]


def audit_signatures() -> tuple[list[dict], dict[str, list[str]]]:
    rows = read_tsv(locate_prj006_score_manifest())
    by_signature: dict[str, list[dict[str, str]]] = {}
    for row in rows:
        by_signature.setdefault(row["signature"], []).append(row)

    audits = []
    genes_by_signature: dict[str, list[str]] = {}
    for signature, expected in EXPECTED_LOCAL_SIGNATURES.items():
        selected = sorted(
            by_signature.get(signature, []),
            key=lambda row: int(row["source_order"]),
        )
        genes = [row["gene"] for row in selected]
        genes_by_signature[signature] = genes
        source_hashes = sorted({row["source_file_sha256"] for row in selected})
        count_pass = len(genes) == expected["count"]
        duplicate_pass = len(genes) == len(set(genes))
        order_pass = [int(row["source_order"]) for row in selected] == list(
            range(1, len(selected) + 1)
        )
        source_pass = source_hashes == [expected["source_sha256"]]
        audits.append(
            {
                "model_id": signature,
                "observed_genes": len(genes),
                "expected_genes": expected["count"],
                "unique_genes": len(set(genes)),
                "source_hashes": "|".join(source_hashes),
                "count_status": "PASS" if count_pass else "FAIL",
                "duplicate_status": "PASS" if duplicate_pass else "FAIL",
                "order_status": "PASS" if order_pass else "FAIL",
                "source_status": "PASS" if source_pass else "FAIL",
                "overall_status": (
                    "PASS"
                    if count_pass and duplicate_pass and order_pass and source_pass
                    else "FAIL"
                ),
            }
        )
    return audits, genes_by_signature


def build_overlap(genes_by_signature: dict[str, list[str]]) -> list[dict]:
    rows = []
    for left, right in combinations(sorted(genes_by_signature), 2):
        left_set = set(genes_by_signature[left])
        right_set = set(genes_by_signature[right])
        overlap = sorted(left_set & right_set)
        union = left_set | right_set
        rows.append(
            {
                "model_left": left,
                "model_right": right,
                "n_left": len(left_set),
                "n_right": len(right_set),
                "n_overlap": len(overlap),
                "jaccard": f"{len(overlap) / len(union):.12g}",
                "overlap_genes": "|".join(overlap),
            }
        )
    return rows


def main() -> int:
    OUTPUTS.mkdir(parents=True, exist_ok=True)
    registry = read_tsv(REGISTRY)
    source_audit = verify_sources()
    signature_audit, genes_by_signature = audit_signatures()
    overlap = build_overlap(genes_by_signature)

    write_tsv(
        OUTPUTS / "source_integrity_audit.tsv",
        source_audit,
        [
            "source_id",
            "path_exists",
            "expected_bytes",
            "actual_bytes",
            "expected_sha256",
            "actual_sha256",
            "status",
        ],
    )
    write_tsv(
        OUTPUTS / "local_signature_audit.tsv",
        signature_audit,
        [
            "model_id",
            "observed_genes",
            "expected_genes",
            "unique_genes",
            "source_hashes",
            "count_status",
            "duplicate_status",
            "order_status",
            "source_status",
            "overall_status",
        ],
    )
    write_tsv(
        OUTPUTS / "local_signature_overlap.tsv",
        overlap,
        [
            "model_left",
            "model_right",
            "n_left",
            "n_right",
            "n_overlap",
            "jaccard",
            "overlap_genes",
        ],
    )
    source_pass = all(row["status"] == "PASS" for row in source_audit)
    signature_pass = all(
        row["overall_status"] == "PASS" for row in signature_audit
    )
    freeze_by_model = {row["model_id"]: row["freeze_status"] for row in registry}
    summary = {
        "project_id": "PRJ-2026-008",
        "phase": "core-model-source-preflight",
        "source_integrity": "PASS" if source_pass else "FAIL",
        "local_signature_integrity": "PASS" if signature_pass else "FAIL",
        "core_model_status": {
            "SenCID": freeze_by_model["SenCID"],
            "SenMayo": freeze_by_model["SenMayo"],
            "SenePy": freeze_by_model["SenePy"],
        },
        "supportive_model_status": {
            "ClassicalSs": freeze_by_model["ClassicalSs"]
        },
        "core_models_execution_locked": 1,
        "core_models_planned": 3,
        "protocol_freeze_status": "NOT_FROZEN_SOURCE_GATES_OPEN",
        "ready_for_expression_scoring": False,
        "expression_values_read": False,
        "outcome_values_read": False,
        "new_composite_score_created": False,
    }
    (OUTPUTS / "core_model_preflight_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    return 0 if source_pass and signature_pass else 1


if __name__ == "__main__":
    raise SystemExit(main())


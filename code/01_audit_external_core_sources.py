#!/usr/bin/env python3
"""Audit external core-model sources without reading HCC expression or outcomes.

The script deliberately avoids importing SenePy or unpickling its packaged
objects.  It audits the publication branch from git metadata and clear-text
supplementary CSV files only.
"""

from __future__ import annotations

import ast
import csv
import hashlib
import importlib.util
import json
import re
import subprocess
from collections import defaultdict
from pathlib import Path
from typing import Iterable


PROJECT = Path(__file__).resolve().parents[1]
ROOT = Path(__file__).resolve().parents[4]
OUTPUTS = PROJECT / "outputs"
SENEPY = ROOT / "raw" / "code" / "PRJ-2026-008" / "SenePy-publication"
HGNC = (
    ROOT
    / "raw"
    / "gene-sets"
    / "PRJ-2026-008"
    / "HGNC"
    / "hgnc_complete_set_2026-07-28.txt"
)
SCORE_MANIFEST = (
    ROOT
    / "projects"
    / "active"
    / "PRJ-2026-006-HCC肿瘤-癌旁衰老极性与复发时间的跨队列验证"
    / "data"
    / "score_manifest.tsv"
)
SENMAYO_SCORER = PROJECT / "code" / "02_score_senmayo_rank_v1.py"
SENMAYO_SELF_TEST = OUTPUTS / "senmayo_rank_v1_self_test.json"
SENCID_PUBMED = (
    ROOT
    / "raw"
    / "metadata"
    / "PRJ-2026-008"
    / "SenCID-PubMed-38604170-esummary.json"
)
SENCID_GITHUB_SEARCH = (
    ROOT
    / "raw"
    / "metadata"
    / "PRJ-2026-008"
    / "SenCID-GitHub-repository-search.json"
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_tsv(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def git_value(*args: str) -> str:
    result = subprocess.run(
        ["git", "-C", str(SENEPY), *args],
        check=True,
        capture_output=True,
        text=True,
        encoding="utf-8",
    )
    return result.stdout.strip()


def parse_version(path: Path) -> str:
    match = re.search(
        r'(?m)^\s*version\s*=\s*["\']([^"\']+)["\']',
        path.read_text(encoding="utf-8"),
    )
    return match.group(1) if match else ""


def imported_modules(path: Path) -> list[str]:
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    modules: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            modules.update(alias.name.split(".")[0] for alias in node.names)
        elif isinstance(node, ast.ImportFrom) and node.module:
            modules.add(node.module.split(".")[0])
    return sorted(modules)


def csv_signature_inventory(
    path: Path, species: str, collection: str
) -> list[dict[str, object]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        header = next(csv.reader(handle))
    signatures = [name.strip() for name in header[1:] if name.strip()]
    rows: list[dict[str, object]] = []
    for name in signatures:
        lower = name.lower()
        rows.append(
            {
                "species": species,
                "collection": collection,
                "signature_name": name,
                "mentions_liver": str("liver" in lower).upper(),
                "mentions_hepatocyte": str("hepatocyte" in lower).upper(),
                "mentions_macrophage_or_kupffer": str(
                    "macrophage" in lower or "kupffer" in lower
                ).upper(),
                "cleartext_source": path.relative_to(ROOT).as_posix(),
            }
        )
    return rows


def split_hgnc_symbols(value: str) -> Iterable[str]:
    for item in value.split("|"):
        item = item.strip()
        if item:
            yield item


def audit_senmayo_hgnc() -> tuple[list[dict[str, object]], dict[str, object]]:
    with SCORE_MANIFEST.open("r", encoding="utf-8-sig", newline="") as handle:
        manifest_rows = list(csv.DictReader(handle, delimiter="\t"))
    senmayo_rows = [row for row in manifest_rows if row["signature"] == "SenMayo"]

    approved: dict[str, dict[str, str]] = {}
    aliases: dict[str, set[str]] = defaultdict(set)
    previous: dict[str, set[str]] = defaultdict(set)
    with HGNC.open("r", encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["status"] != "Approved":
                continue
            symbol = row["symbol"]
            approved[symbol] = row
            for alias in split_hgnc_symbols(row["alias_symbol"]):
                aliases[alias].add(symbol)
            for old_symbol in split_hgnc_symbols(row["prev_symbol"]):
                previous[old_symbol].add(symbol)

    audited: list[dict[str, object]] = []
    for row in senmayo_rows:
        original = row["gene"]
        if original in approved:
            status = "PASS_APPROVED"
            candidates = [original]
        elif len(previous[original]) == 1:
            status = "PREVIOUS_SYMBOL_UNIQUE"
            candidates = sorted(previous[original])
        elif len(previous[original]) > 1:
            status = "PREVIOUS_SYMBOL_AMBIGUOUS"
            candidates = sorted(previous[original])
        elif len(aliases[original]) == 1:
            status = "ALIAS_SYMBOL_UNIQUE"
            candidates = sorted(aliases[original])
        elif len(aliases[original]) > 1:
            status = "ALIAS_SYMBOL_AMBIGUOUS"
            candidates = sorted(aliases[original])
        else:
            status = "UNRESOLVED"
            candidates = []

        audited.append(
            {
                "source_order": row["source_order"],
                "original_symbol": original,
                "audit_status": status,
                "approved_candidate_symbols": "|".join(candidates),
                "automatic_replacement": "NO",
                "analysis_rule": (
                    "PRESERVE_ORIGINAL; map only after platform audit when a "
                    "one-to-one approved target is required"
                ),
            }
        )

    counts: dict[str, int] = defaultdict(int)
    for row in audited:
        counts[str(row["audit_status"])] += 1
    summary = {
        "source_gene_count": len(audited),
        "unique_source_gene_count": len({row["original_symbol"] for row in audited}),
        "status_counts": dict(sorted(counts.items())),
        "hgnc_snapshot": HGNC.relative_to(ROOT).as_posix(),
        "hgnc_snapshot_sha256": sha256(HGNC),
        "silent_replacement_permitted": False,
    }
    return audited, summary


def main() -> None:
    OUTPUTS.mkdir(parents=True, exist_ok=True)

    critical = [
        SENEPY / "LICENSE",
        SENEPY / "README.md",
        SENEPY / "pyproject.toml",
        SENEPY / "senepy" / "pyproject.toml",
        SENEPY / "senepy" / "senepy" / "__init__.py",
        SENEPY / "senepy" / "senepy" / "load_hubs.py",
        SENEPY / "senepy" / "senepy" / "score_hub.py",
        SENEPY / "PAPER_CODE" / "sup_tables" / "human_cell_signatures.csv",
        SENEPY / "PAPER_CODE" / "sup_tables" / "human_cell_hub_signatures.csv",
        SENEPY / "PAPER_CODE" / "sup_tables" / "mouse_cell_signatures.csv",
        SENEPY / "PAPER_CODE" / "sup_tables" / "mouse_cell_hub_signatures.csv",
        SENEPY / "PAPER_CODE" / "sup_tables" / "universal_human.csv",
        SENEPY / "universal_signatures" / "Universal_human.txt",
        HGNC,
        SENMAYO_SCORER,
        SENMAYO_SELF_TEST,
        SENCID_PUBMED,
        SENCID_GITHUB_SEARCH,
    ]
    source_integrity = [
        {
            "source_id": path.name,
            "relative_path": path.relative_to(ROOT).as_posix(),
            "bytes": path.stat().st_size,
            "sha256": sha256(path),
        }
        for path in critical
    ]
    write_tsv(
        OUTPUTS / "external_source_integrity.tsv",
        source_integrity,
        ["source_id", "relative_path", "bytes", "sha256"],
    )

    signature_specs = [
        (
            SENEPY / "PAPER_CODE" / "sup_tables" / "human_cell_signatures.csv",
            "human",
            "cell_type",
        ),
        (
            SENEPY / "PAPER_CODE" / "sup_tables" / "human_cell_hub_signatures.csv",
            "human",
            "hub",
        ),
        (
            SENEPY / "PAPER_CODE" / "sup_tables" / "mouse_cell_signatures.csv",
            "mouse",
            "cell_type",
        ),
        (
            SENEPY / "PAPER_CODE" / "sup_tables" / "mouse_cell_hub_signatures.csv",
            "mouse",
            "hub",
        ),
    ]
    inventory: list[dict[str, object]] = []
    for path, species, collection in signature_specs:
        inventory.extend(csv_signature_inventory(path, species, collection))
    write_tsv(
        OUTPUTS / "senepy_signature_inventory.tsv",
        inventory,
        [
            "species",
            "collection",
            "signature_name",
            "mentions_liver",
            "mentions_hepatocyte",
            "mentions_macrophage_or_kupffer",
            "cleartext_source",
        ],
    )

    human = [row for row in inventory if row["species"] == "human"]
    mouse = [row for row in inventory if row["species"] == "mouse"]
    human_liver = [
        str(row["signature_name"]) for row in human if row["mentions_liver"] == "TRUE"
    ]
    human_hepatocyte = [
        str(row["signature_name"])
        for row in human
        if row["mentions_hepatocyte"] == "TRUE"
    ]
    mouse_hepatocyte = [
        str(row["signature_name"])
        for row in mouse
        if row["mentions_hepatocyte"] == "TRUE"
    ]

    runtime_modules = ["pandas", "numpy", "tqdm", "sympy", "anndata", "scanpy"]
    module_availability = {
        module: importlib.util.find_spec(module) is not None for module in runtime_modules
    }
    static_imports = sorted(
        set(
            imported_modules(SENEPY / "senepy" / "senepy" / "load_hubs.py")
            + imported_modules(SENEPY / "senepy" / "senepy" / "score_hub.py")
        )
    )
    senepy_summary = {
        "repository": "https://github.com/jaleesr/SenePy",
        "publication_branch_commit": git_value("rev-parse", "HEAD"),
        "publication_branch_commit_date": git_value(
            "show", "-s", "--format=%cI", "HEAD"
        ),
        "git_describe": git_value("describe", "--tags", "--always", "--dirty"),
        "worktree_status": git_value("status", "--porcelain") or "CLEAN",
        "root_pyproject_version": parse_version(SENEPY / "pyproject.toml"),
        "nested_package_version": parse_version(SENEPY / "senepy" / "pyproject.toml"),
        "license_declared": "MIT",
        "license_sha256": sha256(SENEPY / "LICENSE"),
        "audit_method": "cleartext CSV and source inspection; no pickle execution",
        "human_cell_type_signature_count": sum(
            row["species"] == "human" and row["collection"] == "cell_type"
            for row in inventory
        ),
        "human_hub_signature_count": sum(
            row["species"] == "human" and row["collection"] == "hub"
            for row in inventory
        ),
        "mouse_cell_type_signature_count": sum(
            row["species"] == "mouse" and row["collection"] == "cell_type"
            for row in inventory
        ),
        "mouse_hub_signature_count": sum(
            row["species"] == "mouse" and row["collection"] == "hub"
            for row in inventory
        ),
        "human_liver_named_signatures": human_liver,
        "human_hepatocyte_named_signatures": human_hepatocyte,
        "mouse_hepatocyte_named_signatures": mouse_hepatocyte,
        "human_hcc_malignant_hepatocyte_applicability": (
            "NOT_APPLICABLE: no human hepatocyte signature in publication tables"
        ),
        "human_liver_macrophage_applicability": (
            "CONDITIONAL: single-cell myeloid/Kupffer compartment only"
        ),
        "mouse_hepatocyte_applicability": (
            "CONDITIONAL: cross-species perturbation sensitivity only"
        ),
        "static_imports_in_core_source": static_imports,
        "runtime_module_availability": module_availability,
        "runtime_smoke_test": (
            "NOT_RUN_MISSING_DEPENDENCIES"
            if not all(module_availability.values())
            else "NOT_RUN_BY_SOURCE_AUDIT_DESIGN"
        ),
    }
    (OUTPUTS / "senepy_source_audit.json").write_text(
        json.dumps(senepy_summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )

    senmayo_rows, senmayo_summary = audit_senmayo_hgnc()
    write_tsv(
        OUTPUTS / "senmayo_hgnc_audit.tsv",
        senmayo_rows,
        [
            "source_order",
            "original_symbol",
            "audit_status",
            "approved_candidate_symbols",
            "automatic_replacement",
            "analysis_rule",
        ],
    )
    (OUTPUTS / "senmayo_hgnc_summary.json").write_text(
        json.dumps(senmayo_summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )

    gate_summary = {
        "project_id": "PRJ-2026-008",
        "audit_date": "2026-07-28",
        "expression_or_outcome_read": False,
        "SenCID": {
            "doi": "10.1016/j.cmet.2024.03.009",
            "pmid": "38604170",
            "paper_identity_verified": True,
            "public_executable_author_code_or_weights_located": False,
            "repository_search_result_under_authorized_query": json.loads(
                SENCID_GITHUB_SEARCH.read_text(encoding="utf-8")
            )["total_count"],
            "license_located": False,
            "execution_status": "SOURCE_BLOCKED_NON_EXECUTABLE_CURRENTLY",
            "rule": "Do not reconstruct, retrain, or invent a surrogate SenCID model.",
        },
        "SenMayo": {
            "doi": "10.1038/s41467-022-32552-1",
            "source_gene_count": senmayo_summary["source_gene_count"],
            "hgnc_status_counts": senmayo_summary["status_counts"],
            "role": "PRIMARY_EXECUTABLE_HUMAN_HCC_MODEL",
            "scoring_status": (
                "PROJECT_DEFINED_RANK_SCORE; the paper supplies a gene set and "
                "GSEA validation, not this exact single-sample implementation"
            ),
            "scoring_code_sha256": sha256(SENMAYO_SCORER),
            "synthetic_smoke_test": json.loads(
                SENMAYO_SELF_TEST.read_text(encoding="utf-8")
            )["self_test"],
        },
        "SenePy": {
            "doi": "10.1038/s41467-025-57047-7",
            "commit": senepy_summary["publication_branch_commit"],
            "human_hepatocyte_signature_count": len(human_hepatocyte),
            "role": (
                "HUMAN_LIVER_MACROPHAGE_SC_ONLY; mouse hepatocyte cross-species "
                "sensitivity; not a human malignant-hepatocyte core model"
            ),
        },
        "core_model_gate": {
            "source_specification_locked": True,
            "human_hcc_malignant_primary_available": True,
            "second_independent_human_hcc_malignant_model_available": False,
            "multi_model_malignant_cell_core_gate": "OPEN_NOT_CLOSED",
            "ready_for_hcc_expression_scoring": False,
            "decision": "MODIFY_HOLD",
        },
    }
    (OUTPUTS / "core_source_gate_summary.json").write_text(
        json.dumps(gate_summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )

    print(json.dumps(gate_summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

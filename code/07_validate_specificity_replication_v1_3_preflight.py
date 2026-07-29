#!/usr/bin/env python3
"""Independent structural consistency checks for v1.3 preflight outputs."""

from __future__ import annotations

import csv
import hashlib
import json
from collections import Counter
from pathlib import Path


PROJECT = Path(__file__).resolve().parents[1]
ROOT = Path(__file__).resolve().parents[4]
DATA = PROJECT / "data"
OUTPUT = PROJECT / "outputs" / "specificity_replication_v1_3_preflight"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest().upper()


def require(condition: bool, message: str) -> None:
    if not condition:
        raise RuntimeError(message)


def main() -> None:
    downloads = read_tsv(DATA / "specificity_replication_v1_3_download_manifest.tsv")
    samples = read_tsv(OUTPUT / "sample_mapping.tsv")
    datasets = read_tsv(OUTPUT / "dataset_preflight.tsv")
    coverage = read_tsv(OUTPUT / "coverage.tsv")
    diagnostics = read_tsv(OUTPUT / "coverage_diagnostics.tsv")
    contrasts = read_tsv(DATA / "specificity_replication_v1_3_contrast_manifest.tsv")
    decision = json.loads(
        (OUTPUT / "preflight_decision.json").read_text(encoding="utf-8")
    )

    for row in downloads:
        path = ROOT / row["relative_path"]
        require(path.stat().st_size == int(row["bytes"]), f"Size mismatch: {path}")
        require(sha256_file(path) == row["sha256"], f"Hash mismatch: {path}")

    expected_groups = {
        ("GSE153123", "control"): 3,
        ("GSE153123", "RB7LP"): 3,
        ("GSE17546", "G11_immortal"): 3,
        ("GSE17546", "G12_senescent"): 3,
        ("GSE17546", "C1_immortal"): 3,
        ("GSE17546", "C3_senescent"): 3,
        ("GSE61110", "etoposide_0uM"): 1,
        ("GSE61110", "etoposide_10uM"): 1,
        ("GSE61110", "etoposide_100uM"): 1,
        ("GSE162175", "growing_control"): 4,
        ("GSE162175", "quiescence"): 4,
        ("GSE162175", "doxorubicin_senescence"): 4,
        ("GSE162175", "etoposide_senescence"): 4,
        ("GSE162175", "palbociclib_senescence"): 4,
        ("GSE162175", "irradiation_senescence"): 4,
        ("GSE162175", "RAS_OIS"): 4,
        ("GSE162175", "RAS_negative_control"): 4,
    }
    observed_groups = Counter(
        (row["dataset"], row["treatment_group"]) for row in samples
    )
    require(len(samples) == 53, "Sample mapping row count is not 53.")
    require(observed_groups == expected_groups, "Sample group mapping mismatch.")
    require(len({(row["dataset"], row["matrix_sample_id"]) for row in samples}) == 53,
            "Matrix sample identifiers are not unique within dataset.")
    require(all(row["organism"] == "Homo sapiens" for row in samples),
            "Non-human sample found.")

    require(len(datasets) == 4, "Dataset preflight row count is not 4.")
    require(all(row["species_gate"] == "PASS" for row in datasets),
            "Species gate failure.")
    require(all(row["sample_mapping_gate"] == "PASS" for row in datasets),
            "Sample mapping gate failure.")
    require(all(row["normalization_gate"] == "PASS" for row in datasets),
            "Normalization gate failure.")

    expected_coverage = {
        ("GSE153123", "hUSI_rawrho_v1"): (12235, "PASS"),
        ("GSE153123", "SenMayo_rank_v1"): (96, "FAIL"),
        ("GSE17546", "hUSI_rawrho_v1"): (12969, "PASS"),
        ("GSE17546", "SenMayo_rank_v1"): (125, "PASS"),
        ("GSE61110", "hUSI_rawrho_v1"): (12816, "PASS"),
        ("GSE61110", "SenMayo_rank_v1"): (122, "PASS"),
        ("GSE162175", "hUSI_rawrho_v1"): (13045, "PASS"),
        ("GSE162175", "SenMayo_rank_v1"): (118, "PASS"),
    }
    observed_coverage = {
        (row["dataset"], row["model_id"]): (
            int(row["genes_present"]),
            row["coverage_gate"],
        )
        for row in coverage
    }
    require(observed_coverage == expected_coverage, "Coverage table mismatch.")
    gse153_senmayo = next(
        row
        for row in diagnostics
        if row["dataset"] == "GSE153123"
        and row["model_id"] == "SenMayo_rank_v1"
    )
    require(
        int(gse153_senmayo["model_genes_on_platform_or_reference"]) == 123
        and int(gse153_senmayo["model_genes_in_processed_matrix"]) == 96
        and int(
            gse153_senmayo[
                "present_on_platform_but_absent_after_processing_count"
            ]
        )
        == 27,
        "GSE153123 SenMayo coverage diagnosis mismatch.",
    )

    require(len(contrasts) == 13, "Frozen contrast count is not 13.")
    require(
        sum(row["inferential_status"].startswith("INFERENTIAL") for row in contrasts)
        == 7,
        "Inferential/descriptive contrast partition mismatch.",
    )
    require(
        decision["decision"]
        == "MODIFY_GO_FOR_TIERED_RESULT_BLIND_V1_3_SCORE_PROTOCOL_FREEZE",
        "Unexpected preflight decision.",
    )
    require(decision["model_scores_computed"] is False, "Score flag is not false.")
    require(
        decision["groupwise_expression_or_score_direction_viewed"] is False,
        "Result-blind flag is not false.",
    )
    forbidden_outputs = [
        path
        for path in OUTPUT.iterdir()
        if "score" in path.name.lower() or "effect" in path.name.lower()
    ]
    require(not forbidden_outputs, "Unexpected score/effect output exists.")

    result = {
        "project_id": "PRJ-2026-008",
        "protocol_id": "PRJ008_SPECIFICITY_REPLICATION_GATE_V1_3",
        "validation_scope": "independent_structural_consistency_only",
        "download_hashes": "PASS",
        "sample_rows": len(samples),
        "sample_group_mapping": "PASS",
        "dataset_rows": len(datasets),
        "coverage_rows": len(coverage),
        "coverage_consistency": "PASS",
        "frozen_contrasts": len(contrasts),
        "inferential_contrasts": 7,
        "descriptive_contrasts": 6,
        "no_score_or_effect_outputs": "PASS",
        "validation": "PASS",
    }
    (OUTPUT / "independent_validation.json").write_text(
        json.dumps(result, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

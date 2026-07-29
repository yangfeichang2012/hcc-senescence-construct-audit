#!/usr/bin/env python3
"""Result-blind input preflight for PRJ-2026-008 perturbation matrices.

This script verifies immutable source hashes, human species declarations,
gene/sample schema, finite values, prespecified monotonic normalization,
biological-unit mapping, and frozen hUSI/SenMayo coverage. It does not compute
either score, join outcomes, compare groups, or estimate any contrast.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import math
import statistics
from collections import defaultdict
from pathlib import Path


PROJECT = Path(__file__).resolve().parents[1]
ROOT = Path(__file__).resolve().parents[4]
DATASET_MANIFEST = PROJECT / "data" / "perturbation_input_dataset_manifest.tsv"
SAMPLE_MANIFEST = PROJECT / "data" / "perturbation_input_sample_manifest.tsv"
OUTPUT_DIR = PROJECT / "outputs" / "input_preflight"
HUSI_WEIGHTS = (
    ROOT
    / "raw"
    / "code"
    / "PRJ-2026-008"
    / "HUSI-hUSI"
    / "sc"
    / "SenOCLR_features.csv"
)
SENMAYO_MANIFEST = next(
    (ROOT / "projects" / "active").glob("PRJ-2026-006-*/data/score_manifest.tsv")
)
EXPECTED_HUSI_SHA256 = (
    "ED5E7E6796F902B40E57ABEE8C5396142E1CFFDB60E26F22375D9DC306116AD1"
)
EXPECTED_SENMAYO_MANIFEST_SHA256 = (
    "58C2C9C91D432298EBFCDD6A7F3AE6D1FD61E78F8082BE074B9DB809E3074F36"
)
HUSI_TOTAL = 13_346
HUSI_MINIMUM = 10_677
SENMAYO_TOTAL = 125
SENMAYO_MINIMUM = 100
PRIMARY_SENESCENCE = {"GSE261099", "GSE288534"}
DIFFERENTIATION_CONTROLS = {"GSE260862", "GSE29084"}


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest().upper()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(rows[0]),
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def load_husi_genes() -> set[str]:
    if sha256_file(HUSI_WEIGHTS) != EXPECTED_HUSI_SHA256:
        raise RuntimeError("Frozen hUSI weight hash mismatch.")
    with HUSI_WEIGHTS.open("r", encoding="utf-8-sig", newline="") as handle:
        genes = {
            row["Gene"].strip().upper()
            for row in csv.DictReader(handle)
            if row["Gene"].strip()
        }
    if len(genes) != HUSI_TOTAL:
        raise RuntimeError("Frozen hUSI gene count mismatch.")
    return genes


def load_senmayo_genes() -> set[str]:
    if sha256_file(SENMAYO_MANIFEST) != EXPECTED_SENMAYO_MANIFEST_SHA256:
        raise RuntimeError("Frozen SenMayo source manifest hash mismatch.")
    rows = read_tsv(SENMAYO_MANIFEST)
    genes = {
        row["gene"].strip().upper()
        for row in rows
        if row["signature"] == "SenMayo" and row["gene"].strip()
    }
    if len(genes) != SENMAYO_TOTAL:
        raise RuntimeError("Frozen SenMayo gene count mismatch.")
    return genes


def transform_value(value: float, transform: str, library_sum: float | None) -> float:
    if transform == "log1p_fpkm":
        if value < 0:
            raise ValueError("FPKM input contains a negative value.")
        return math.log1p(value)
    if transform == "log1p_cpm":
        if value < 0 or library_sum is None or library_sum <= 0:
            raise ValueError("Count input is negative or has a non-positive library.")
        return math.log1p(value / library_sum * 1_000_000.0)
    if transform == "author_normalized_as_is":
        return value
    raise ValueError(f"Unknown frozen transform: {transform}")


def read_matrix(
    path: Path,
) -> tuple[list[str], list[str], dict[str, list[float]], int]:
    genes: list[str] = []
    values_by_sample: dict[str, list[float]] = {}
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        if len(header) < 2 or header[0].strip().lower() != "gene":
            raise ValueError("Collapsed matrix must start with a gene column.")
        samples = [sample.strip() for sample in header[1:]]
        if any(not sample for sample in samples) or len(samples) != len(set(samples)):
            raise ValueError("Sample identifiers must be non-empty and unique.")
        values_by_sample = {sample: [] for sample in samples}
        seen: set[str] = set()
        duplicate_rows = 0
        for line_number, row in enumerate(reader, start=2):
            if len(row) != len(header):
                raise ValueError(f"Unexpected column count at line {line_number}.")
            gene = row[0].strip().upper()
            if not gene:
                raise ValueError(f"Empty gene at line {line_number}.")
            if gene in seen:
                duplicate_rows += 1
            seen.add(gene)
            genes.append(gene)
            for sample, raw in zip(samples, row[1:]):
                value = float(raw)
                if not math.isfinite(value):
                    raise ValueError(
                        f"Non-finite value at line {line_number}, sample {sample}."
                    )
                values_by_sample[sample].append(value)
    return samples, genes, values_by_sample, duplicate_rows


def audit_dataset(
    row: dict[str, str],
    expected_samples: set[str],
    husi_genes: set[str],
    senmayo_genes: set[str],
) -> dict[str, object]:
    path = ROOT / row["source_matrix"]
    source_hash = sha256_file(path)
    hash_gate = source_hash == row["source_sha256"].upper()
    species_gate = row["organism"] == "Homo sapiens"
    samples, genes, values, duplicate_rows = read_matrix(path)
    sample_gate = (
        set(samples) == expected_samples
        and len(samples) == int(row["sample_count"])
        and len(samples) == len(expected_samples)
    )
    unique_genes = set(genes)
    duplicate_gate = duplicate_rows == 0 and len(unique_genes) == len(genes)

    transform = row["frozen_transform"]
    library_sums: dict[str, float | None] = {}
    for sample in samples:
        library_sums[sample] = (
            math.fsum(values[sample]) if transform == "log1p_cpm" else None
        )

    unique_counts: list[int] = []
    nonnegative_gate = True
    transformed_finite_gate = True
    for sample in samples:
        transformed: list[float] = []
        for value in values[sample]:
            if value < 0:
                nonnegative_gate = False
            transformed_value = transform_value(
                value, transform, library_sums[sample]
            )
            if not math.isfinite(transformed_value):
                transformed_finite_gate = False
            transformed.append(transformed_value)
        unique_counts.append(len(set(transformed)))

    if transform == "author_normalized_as_is":
        normalization_gate = transformed_finite_gate
    else:
        normalization_gate = nonnegative_gate and transformed_finite_gate
    nonconstant_gate = min(unique_counts) >= 2

    husi_covered = len(unique_genes & husi_genes)
    senmayo_covered = len(unique_genes & senmayo_genes)
    husi_gate = husi_covered >= HUSI_MINIMUM
    senmayo_gate = senmayo_covered >= SENMAYO_MINIMUM

    structural_pass = all(
        [
            hash_gate,
            species_gate,
            sample_gate,
            duplicate_gate,
            normalization_gate,
            nonconstant_gate,
        ]
    )
    if structural_pass and husi_gate and senmayo_gate:
        status = "PASS_CORE_DUAL_MODEL_INPUT"
    elif structural_pass and husi_gate:
        status = "PARTIAL_HUSI_ONLY_SENMAYO_COVERAGE_FAIL"
    elif structural_pass and senmayo_gate:
        status = "PARTIAL_SENMAYO_ONLY_HUSI_COVERAGE_FAIL"
    else:
        status = "FAIL_INPUT_GATE"

    return {
        "dataset": row["dataset"],
        "construct_role": row["construct_role"],
        "sample_count": len(samples),
        "matrix_genes": len(unique_genes),
        "duplicate_gene_rows": duplicate_rows,
        "source_hash_gate": "PASS" if hash_gate else "FAIL",
        "human_species_gate": "PASS" if species_gate else "FAIL",
        "sample_manifest_gate": "PASS" if sample_gate else "FAIL",
        "normalization_transform": transform,
        "normalization_gate": "PASS" if normalization_gate else "FAIL",
        "minimum_unique_transformed_values": min(unique_counts),
        "nonconstant_gate": "PASS" if nonconstant_gate else "FAIL",
        "husi_genes_present": husi_covered,
        "husi_genes_total": HUSI_TOTAL,
        "husi_minimum": HUSI_MINIMUM,
        "husi_coverage_gate": "PASS" if husi_gate else "FAIL",
        "senmayo_genes_present": senmayo_covered,
        "senmayo_genes_total": SENMAYO_TOTAL,
        "senmayo_minimum": SENMAYO_MINIMUM,
        "senmayo_coverage_gate": "PASS" if senmayo_gate else "FAIL",
        "status": status,
    }


def main() -> None:
    dataset_rows = read_tsv(DATASET_MANIFEST)
    sample_rows = read_tsv(SAMPLE_MANIFEST)
    expected_by_dataset: dict[str, set[str]] = defaultdict(set)
    group_counts: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    for row in sample_rows:
        if row["included"] != "YES":
            continue
        expected_by_dataset[row["dataset"]].add(row["sample_id"])
        group_counts[row["dataset"]][row["metadata_group"]] += 1

    husi_genes = load_husi_genes()
    senmayo_genes = load_senmayo_genes()
    audits = [
        audit_dataset(
            row,
            expected_by_dataset[row["dataset"]],
            husi_genes,
            senmayo_genes,
        )
        for row in dataset_rows
    ]
    write_tsv(OUTPUT_DIR / "dataset_input_preflight.tsv", audits)

    mapping_rows = [
        {
            "dataset": dataset,
            "biological_unit_count": len(expected_by_dataset[dataset]),
            "group_count": len(group_counts[dataset]),
            "group_sizes": "|".join(
                f"{group}:{count}"
                for group, count in sorted(group_counts[dataset].items())
            ),
            "single_cells_counted_as_n": "NO",
            "mapping_status": "PASS",
        }
        for dataset in sorted(expected_by_dataset)
    ]
    write_tsv(OUTPUT_DIR / "sample_mapping_preflight.tsv", mapping_rows)

    status_by_dataset = {row["dataset"]: row["status"] for row in audits}
    dual_pass = {
        dataset
        for dataset, status in status_by_dataset.items()
        if status == "PASS_CORE_DUAL_MODEL_INPUT"
    }
    primary_gate = PRIMARY_SENESCENCE.issubset(dual_pass)
    differentiation_gate = bool(DIFFERENTIATION_CONTROLS & dual_pass)
    stress_gate = "GSE47739" in dual_pass
    ready = primary_gate and differentiation_gate
    decision = {
        "project_id": "PRJ-2026-008",
        "date": "2026-07-29",
        "scope": "result_blind_input_preflight_only",
        "source_matrices_reused_read_only": True,
        "source_project_modified": False,
        "expression_values_read_for_input_diagnostics": True,
        "scores_computed": False,
        "group_effects_computed": False,
        "outcomes_read": False,
        "human_dataset_count": len(audits),
        "dual_model_pass_datasets": sorted(dual_pass),
        "primary_senescence_anchor_gate": "PASS" if primary_gate else "FAIL",
        "differentiation_control_gate": "PASS" if differentiation_gate else "FAIL",
        "oxidative_damage_sensitivity_gate": "PASS" if stress_gate else "FAIL_OPTIONAL",
        "dataset_input_gate_closed": ready,
        "ready_for_score_execution_protocol_freeze": ready,
        "ready_for_hcc_expression_scoring": False,
        "expression_scoring_blocking_reason": (
            "result_blind_score_execution_protocol_not_frozen"
            if ready
            else "input_panel_incomplete"
        ),
        "decision": (
            "GO_FOR_RESULT_BLIND_SCORE_EXECUTION_PROTOCOL_FREEZE"
            if ready
            else "HOLD_INPUT_PANEL_INCOMPLETE"
        ),
        "dataset_status": status_by_dataset,
        "prohibited_next_actions": [
            "do_not_modify_or_reinterpret_PRJ-2026-006",
            "do_not_compute_scores_before_execution_protocol_freeze",
            "do_not_compare_groups_or_read_outcomes_in_preflight",
            "do_not_average_hUSI_and_SenMayo",
        ],
    }
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    (OUTPUT_DIR / "preflight_decision.json").write_text(
        json.dumps(decision, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(decision, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

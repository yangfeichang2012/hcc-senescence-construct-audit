#!/usr/bin/env python3
"""Frozen hUSI raw-Spearman scorer for PRJ-2026-008.

Input is a tab-delimited gene-by-biological-unit matrix. The first column is a
human HGNC gene symbol; remaining columns are samples, biological replicates,
or donor × cell-type pseudobulks. Values must already be normalized.

This project transport implementation preserves the author model's fixed signed
OCLR weights and Spearman similarity, but deliberately does not apply
within-dataset min-max scaling, SSE thresholding, or GMM classification.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import statistics
import sys
from collections import defaultdict
from pathlib import Path


PROJECT = Path(__file__).resolve().parents[1]
ROOT = Path(__file__).resolve().parents[4]
DEFAULT_WEIGHTS = (
    ROOT
    / "raw"
    / "code"
    / "PRJ-2026-008"
    / "HUSI-hUSI"
    / "sc"
    / "SenOCLR_features.csv"
)
MODEL_ID = "hUSI_rawrho_v1"
MODEL_VERSION = "1.0.0"
EXPECTED_WEIGHT_SHA256 = (
    "ED5E7E6796F902B40E57ABEE8C5396142E1CFFDB60E26F22375D9DC306116AD1"
)
EXPECTED_WEIGHT_GENES = 13_346
MIN_COVERAGE_FRACTION = 0.80
MIN_GENES = math.ceil(EXPECTED_WEIGHT_GENES * MIN_COVERAGE_FRACTION)
ALLOWED_LEVELS = {
    "bulk_log_normalized",
    "biological_replicate_log_normalized",
    "donor_celltype_pseudobulk_log_normalized",
}


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest().upper()


def load_weights(path: Path) -> dict[str, float]:
    if sha256_file(path) != EXPECTED_WEIGHT_SHA256:
        raise ValueError("hUSI weight file SHA-256 does not match the frozen source.")

    weights: dict[str, float] = {}
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        required = {"Gene", "Weight"}
        if reader.fieldnames is None or not required.issubset(reader.fieldnames):
            raise ValueError("Weight file must contain Gene and Weight columns.")
        for line_number, row in enumerate(reader, start=2):
            gene = row["Gene"].strip().upper()
            if not gene:
                raise ValueError(f"Weight line {line_number} has an empty gene.")
            if gene in weights:
                raise ValueError(f"Weight gene {gene} is duplicated.")
            try:
                weight = float(row["Weight"])
            except ValueError as exc:
                raise ValueError(
                    f"Weight line {line_number} has a non-numeric value."
                ) from exc
            if not math.isfinite(weight) or weight == 0.0:
                raise ValueError(
                    f"Weight line {line_number} must be finite and non-zero."
                )
            direction = (row.get("Derection") or row.get("Direction") or "").strip()
            if direction == "Positive" and weight < 0:
                raise ValueError(f"Weight direction mismatch for {gene}.")
            if direction == "Negative" and weight > 0:
                raise ValueError(f"Weight direction mismatch for {gene}.")
            weights[gene] = weight

    if len(weights) != EXPECTED_WEIGHT_GENES:
        raise ValueError(
            f"Frozen hUSI source must contain {EXPECTED_WEIGHT_GENES} unique genes."
        )
    return weights


def average_ranks(values: list[float]) -> list[float]:
    """Return one-based average ranks with deterministic tie handling."""
    order = sorted(range(len(values)), key=lambda index: (values[index], index))
    ranks = [0.0] * len(values)
    start = 0
    while start < len(order):
        end = start + 1
        while end < len(order) and values[order[end]] == values[order[start]]:
            end += 1
        mean_rank = ((start + 1) + end) / 2.0
        for position in range(start, end):
            ranks[order[position]] = mean_rank
        start = end
    return ranks


def pearson_correlation(left: list[float], right: list[float]) -> float:
    if len(left) != len(right) or len(left) < 2:
        raise ValueError("Correlation vectors must have the same length of at least two.")
    left_mean = statistics.fmean(left)
    right_mean = statistics.fmean(right)
    left_centered = [value - left_mean for value in left]
    right_centered = [value - right_mean for value in right]
    numerator = math.fsum(
        a_value * b_value
        for a_value, b_value in zip(left_centered, right_centered)
    )
    left_ss = math.fsum(value * value for value in left_centered)
    right_ss = math.fsum(value * value for value in right_centered)
    denominator = math.sqrt(left_ss * right_ss)
    if denominator == 0.0:
        raise ValueError("Spearman correlation is undefined for a constant vector.")
    return numerator / denominator


def spearman_correlation(left: list[float], right: list[float]) -> float:
    return pearson_correlation(average_ranks(left), average_ranks(right))


def collapse_duplicate_genes(
    genes: list[str], sample_values: dict[str, list[float]]
) -> tuple[list[str], dict[str, list[float]], int]:
    positions: dict[str, list[int]] = defaultdict(list)
    for index, gene in enumerate(genes):
        positions[gene.strip().upper()].append(index)

    collapsed_genes = sorted(positions)
    collapsed: dict[str, list[float]] = {}
    for sample, values in sample_values.items():
        collapsed[sample] = [
            statistics.median(values[index] for index in positions[gene])
            for gene in collapsed_genes
        ]
    duplicate_rows = len(genes) - len(collapsed_genes)
    return collapsed_genes, collapsed, duplicate_rows


def read_matrix(path: Path) -> tuple[list[str], dict[str, list[float]]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        if len(header) < 2:
            raise ValueError("Matrix must contain a gene column and at least one sample.")
        samples = [name.strip() for name in header[1:]]
        if any(not name for name in samples) or len(samples) != len(set(samples)):
            raise ValueError("Sample names must be non-empty and unique.")

        genes: list[str] = []
        values: dict[str, list[float]] = {sample: [] for sample in samples}
        for line_number, row in enumerate(reader, start=2):
            if len(row) != len(header):
                raise ValueError(f"Line {line_number} has an unexpected column count.")
            gene = row[0].strip().upper()
            if not gene:
                raise ValueError(f"Line {line_number} has an empty gene symbol.")
            genes.append(gene)
            for sample, raw in zip(samples, row[1:]):
                try:
                    value = float(raw)
                except ValueError as exc:
                    raise ValueError(
                        f"Line {line_number}, sample {sample}: non-numeric value."
                    ) from exc
                if not math.isfinite(value):
                    raise ValueError(
                        f"Line {line_number}, sample {sample}: non-finite value."
                    )
                values[sample].append(value)
    return genes, values


def score_matrix(
    genes: list[str],
    sample_values: dict[str, list[float]],
    weights: dict[str, float],
) -> tuple[list[dict[str, object]], dict[str, object]]:
    genes, sample_values, duplicate_rows = collapse_duplicate_genes(
        genes, sample_values
    )
    index = {gene: position for position, gene in enumerate(genes)}
    available = [gene for gene in weights if gene in index]
    if len(available) < MIN_GENES:
        raise ValueError(
            f"hUSI coverage {len(available)}/{EXPECTED_WEIGHT_GENES} is below "
            f"the frozen minimum {MIN_GENES}/{EXPECTED_WEIGHT_GENES}."
        )

    weight_values = [weights[gene] for gene in available]
    results: list[dict[str, object]] = []
    sample_diagnostics: list[dict[str, object]] = []
    for sample, values in sample_values.items():
        expression = [values[index[gene]] for gene in available]
        score = spearman_correlation(weight_values, expression)
        unique_values = len(set(expression))
        tied_fraction = 1.0 - (unique_values / len(expression))
        results.append(
            {
                "sample_id": sample,
                "model_id": MODEL_ID,
                "score": f"{score:.12g}",
                "direction": "higher_more_hUSI_similarity",
                "weight_genes_present": len(available),
                "weight_genes_total": EXPECTED_WEIGHT_GENES,
                "coverage_fraction": f"{len(available) / EXPECTED_WEIGHT_GENES:.12g}",
                "unique_expression_values": unique_values,
                "expression_tied_fraction": f"{tied_fraction:.12g}",
            }
        )
        sample_diagnostics.append(
            {
                "sample_id": sample,
                "unique_expression_values": unique_values,
                "expression_tied_fraction": tied_fraction,
            }
        )

    audit = {
        "model_id": MODEL_ID,
        "model_version": MODEL_VERSION,
        "implementation_origin": "PRJ-2026-008 transport implementation",
        "author_exact_complete_output": False,
        "author_core_similarity_preserved": True,
        "formula": (
            "Spearman correlation between normalized expression and fixed signed "
            "OCLR weights across available frozen hUSI genes"
        ),
        "author_dataset_minmax_applied": False,
        "sse_thresholding_applied": False,
        "gmm_classification_applied": False,
        "duplicate_gene_rule": "median expression per gene within biological unit",
        "missing_gene_rule": "intersection only; no imputation",
        "weight_gene_count": EXPECTED_WEIGHT_GENES,
        "weight_genes_present": len(available),
        "weight_genes_missing": [
            gene for gene in weights if gene not in index
        ],
        "minimum_weight_genes": MIN_GENES,
        "minimum_coverage_fraction": MIN_COVERAGE_FRACTION,
        "coverage_fraction": len(available) / EXPECTED_WEIGHT_GENES,
        "background_distinct_genes": len(genes),
        "duplicate_input_rows_collapsed": duplicate_rows,
        "sample_diagnostics": sample_diagnostics,
        "result_dependent_feature_selection": False,
        "hcc_retraining": False,
        "adaptive_thresholding": False,
    }
    return results, audit


def write_outputs(
    results: list[dict[str, object]],
    audit: dict[str, object],
    output_path: Path,
    audit_path: Path,
    matrix_level: str,
    weight_path: Path,
) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(results[0]),
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(results)
    audit["matrix_level"] = matrix_level
    audit["biological_unit_rule"] = (
        "Samples, experimental replicates, or donors are N; single cells are not N."
    )
    audit["weight_source"] = str(weight_path)
    audit["weight_sha256"] = sha256_file(weight_path)
    audit["scorer_sha256"] = sha256_file(Path(__file__))
    audit_path.parent.mkdir(parents=True, exist_ok=True)
    audit_path.write_text(
        json.dumps(audit, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )


def self_test(weights: dict[str, float], output_path: Path | None = None) -> None:
    genes = list(weights)
    weight_values = [weights[gene] for gene in genes]
    genes_with_duplicate = genes + [genes[0]]
    positive = weight_values + [weight_values[0]]
    negative = [-value for value in weight_values] + [-weight_values[0]]
    monotonic = [3.0 * value + 7.0 for value in weight_values]
    monotonic += [3.0 * weight_values[0] + 7.0]

    results, audit = score_matrix(
        genes_with_duplicate,
        {
            "perfect_positive": positive,
            "perfect_negative": negative,
            "positive_monotonic_transform": monotonic,
        },
        weights,
    )
    scores = {row["sample_id"]: float(row["score"]) for row in results}
    assert math.isclose(scores["perfect_positive"], 1.0, abs_tol=1e-12)
    assert math.isclose(scores["perfect_negative"], -1.0, abs_tol=1e-12)
    assert math.isclose(
        scores["positive_monotonic_transform"], 1.0, abs_tol=1e-12
    )
    assert audit["duplicate_input_rows_collapsed"] == 1
    assert average_ranks([1.0, 1.0, 2.0]) == [1.5, 1.5, 3.0]

    reversed_genes = list(reversed(genes))
    reversed_expression = [weights[gene] for gene in reversed_genes]
    reordered, _ = score_matrix(
        reversed_genes, {"reordered_input": reversed_expression}, weights
    )
    reordered_score = float(reordered[0]["score"])
    assert math.isclose(reordered_score, 1.0, abs_tol=1e-12)

    coverage_gate = "FAIL"
    try:
        insufficient = genes[: MIN_GENES - 1]
        score_matrix(
            insufficient,
            {"insufficient_coverage": [weights[gene] for gene in insufficient]},
            weights,
        )
    except ValueError as exc:
        if "below the frozen minimum" in str(exc):
            coverage_gate = "PASS"
    assert coverage_gate == "PASS"

    constant_gate = "FAIL"
    try:
        score_matrix(genes, {"constant_expression": [1.0] * len(genes)}, weights)
    except ValueError as exc:
        if "constant vector" in str(exc):
            constant_gate = "PASS"
    assert constant_gate == "PASS"

    result = {
        "self_test": "PASS",
        "model_id": MODEL_ID,
        "model_version": MODEL_VERSION,
        "weight_sha256": EXPECTED_WEIGHT_SHA256,
        "weight_gene_count": EXPECTED_WEIGHT_GENES,
        "minimum_weight_genes": MIN_GENES,
        "minimum_coverage_fraction": MIN_COVERAGE_FRACTION,
        "perfect_positive": scores["perfect_positive"],
        "perfect_negative": scores["perfect_negative"],
        "monotonic_transform_invariance": "PASS",
        "input_order_invariance": "PASS",
        "tie_rule": "PASS",
        "duplicate_gene_rule": "PASS",
        "coverage_failure_gate": coverage_gate,
        "constant_vector_failure_gate": constant_gate,
        "dataset_minmax_applied": False,
        "adaptive_thresholding_applied": False,
        "expression_or_outcome_read": False,
    }
    rendered = json.dumps(result, ensure_ascii=False, indent=2) + "\n"
    if output_path is not None:
        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_path.write_text(rendered, encoding="utf-8")
    print(rendered, end="")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--audit", type=Path)
    parser.add_argument("--weights", type=Path, default=DEFAULT_WEIGHTS)
    parser.add_argument("--matrix-level", choices=sorted(ALLOWED_LEVELS))
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--self-test-output", type=Path)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    weights = load_weights(args.weights)
    if args.self_test:
        self_test(weights, args.self_test_output)
        return
    if not all([args.input, args.output, args.audit, args.matrix_level]):
        raise SystemExit(
            "--input, --output, --audit, and --matrix-level are required "
            "unless --self-test is used."
        )
    genes, values = read_matrix(args.input)
    results, audit = score_matrix(genes, values, weights)
    write_outputs(
        results,
        audit,
        args.output,
        args.audit,
        args.matrix_level,
        args.weights,
    )


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise

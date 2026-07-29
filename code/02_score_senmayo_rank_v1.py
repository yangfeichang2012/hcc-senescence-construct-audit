#!/usr/bin/env python3
"""Frozen, dependency-free SenMayo rank score for PRJ-2026-008.

Input is a tab-delimited gene-by-biological-unit matrix. The first column is a
human HGNC gene symbol; remaining columns are samples or donor × cell-type
pseudobulks. Values must already be on a comparable normalized expression scale.

This is a project-defined single-sample rank implementation of the published
SenMayo gene set. It is not claimed to be an author-supplied SenMayo algorithm.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import statistics
import sys
from collections import defaultdict
from pathlib import Path


PROJECT = Path(__file__).resolve().parents[1]
ROOT = Path(__file__).resolve().parents[4]
DEFAULT_MANIFEST = (
    ROOT
    / "projects"
    / "active"
    / "PRJ-2026-006-HCC肿瘤-癌旁衰老极性与复发时间的跨队列验证"
    / "data"
    / "score_manifest.tsv"
)
MODEL_ID = "SenMayo_rank_v1"
MODEL_VERSION = "1.0.0"
MIN_GENES_DEFAULT = 100
ALLOWED_LEVELS = {
    "bulk_log_normalized",
    "biological_replicate_log_normalized",
    "donor_celltype_pseudobulk_log_normalized",
}


def load_signature(path: Path) -> list[str]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        rows = [
            row
            for row in csv.DictReader(handle, delimiter="\t")
            if row["signature"] == "SenMayo"
        ]
    rows.sort(key=lambda row: int(row["source_order"]))
    genes = [row["gene"].strip().upper() for row in rows]
    if len(genes) != 125 or len(set(genes)) != 125:
        raise ValueError("Frozen SenMayo source must contain 125 unique genes.")
    return genes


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
    signature: list[str],
    min_genes: int = MIN_GENES_DEFAULT,
) -> tuple[list[dict[str, object]], dict[str, object]]:
    genes, sample_values, duplicate_rows = collapse_duplicate_genes(
        genes, sample_values
    )
    index = {gene: position for position, gene in enumerate(genes)}
    available = [gene for gene in signature if gene in index]
    if len(available) < min_genes:
        raise ValueError(
            f"SenMayo coverage {len(available)}/125 is below the frozen "
            f"minimum {min_genes}/125."
        )
    if len(genes) < 2:
        raise ValueError("At least two distinct genes are required for rank scoring.")

    results: list[dict[str, object]] = []
    for sample, values in sample_values.items():
        ranks = average_ranks(values)
        percentiles = [(rank - 0.5) / len(genes) for rank in ranks]
        score = statistics.fmean(percentiles[index[gene]] for gene in available)
        results.append(
            {
                "sample_id": sample,
                "model_id": MODEL_ID,
                "score": f"{score:.12g}",
                "direction": "higher_more_SenMayo_enrichment",
                "signature_genes_present": len(available),
                "signature_genes_total": len(signature),
                "coverage_fraction": f"{len(available) / len(signature):.12g}",
                "background_distinct_genes": len(genes),
            }
        )

    audit = {
        "model_id": MODEL_ID,
        "model_version": MODEL_VERSION,
        "implementation_origin": "PRJ-2026-008 project-defined",
        "author_exact_algorithm": False,
        "formula": (
            "mean((average_rank_g - 0.5) / G) over available SenMayo genes; "
            "ranks are within biological unit across all distinct genes"
        ),
        "duplicate_gene_rule": "median expression per gene within biological unit",
        "signature_gene_count": len(signature),
        "signature_genes_present": len(available),
        "signature_genes_missing": [gene for gene in signature if gene not in index],
        "minimum_signature_genes": min_genes,
        "background_distinct_genes": len(genes),
        "duplicate_input_rows_collapsed": duplicate_rows,
        "result_dependent_feature_selection": False,
        "hcc_retraining": False,
    }
    return results, audit


def write_outputs(
    results: list[dict[str, object]],
    audit: dict[str, object],
    output_path: Path,
    audit_path: Path,
    matrix_level: str,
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
    audit_path.parent.mkdir(parents=True, exist_ok=True)
    audit_path.write_text(
        json.dumps(audit, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )


def self_test(signature: list[str], output_path: Path | None = None) -> None:
    background = [f"BG{index:04d}" for index in range(250)]
    genes = signature + background + [signature[0]]
    high = [100.0 + index / 1000 for index in range(125)]
    high += [float(index) / 250 for index in range(250)]
    high += [110.0]
    low = [float(index) / 1000 for index in range(125)]
    low += [10.0 + index / 250 for index in range(250)]
    low += [0.0]
    results, audit = score_matrix(
        genes, {"signature_high": high, "signature_low": low}, signature
    )
    scores = {row["sample_id"]: float(row["score"]) for row in results}
    assert scores["signature_high"] > 0.8
    assert scores["signature_low"] < 0.2
    assert audit["duplicate_input_rows_collapsed"] == 1
    assert average_ranks([1.0, 1.0, 2.0]) == [1.5, 1.5, 3.0]
    result = {
        "self_test": "PASS",
        "model_id": MODEL_ID,
        "model_version": MODEL_VERSION,
        "signature_high": scores["signature_high"],
        "signature_low": scores["signature_low"],
        "tie_rule": "PASS",
        "duplicate_gene_rule": "PASS",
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
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--min-genes", type=int, default=MIN_GENES_DEFAULT)
    parser.add_argument("--matrix-level", choices=sorted(ALLOWED_LEVELS))
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--self-test-output", type=Path)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    signature = load_signature(args.manifest)
    if args.self_test:
        self_test(signature, args.self_test_output)
        return
    if not all([args.input, args.output, args.audit, args.matrix_level]):
        raise SystemExit(
            "--input, --output, --audit, and --matrix-level are required "
            "unless --self-test is used."
        )
    genes, values = read_matrix(args.input)
    results, audit = score_matrix(genes, values, signature, args.min_genes)
    write_outputs(results, audit, args.output, args.audit, args.matrix_level)


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise

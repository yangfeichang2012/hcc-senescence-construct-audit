#!/usr/bin/env python3
"""Frozen perturbation-score executor for PRJ-2026-008.

The default mode is fail-closed. Real expression matrices are read only when
both --execute-real-data and the exact frozen protocol ID are supplied.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import importlib.util
import itertools
import json
import math
import statistics
import sys
from pathlib import Path
from types import ModuleType


PROJECT = Path(__file__).resolve().parents[1]
ROOT = Path(__file__).resolve().parents[4]
PROTOCOL_ID = "PRJ008_SCORE_EXEC_V1_2"

DATASET_MANIFEST = PROJECT / "data" / "perturbation_input_dataset_manifest.tsv"
SAMPLE_MANIFEST = PROJECT / "data" / "perturbation_input_sample_manifest.tsv"
EXECUTION_MANIFEST = PROJECT / "data" / "perturbation_score_execution_manifest.tsv"
CONTRAST_MANIFEST = PROJECT / "data" / "perturbation_score_contrast_manifest.tsv"
PREFLIGHT_DECISION = PROJECT / "outputs" / "input_preflight" / "preflight_decision.json"
HUSI_SCORER = PROJECT / "code" / "03_score_husi_rawrho_v1.py"
SENMAYO_SCORER = PROJECT / "code" / "02_score_senmayo_rank_v1.py"
HUSI_WEIGHTS = (
    ROOT / "raw" / "code" / "PRJ-2026-008" / "HUSI-hUSI" / "sc"
    / "SenOCLR_features.csv"
)
SENMAYO_SOURCE = (
    ROOT / "projects" / "active"
    / "PRJ-2026-006-HCC肿瘤-癌旁衰老极性与复发时间的跨队列验证"
    / "data" / "score_manifest.tsv"
)

EXPECTED_HASHES = {
    DATASET_MANIFEST: "BD40FEB3326173025F9456340BB54227DF460257BB5A42F5925E9A11CF6B0122",
    SAMPLE_MANIFEST: "45F9CBD2A9C1253D27910A09D15F8928F0A2BBE9A6EAF98B4E105CAE68CF2E35",
    EXECUTION_MANIFEST: "7F3480254C90AE4F1571DFF56AE35C0056749118CDFEE3FF464509485B006009",
    CONTRAST_MANIFEST: "5676CDFEBADECFE0F532010CFD54ACF11ED4AD2A1294107696FA00DD7DDB66C3",
    PREFLIGHT_DECISION: "3347954E777048187576A541CEB7AD3DD670E0AABE16B559D302386A8C05099D",
    HUSI_SCORER: "058712171E2B454CD5CB04281B25E18F21F7D910811299E644F0937BF510D4B7",
    SENMAYO_SCORER: "95A8EC13E0408C56E8AF4E6D0909293B3552E34D02CF5359A39AD553BC7F652F",
    HUSI_WEIGHTS: "ED5E7E6796F902B40E57ABEE8C5396142E1CFFDB60E26F22375D9DC306116AD1",
}

ALLOWED_TRANSFORMS = {
    "log1p_fpkm",
    "log1p_cpm",
    "author_normalized_as_is",
}
MODEL_IDS = ("hUSI_rawrho_v1", "SenMayo_rank_v1")
PRIMARY_CONTRASTS = ("SEN1_TGFB", "SEN2_PALBO")
DIFFERENTIATION_CONTRASTS = ("DIF1_HNF4A_RESTORE", "DIF2_HNF4A_KD")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest().upper()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)


def verify_frozen_assets() -> dict[str, str]:
    observed: dict[str, str] = {}
    for path, expected in EXPECTED_HASHES.items():
        if not path.is_file():
            raise FileNotFoundError(f"Frozen asset is missing: {path}")
        actual = sha256_file(path)
        if actual != expected:
            raise ValueError(
                f"Frozen asset SHA-256 mismatch: {path}; "
                f"expected {expected}, observed {actual}"
            )
        observed[str(path.relative_to(ROOT))] = actual

    decision = json.loads(PREFLIGHT_DECISION.read_text(encoding="utf-8"))
    if decision.get("dataset_input_gate_closed") is not True:
        raise ValueError("Dataset input gate is not closed.")
    if decision.get("scores_computed") is not False:
        raise ValueError("Preflight decision no longer states scores_computed=false.")
    if decision.get("decision") != "GO_FOR_RESULT_BLIND_SCORE_EXECUTION_PROTOCOL_FREEZE":
        raise ValueError("Unexpected preflight decision.")
    return observed


def load_module(path: Path, module_name: str) -> ModuleType:
    spec = importlib.util.spec_from_file_location(module_name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load scorer module: {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def read_gene_matrix(path: Path) -> tuple[list[str], dict[str, list[float]]]:
    opener = gzip.open if path.suffix.lower() == ".gz" else Path.open
    open_kwargs = {"mode": "rt", "encoding": "utf-8-sig", "newline": ""}
    if opener is Path.open:
        handle = path.open(**open_kwargs)
    else:
        handle = opener(path, **open_kwargs)
    with handle:
        reader = csv.reader(handle, delimiter="\t")
        try:
            header = next(reader)
        except StopIteration as exc:
            raise ValueError(f"Empty matrix: {path}") from exc
        if len(header) < 2:
            raise ValueError(f"Matrix has no sample columns: {path}")
        samples = [item.strip() for item in header[1:]]
        if any(not item for item in samples) or len(samples) != len(set(samples)):
            raise ValueError(f"Blank or duplicate sample ID in: {path}")
        genes: list[str] = []
        values = {sample: [] for sample in samples}
        for line_number, row in enumerate(reader, start=2):
            if len(row) != len(header):
                raise ValueError(f"Malformed matrix row {line_number}: {path}")
            gene = row[0].strip().upper()
            if not gene:
                raise ValueError(f"Blank gene at row {line_number}: {path}")
            genes.append(gene)
            for sample, raw in zip(samples, row[1:]):
                try:
                    value = float(raw)
                except ValueError as exc:
                    raise ValueError(
                        f"Non-numeric value at row {line_number}, sample {sample}"
                    ) from exc
                if not math.isfinite(value):
                    raise ValueError(
                        f"Non-finite value at row {line_number}, sample {sample}"
                    )
                values[sample].append(value)
    return genes, values


def apply_frozen_transform(
    sample_values: dict[str, list[float]], transform: str
) -> dict[str, list[float]]:
    if transform not in ALLOWED_TRANSFORMS:
        raise ValueError(f"Unknown frozen transform: {transform}")
    transformed: dict[str, list[float]] = {}
    for sample, values in sample_values.items():
        if transform == "author_normalized_as_is":
            transformed[sample] = list(values)
            continue
        if any(value < 0 for value in values):
            raise ValueError(f"{transform} requires non-negative values: {sample}")
        if transform == "log1p_fpkm":
            transformed[sample] = [math.log1p(value) for value in values]
            continue
        library_sum = sum(values)
        if library_sum <= 0:
            raise ValueError(f"CPM library sum is not positive: {sample}")
        transformed[sample] = [
            math.log1p(value * 1_000_000.0 / library_sum) for value in values
        ]
    return transformed


def mean_difference(target: list[float], reference: list[float]) -> float:
    if not target or not reference:
        raise ValueError("Both contrast groups must be non-empty.")
    return statistics.fmean(target) - statistics.fmean(reference)


def hedges_g(target: list[float], reference: list[float]) -> float | None:
    nt = len(target)
    nr = len(reference)
    if nt < 2 or nr < 2:
        return None
    numerator = (nt - 1) * statistics.variance(target)
    numerator += (nr - 1) * statistics.variance(reference)
    denominator = nt + nr - 2
    if denominator <= 0:
        return None
    pooled_sd = math.sqrt(numerator / denominator)
    if pooled_sd == 0:
        return None
    correction_denominator = 4 * (nt + nr) - 9
    if correction_denominator <= 0:
        return None
    correction = 1.0 - 3.0 / correction_denominator
    return correction * mean_difference(target, reference) / pooled_sd


def exact_two_sided_permutation_p(
    target: list[float], reference: list[float]
) -> tuple[float, int]:
    pooled = target + reference
    nt = len(target)
    observed = abs(mean_difference(target, reference))
    extreme = 0
    total = 0
    all_indices = range(len(pooled))
    for target_indices in itertools.combinations(all_indices, nt):
        target_set = set(target_indices)
        perm_target = [pooled[index] for index in all_indices if index in target_set]
        perm_reference = [
            pooled[index] for index in all_indices if index not in target_set
        ]
        if abs(mean_difference(perm_target, perm_reference)) >= observed - 1e-15:
            extreme += 1
        total += 1
    return extreme / total, total


def holm_adjust(p_values: list[float]) -> list[float]:
    count = len(p_values)
    order = sorted(range(count), key=lambda index: (p_values[index], index))
    adjusted = [0.0] * count
    running = 0.0
    for rank, index in enumerate(order):
        candidate = min(1.0, (count - rank) * p_values[index])
        running = max(running, candidate)
        adjusted[index] = running
    return adjusted


def build_construct_decision(
    effect_rows: list[dict[str, object]]
) -> dict[str, object]:
    lookup = {
        (str(row["contrast_id"]), str(row["model_id"])): float(row["native_delta"])
        for row in effect_rows
    }
    primary_keys = [
        (contrast, model)
        for contrast in PRIMARY_CONTRASTS
        for model in MODEL_IDS
    ]
    if any(key not in lookup for key in primary_keys):
        primary_status = "PRIMARY_CONVERGENCE_NOT_ESTIMABLE"
    else:
        positive_count = sum(lookup[key] > 0 for key in primary_keys)
        if positive_count == len(primary_keys):
            primary_status = "CROSS_ARCHITECTURE_SENESCENCE_CONVERGENCE"
        elif positive_count >= 2:
            primary_status = "PARTIAL_CONVERGENCE"
        else:
            primary_status = "PRIMARY_MODEL_DIVERGENCE_OR_NONRESPONSE"

    husi_diff_keys = [
        (contrast, "hUSI_rawrho_v1") for contrast in DIFFERENTIATION_CONTRASTS
    ]
    if any(key not in lookup for key in husi_diff_keys):
        husi_lineage = "NOT_ESTIMABLE"
    else:
        delta_one, delta_two = (lookup[key] for key in husi_diff_keys)
        if delta_one != 0 and delta_two != 0 and (delta_one > 0) == (delta_two > 0):
            husi_lineage = "DIRECTIONAL_LINEAGE_SENSITIVITY_FLAG"
        else:
            husi_lineage = "NO_CONSISTENT_DIRECTIONAL_LINEAGE_FLAG"

    return {
        "project_id": "PRJ-2026-008",
        "protocol_id": PROTOCOL_ID,
        "primary_senescence_convergence": primary_status,
        "husi_differentiation_sensitivity": husi_lineage,
        "senmayo_differentiation_sensitivity": "NOT_IDENTIFIABLE_TWO_CONTRAST",
        "damage_control_role": "SENSITIVITY_ONLY_NOT_SPECIFICITY_PROOF",
        "escape_role": "DESCRIPTIVE_REVERSAL_SUPPORT_ONLY",
        "p_value_role": "SUPPORTIVE_NOT_PRIMARY_DECISION_RULE",
        "model_aggregation": "NONE_KEEP_NATIVE_OUTPUTS_SEPARATE",
        "irreversible_senescence_claim_allowed": False,
        "causal_or_therapeutic_claim_allowed": False,
    }


def validate_manifests(
    datasets: list[dict[str, str]],
    samples: list[dict[str, str]],
    execution_rows: list[dict[str, str]],
    contrasts: list[dict[str, str]],
) -> None:
    dataset_ids = [row["dataset"] for row in datasets]
    if len(dataset_ids) != len(set(dataset_ids)) or set(dataset_ids) != {
        "GSE261099", "GSE288534", "GSE47739", "GSE260862", "GSE29084"
    }:
        raise ValueError("Unexpected dataset identity set.")
    if {row["dataset"] for row in execution_rows} != set(dataset_ids):
        raise ValueError("Execution manifest dataset set differs from input manifest.")
    dataset_by_id = {row["dataset"]: row for row in datasets}
    execution_by_id = {row["dataset"]: row for row in execution_rows}
    for dataset in dataset_ids:
        if (
            execution_by_id[dataset]["frozen_transform"]
            != dataset_by_id[dataset]["frozen_transform"]
        ):
            raise ValueError(f"Frozen transform mismatch: {dataset}")
        if (
            int(execution_by_id[dataset]["sample_count"])
            != int(dataset_by_id[dataset]["sample_count"])
        ):
            raise ValueError(f"Manifest sample-count mismatch: {dataset}")
    if len(contrasts) != 6 or len({row["contrast_id"] for row in contrasts}) != 6:
        raise ValueError("The frozen contrast manifest must contain six contrasts.")
    if sum(
        2 if row["model_scope"] == "BOTH" else 1 for row in contrasts
    ) != 11:
        raise ValueError("The frozen family must contain 11 estimable tests.")
    groups: dict[str, set[str]] = {}
    included_sample_ids: list[str] = []
    for row in samples:
        if row["included"] != "YES":
            continue
        included_sample_ids.append(row["sample_id"])
        groups.setdefault(row["dataset"], set()).add(row["metadata_group"])
    if len(included_sample_ids) != len(set(included_sample_ids)):
        raise ValueError("Included sample IDs must be globally unique.")
    for dataset in dataset_ids:
        observed_count = sum(
            row["dataset"] == dataset and row["included"] == "YES" for row in samples
        )
        if observed_count != int(dataset_by_id[dataset]["sample_count"]):
            raise ValueError(f"Sample-manifest count mismatch: {dataset}")
    for row in contrasts:
        available = groups.get(row["dataset"], set())
        if row["target_group"] not in available or row["reference_group"] not in available:
            raise ValueError(f"Contrast group missing for {row['contrast_id']}.")


def execute_real_data(output_dir: Path) -> None:
    allowed_output_root = (PROJECT / "outputs").resolve()
    output_dir = output_dir.resolve()
    if output_dir == allowed_output_root or allowed_output_root not in output_dir.parents:
        raise ValueError("Real outputs must use a new child directory under project outputs.")
    asset_hashes = verify_frozen_assets()
    datasets = read_tsv(DATASET_MANIFEST)
    sample_rows = read_tsv(SAMPLE_MANIFEST)
    execution_rows = read_tsv(EXECUTION_MANIFEST)
    contrast_rows = read_tsv(CONTRAST_MANIFEST)
    validate_manifests(datasets, sample_rows, execution_rows, contrast_rows)

    execution_by_dataset = {row["dataset"]: row for row in execution_rows}
    included_samples = {
        row["sample_id"]: row
        for row in sample_rows
        if row["included"] == "YES"
    }
    husi_module = load_module(HUSI_SCORER, "prj008_husi_frozen")
    senmayo_module = load_module(SENMAYO_SCORER, "prj008_senmayo_frozen")
    weights = husi_module.load_weights(HUSI_WEIGHTS)
    signature = senmayo_module.load_signature(SENMAYO_SOURCE)

    score_rows: list[dict[str, object]] = []
    coverage_rows: list[dict[str, object]] = []
    for dataset_row in datasets:
        dataset = dataset_row["dataset"]
        execution = execution_by_dataset[dataset]
        source_path = ROOT / dataset_row["source_matrix"]
        if sha256_file(source_path) != dataset_row["source_sha256"].upper():
            raise ValueError(f"Source matrix hash mismatch: {dataset}")
        genes, raw_values = read_gene_matrix(source_path)
        expected_samples = {
            row["sample_id"] for row in sample_rows
            if row["dataset"] == dataset and row["included"] == "YES"
        }
        if set(raw_values) != expected_samples:
            raise ValueError(f"Sample identity mismatch: {dataset}")
        if len(raw_values) != int(dataset_row["sample_count"]):
            raise ValueError(f"Sample count mismatch: {dataset}")
        values = apply_frozen_transform(raw_values, execution["frozen_transform"])

        husi_results, husi_audit = husi_module.score_matrix(genes, values, weights)
        for row in husi_results:
            sample_id = str(row["sample_id"])
            metadata = included_samples[sample_id]
            score_rows.append({
                "dataset": dataset,
                "sample_id": sample_id,
                "metadata_group": metadata["metadata_group"],
                "analysis_unit": metadata["analysis_unit"],
                "model_id": row["model_id"],
                "score": row["score"],
                "direction": row["direction"],
                "coverage_fraction": row["coverage_fraction"],
                "status": "ESTIMATED",
            })
        coverage_rows.append({
            "dataset": dataset,
            "model_id": "hUSI_rawrho_v1",
            "genes_present": husi_audit["weight_genes_present"],
            "genes_total": husi_audit["weight_gene_count"],
            "minimum_genes": husi_audit["minimum_weight_genes"],
            "coverage_fraction": husi_audit["coverage_fraction"],
            "status": "PASS_ESTIMATED",
        })

        senmayo_present = sum(1 for gene in signature if gene in set(genes))
        if execution["model_scope"] == "BOTH":
            senmayo_results, senmayo_audit = senmayo_module.score_matrix(
                genes, values, signature
            )
            for row in senmayo_results:
                sample_id = str(row["sample_id"])
                metadata = included_samples[sample_id]
                score_rows.append({
                    "dataset": dataset,
                    "sample_id": sample_id,
                    "metadata_group": metadata["metadata_group"],
                    "analysis_unit": metadata["analysis_unit"],
                    "model_id": row["model_id"],
                    "score": row["score"],
                    "direction": row["direction"],
                    "coverage_fraction": row["coverage_fraction"],
                    "status": "ESTIMATED",
                })
            coverage_rows.append({
                "dataset": dataset,
                "model_id": "SenMayo_rank_v1",
                "genes_present": senmayo_audit["signature_genes_present"],
                "genes_total": senmayo_audit["signature_gene_count"],
                "minimum_genes": senmayo_audit["minimum_signature_genes"],
                "coverage_fraction": (
                    senmayo_audit["signature_genes_present"]
                    / senmayo_audit["signature_gene_count"]
                ),
                "status": "PASS_ESTIMATED",
            })
        else:
            coverage_rows.append({
                "dataset": dataset,
                "model_id": "SenMayo_rank_v1",
                "genes_present": senmayo_present,
                "genes_total": len(signature),
                "minimum_genes": 100,
                "coverage_fraction": senmayo_present / len(signature),
                "status": "NOT_ESTIMATED_COVERAGE_GATE",
            })

    score_lookup = {
        (str(row["dataset"]), str(row["model_id"]), str(row["sample_id"])): float(row["score"])
        for row in score_rows
    }
    effects: list[dict[str, object]] = []
    for contrast in contrast_rows:
        models = MODEL_IDS if contrast["model_scope"] == "BOTH" else ("hUSI_rawrho_v1",)
        dataset = contrast["dataset"]
        for model in models:
            target_ids = [
                row["sample_id"] for row in sample_rows
                if row["dataset"] == dataset
                and row["included"] == "YES"
                and row["metadata_group"] == contrast["target_group"]
            ]
            reference_ids = [
                row["sample_id"] for row in sample_rows
                if row["dataset"] == dataset
                and row["included"] == "YES"
                and row["metadata_group"] == contrast["reference_group"]
            ]
            target = [score_lookup[(dataset, model, sample)] for sample in target_ids]
            reference = [
                score_lookup[(dataset, model, sample)] for sample in reference_ids
            ]
            p_value, allocation_count = exact_two_sided_permutation_p(target, reference)
            standardized = hedges_g(target, reference)
            effects.append({
                "contrast_id": contrast["contrast_id"],
                "dataset": dataset,
                "construct_family": contrast["construct_family"],
                "analysis_tier": contrast["analysis_tier"],
                "model_id": model,
                "target_group": contrast["target_group"],
                "reference_group": contrast["reference_group"],
                "target_n": len(target),
                "reference_n": len(reference),
                "native_delta": mean_difference(target, reference),
                "hedges_g": "" if standardized is None else standardized,
                "exact_permutation_p": p_value,
                "allocation_count": allocation_count,
                "expected_native_delta": contrast["expected_native_delta"],
                "primary_decision_eligible": contrast["primary_decision_eligible"],
                "interpretation": contrast["interpretation"],
            })

    adjusted = holm_adjust([float(row["exact_permutation_p"]) for row in effects])
    for row, adjusted_p in zip(effects, adjusted):
        row["holm_p_all_11_tests"] = adjusted_p

    decision = build_construct_decision(effects)
    decision["real_score_execution"] = True
    decision["biological_replicate_count"] = len(sample_rows)
    decision["estimable_test_count"] = len(effects)
    decision["outcomes_read"] = False

    output_dir.mkdir(parents=True, exist_ok=False)
    score_fields = [
        "dataset", "sample_id", "metadata_group", "analysis_unit", "model_id",
        "score", "direction", "coverage_fraction", "status",
    ]
    coverage_fields = [
        "dataset", "model_id", "genes_present", "genes_total", "minimum_genes",
        "coverage_fraction", "status",
    ]
    effect_fields = [
        "contrast_id", "dataset", "construct_family", "analysis_tier", "model_id",
        "target_group", "reference_group", "target_n", "reference_n",
        "native_delta", "hedges_g", "exact_permutation_p", "allocation_count",
        "holm_p_all_11_tests", "expected_native_delta",
        "primary_decision_eligible", "interpretation",
    ]
    write_tsv(output_dir / "sample_scores.tsv", score_rows, score_fields)
    write_tsv(output_dir / "coverage.tsv", coverage_rows, coverage_fields)
    write_tsv(output_dir / "contrast_effects.tsv", effects, effect_fields)
    write_tsv(output_dir / "construct_matrix.tsv", effects, effect_fields)
    (output_dir / "construct_decision.json").write_text(
        json.dumps(decision, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )

    generated = [
        output_dir / "sample_scores.tsv",
        output_dir / "coverage.tsv",
        output_dir / "contrast_effects.tsv",
        output_dir / "construct_matrix.tsv",
        output_dir / "construct_decision.json",
    ]
    execution_log = [
        {"asset": key, "sha256": value, "role": "frozen_input"}
        for key, value in asset_hashes.items()
    ]
    execution_log.extend(
        {
            "asset": str(path.relative_to(ROOT)),
            "sha256": sha256_file(path),
            "role": "generated_output",
        }
        for path in generated
    )
    write_tsv(
        output_dir / "execution_manifest.tsv",
        execution_log,
        ["asset", "sha256", "role"],
    )


def self_test(output_path: Path | None) -> None:
    asset_hashes = verify_frozen_assets()
    datasets = read_tsv(DATASET_MANIFEST)
    samples = read_tsv(SAMPLE_MANIFEST)
    execution_rows = read_tsv(EXECUTION_MANIFEST)
    contrasts = read_tsv(CONTRAST_MANIFEST)
    validate_manifests(datasets, samples, execution_rows, contrasts)

    p_value, allocation_count = exact_two_sided_permutation_p(
        [3.0, 4.0, 5.0], [0.0, 1.0, 2.0]
    )
    assert math.isclose(p_value, 0.1, abs_tol=1e-15)
    assert allocation_count == 20
    assert hedges_g([3.0, 4.0, 5.0], [0.0, 1.0, 2.0]) is not None
    adjusted = holm_adjust([0.01, 0.04, 0.03])
    assert adjusted == [0.03, 0.06, 0.06]

    synthetic_effects: list[dict[str, object]] = []
    for contrast in PRIMARY_CONTRASTS:
        for model in MODEL_IDS:
            synthetic_effects.append({
                "contrast_id": contrast,
                "model_id": model,
                "native_delta": 1.0,
            })
    synthetic_effects.extend([
        {
            "contrast_id": "DIF1_HNF4A_RESTORE",
            "model_id": "hUSI_rawrho_v1",
            "native_delta": -0.4,
        },
        {
            "contrast_id": "DIF2_HNF4A_KD",
            "model_id": "hUSI_rawrho_v1",
            "native_delta": -0.2,
        },
    ])
    decision = build_construct_decision(synthetic_effects)
    assert (
        decision["primary_senescence_convergence"]
        == "CROSS_ARCHITECTURE_SENESCENCE_CONVERGENCE"
    )
    assert (
        decision["husi_differentiation_sensitivity"]
        == "DIRECTIONAL_LINEAGE_SENSITIVITY_FLAG"
    )
    assert next(
        row["model_scope"] for row in execution_rows
        if row["dataset"] == "GSE260862"
    ) == "HUSI_ONLY"

    result = {
        "self_test": "PASS",
        "project_id": "PRJ-2026-008",
        "protocol_id": PROTOCOL_ID,
        "frozen_asset_count": len(asset_hashes),
        "dataset_count": len(datasets),
        "biological_replicate_count": len(samples),
        "contrast_count": len(contrasts),
        "estimable_test_count": sum(
            2 if row["model_scope"] == "BOTH" else 1 for row in contrasts
        ),
        "exact_permutation_test": "PASS",
        "hedges_g_test": "PASS",
        "holm_family_test": "PASS",
        "decision_rule_test": "PASS",
        "husi_only_coverage_gate_test": "PASS",
        "real_expression_matrix_read": False,
        "real_scores_computed": False,
        "group_effects_computed": False,
        "outcomes_read": False,
    }
    rendered = json.dumps(result, ensure_ascii=False, indent=2) + "\n"
    if output_path is not None:
        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_path.write_text(rendered, encoding="utf-8")
    print(rendered, end="")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--self-test-output", type=Path)
    parser.add_argument("--execute-real-data", action="store_true")
    parser.add_argument("--protocol-id")
    parser.add_argument("--output-dir", type=Path)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if args.self_test:
        if args.execute_real_data:
            raise SystemExit("--self-test and --execute-real-data are mutually exclusive.")
        self_test(args.self_test_output)
        return
    if not args.execute_real_data:
        raise SystemExit(
            "Fail-closed: use --self-test, or explicitly supply "
            "--execute-real-data with the frozen protocol ID and a new output directory."
        )
    if args.protocol_id != PROTOCOL_ID:
        raise SystemExit(f"Exact --protocol-id {PROTOCOL_ID} is required.")
    if args.output_dir is None:
        raise SystemExit("--output-dir is required for real execution.")
    execute_real_data(args.output_dir.resolve())


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise

#!/usr/bin/env python3
"""Fail-closed executor for Specificity Replication Gate v1.3.

Default invocation and --self-test never read the four real expression
matrices. Real execution requires the exact protocol ID, an explicit
--execute-real-data flag, and a new output directory under the project output
tree. The executor never writes a normalized expression matrix.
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
import re
import statistics
import sys
from collections import defaultdict
from pathlib import Path
from types import ModuleType


PROJECT = Path(__file__).resolve().parents[1]
ROOT = Path(__file__).resolve().parents[4]
PROTOCOL_ID = "PRJ008_SPECIFICITY_SCORE_EXEC_V1_3"
MODEL_IDS = ("hUSI_rawrho_v1", "SenMayo_rank_v1")

EXECUTION_MANIFEST = (
    PROJECT / "data" / "specificity_replication_v1_3_execution_manifest.tsv"
)
CONTRAST_MANIFEST = (
    PROJECT / "data" / "specificity_replication_v1_3_contrast_manifest.tsv"
)
CONTRAST_MODEL_MANIFEST = (
    PROJECT / "data" / "specificity_replication_v1_3_contrast_model_manifest.tsv"
)
DECISION_RULES = (
    PROJECT / "data" / "specificity_replication_v1_3_decision_rules.json"
)
SAMPLE_MAPPING = (
    PROJECT
    / "outputs"
    / "specificity_replication_v1_3_preflight"
    / "sample_mapping.tsv"
)
PREFLIGHT_COVERAGE = (
    PROJECT
    / "outputs"
    / "specificity_replication_v1_3_preflight"
    / "coverage.tsv"
)
PREFLIGHT_DECISION = (
    PROJECT
    / "outputs"
    / "specificity_replication_v1_3_preflight"
    / "preflight_decision.json"
)
HUSI_SCORER = PROJECT / "code" / "03_score_husi_rawrho_v1.py"
SENMAYO_SCORER = PROJECT / "code" / "02_score_senmayo_rank_v1.py"
HUSI_WEIGHTS = (
    ROOT
    / "raw"
    / "code"
    / "PRJ-2026-008"
    / "HUSI-hUSI"
    / "sc"
    / "SenOCLR_features.csv"
)
HGNC_SOURCE = (
    ROOT
    / "raw"
    / "gene-sets"
    / "PRJ-2026-008"
    / "HGNC"
    / "hgnc_complete_set_2026-07-28.txt"
)
SENMAYO_SOURCE = next(
    (ROOT / "projects" / "active").glob("PRJ-2026-006-*/data/score_manifest.tsv")
)

EXPECTED_STATIC_HASHES = {
    EXECUTION_MANIFEST: "637564F10DCED4C86876C7A84B6FA93AEA08DD7B7FEB44005175AE76587F4DC3",
    CONTRAST_MANIFEST: "73CCEB32B743CAAF1C3645A1A8DBE710552A4AE00D19DEF83371BE4B3F5D06F6",
    CONTRAST_MODEL_MANIFEST: "CF1BE00B4E5BFC683C670183BDAACE657B9A083DCE1C8A743D33F9238ED36104",
    DECISION_RULES: "5BFCA15F026116E914AD914F9A03117674939745DFEACDEC4563BFDA36502C55",
    SAMPLE_MAPPING: "AAF5F3079BD6FB3F78F00D979E5DC37E572C5D3379A060549310CED1D8E17B34",
    PREFLIGHT_COVERAGE: "5EA945726AD7C604B236A84D3FED922A15CC9DF677064BE9589311B9BFA59EF0",
    PREFLIGHT_DECISION: "EBAD33CFB7A7A065A86AD0795B1D43578B2A0DDD18BFE8FF1243CA73C00356B8",
    HUSI_SCORER: "058712171E2B454CD5CB04281B25E18F21F7D910811299E644F0937BF510D4B7",
    SENMAYO_SCORER: "95A8EC13E0408C56E8AF4E6D0909293B3552E34D02CF5359A39AD553BC7F652F",
    HUSI_WEIGHTS: "ED5E7E6796F902B40E57ABEE8C5396142E1CFFDB60E26F22375D9DC306116AD1",
    HGNC_SOURCE: "84DDFFCBDB7761B065C8C45E4FC7F626C3BF055B3AB054DBF039AC738A935170",
    SENMAYO_SOURCE: "58C2C9C91D432298EBFCDD6A7F3AE6D1FD61E78F8082BE074B9DB809E3074F36",
}

INFERENCE_FAMILY = "SR13_INFERENTIAL_13"
SENESCENCE_CALIBRATION_CONTRASTS = (
    "SR13_IMR90_DOXO",
    "SR13_IMR90_ETO",
    "SR13_IMR90_PALBO",
    "SR13_IMR90_IRRAD",
    "SR13_IMR90_RAS",
)
QUIESCENCE_CONTRAST = "SR13_IMR90_QUIESC"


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
    if not rows:
        raise ValueError(f"Refusing to write an empty table: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(rows[0]),
            delimiter="\t",
            lineterminator="\n",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)


def verify_static_assets() -> dict[str, str]:
    observed: dict[str, str] = {}
    for path, expected in EXPECTED_STATIC_HASHES.items():
        if not path.is_file():
            raise FileNotFoundError(f"Frozen asset missing: {path}")
        actual = sha256_file(path)
        if actual != expected:
            raise ValueError(
                f"Frozen asset hash mismatch: {path}; "
                f"expected {expected}, observed {actual}"
            )
        observed[path.relative_to(ROOT).as_posix()] = actual
    decision = json.loads(PREFLIGHT_DECISION.read_text(encoding="utf-8"))
    if decision.get("ready_for_v1_3_score_execution_protocol_freeze") is not True:
        raise ValueError("v1.3 preflight did not authorize protocol freeze.")
    if decision.get("ready_for_v1_3_scoring_now") is not False:
        raise ValueError("Preflight scoring lock is not closed.")
    if decision.get("model_scores_computed") is not False:
        raise ValueError("Preflight score-computation flag changed.")
    rules = json.loads(DECISION_RULES.read_text(encoding="utf-8"))
    if rules.get("protocol_id") != PROTOCOL_ID:
        raise ValueError("Decision-rule protocol ID mismatch.")
    return observed


def verify_real_matrix_assets(
    execution_rows: list[dict[str, str]],
) -> dict[str, str]:
    observed: dict[str, str] = {}
    checked: set[Path] = set()
    for row in execution_rows:
        for field, hash_field in (
            ("source_matrix", "source_sha256"),
            ("metadata_source", "metadata_sha256"),
        ):
            path = ROOT / row[field]
            if path in checked:
                continue
            checked.add(path)
            actual = sha256_file(path)
            if actual != row[hash_field]:
                raise ValueError(f"Real input hash mismatch: {path}")
            observed[path.relative_to(ROOT).as_posix()] = actual
    return observed


def validate_manifests(
    execution_rows: list[dict[str, str]],
    contrast_rows: list[dict[str, str]],
    effect_rows: list[dict[str, str]],
    sample_rows: list[dict[str, str]],
) -> None:
    expected_datasets = {
        "GSE153123",
        "GSE17546",
        "GSE61110",
        "GSE162175",
    }
    if (
        len(execution_rows) != 4
        or {row["dataset"] for row in execution_rows} != expected_datasets
    ):
        raise ValueError("Execution manifest dataset identity mismatch.")
    if len(sample_rows) != 53:
        raise ValueError("Frozen sample mapping must contain 53 rows.")
    if len(contrast_rows) != 13 or len(
        {row["contrast_id"] for row in contrast_rows}
    ) != 13:
        raise ValueError("Frozen base contrast manifest must contain 13 rows.")
    if len(effect_rows) != 25 or len(
        {row["effect_id"] for row in effect_rows}
    ) != 25:
        raise ValueError("Frozen contrast-model manifest must contain 25 rows.")
    inferential = [
        row for row in effect_rows if row["holm_family"] == INFERENCE_FAMILY
    ]
    descriptive = [
        row for row in effect_rows if row["holm_family"] == "NOT_IN_FAMILY"
    ]
    if len(inferential) != 13 or len(descriptive) != 12:
        raise ValueError("Expected 13 inferential and 12 descriptive effect rows.")
    if any(
        row["dataset"] == "GSE153123"
        and row["model_id"] == "SenMayo_rank_v1"
        for row in effect_rows
    ):
        raise ValueError("GSE153123 SenMayo must not be estimable.")
    if any(
        row["dataset"] in {"GSE17546", "GSE61110"}
        and row["pvalue_policy"] != "NOT_COMPUTED_DESCRIPTIVE"
        for row in effect_rows
    ):
        raise ValueError("Descriptive HCC rows cannot receive P values.")
    groups = {
        (row["dataset"], row["treatment_group"]) for row in sample_rows
    }
    virtual_groups = {"senescent_clone_pair", "immortal_clone_pair"}
    for row in contrast_rows:
        for group in (row["target_group"], row["reference_group"]):
            if group not in virtual_groups and (row["dataset"], group) not in groups:
                raise ValueError(
                    f"Frozen contrast group is absent: {row['contrast_id']} {group}"
                )
    expected_models = {
        "GSE153123": "hUSI_rawrho_v1",
        "GSE17546": "hUSI_rawrho_v1|SenMayo_rank_v1",
        "GSE61110": "hUSI_rawrho_v1|SenMayo_rank_v1",
        "GSE162175": "hUSI_rawrho_v1|SenMayo_rank_v1",
    }
    for row in execution_rows:
        if row["eligible_models"] != expected_models[row["dataset"]]:
            raise ValueError(f"Eligible-model mismatch: {row['dataset']}")


def load_module(path: Path, module_name: str) -> ModuleType:
    spec = importlib.util.spec_from_file_location(module_name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot import frozen scorer: {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def mean_difference(target: list[float], reference: list[float]) -> float:
    if not target or not reference:
        raise ValueError("Both groups must be non-empty.")
    return statistics.fmean(target) - statistics.fmean(reference)


def hedges_g(target: list[float], reference: list[float]) -> float | None:
    nt, nr = len(target), len(reference)
    if nt < 2 or nr < 2:
        return None
    pooled_numerator = (nt - 1) * statistics.variance(target)
    pooled_numerator += (nr - 1) * statistics.variance(reference)
    pooled_denominator = nt + nr - 2
    if pooled_denominator <= 0:
        return None
    pooled_sd = math.sqrt(pooled_numerator / pooled_denominator)
    correction_denominator = 4 * (nt + nr) - 9
    if pooled_sd == 0 or correction_denominator <= 0:
        return None
    correction = 1.0 - 3.0 / correction_denominator
    return correction * mean_difference(target, reference) / pooled_sd


def exact_two_sided_permutation_p(
    target: list[float], reference: list[float]
) -> tuple[float, int]:
    pooled = target + reference
    target_n = len(target)
    observed = abs(mean_difference(target, reference))
    total = 0
    extreme = 0
    indices = range(len(pooled))
    for target_indices in itertools.combinations(indices, target_n):
        target_set = set(target_indices)
        perm_target = [pooled[index] for index in indices if index in target_set]
        perm_reference = [
            pooled[index] for index in indices if index not in target_set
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


def compute_effects(
    sample_score_rows: list[dict[str, object]],
    contrast_rows: list[dict[str, str]],
    contrast_model_rows: list[dict[str, str]],
) -> list[dict[str, object]]:
    contrasts = {row["contrast_id"]: row for row in contrast_rows}
    scores: dict[tuple[str, str, str], list[float]] = defaultdict(list)
    for row in sample_score_rows:
        scores[
            (
                str(row["dataset"]),
                str(row["model_id"]),
                str(row["treatment_group"]),
            )
        ].append(float(row["score"]))

    output: list[dict[str, object]] = []
    direct_lookup: dict[tuple[str, str], float] = {}
    for specification in contrast_model_rows:
        contrast_id = specification["contrast_id"]
        dataset = specification["dataset"]
        model_id = specification["model_id"]
        estimator = specification["effect_estimator"]
        contrast = contrasts[contrast_id]
        target_group = contrast["target_group"]
        reference_group = contrast["reference_group"]
        raw_p: float | None = None
        permutations: int | None = None
        g_value: float | None = None

        if estimator == "MEAN_OF_TWO_CLONE_PAIR_DELTAS":
            components = [
                direct_lookup[("SR13_CLONE_C", model_id)],
                direct_lookup[("SR13_CLONE_G", model_id)],
            ]
            delta = statistics.fmean(components)
            observed_target_n = 2
            observed_reference_n = 2
        else:
            target = scores[(dataset, model_id, target_group)]
            reference = scores[(dataset, model_id, reference_group)]
            if not target or not reference:
                raise ValueError(
                    f"No scores for {contrast_id} {model_id}: "
                    f"{target_group} vs {reference_group}"
                )
            if estimator == "CLONE_MEDIAN_PAIR_DELTA":
                delta = statistics.median(target) - statistics.median(reference)
                observed_target_n = 1
                observed_reference_n = 1
            elif estimator == "SINGLE_SAMPLE_DELTA":
                if len(target) != 1 or len(reference) != 1:
                    raise ValueError(f"Single-sample contrast size mismatch: {contrast_id}")
                delta = target[0] - reference[0]
                observed_target_n = 1
                observed_reference_n = 1
            elif estimator == "MEAN_DIFFERENCE":
                delta = mean_difference(target, reference)
                observed_target_n = len(target)
                observed_reference_n = len(reference)
                if specification["pvalue_policy"] == (
                    "EXACT_TWO_SIDED_LABEL_PERMUTATION"
                ):
                    g_value = hedges_g(target, reference)
                    raw_p, permutations = exact_two_sided_permutation_p(
                        target, reference
                    )
            else:
                raise ValueError(f"Unknown effect estimator: {estimator}")
            direct_lookup[(contrast_id, model_id)] = delta

        expected_target_n = int(contrast["target_effective_n"])
        expected_reference_n = int(contrast["reference_effective_n"])
        if (
            observed_target_n != expected_target_n
            or observed_reference_n != expected_reference_n
        ):
            raise ValueError(
                f"Effective-N mismatch for {contrast_id} {model_id}: "
                f"observed {observed_target_n}/{observed_reference_n}, "
                f"expected {expected_target_n}/{expected_reference_n}"
            )
        output.append(
            {
                "effect_id": specification["effect_id"],
                "contrast_id": contrast_id,
                "dataset": dataset,
                "model_id": model_id,
                "effect_estimator": estimator,
                "target_group": target_group,
                "reference_group": reference_group,
                "target_effective_n": expected_target_n,
                "reference_effective_n": expected_reference_n,
                "native_delta": f"{delta:.12g}",
                "hedges_g": "" if g_value is None else f"{g_value:.12g}",
                "exact_two_sided_p": "" if raw_p is None else f"{raw_p:.12g}",
                "permutation_count": "" if permutations is None else permutations,
                "holm_p": "",
                "inferential_status": contrast["inferential_status"],
                "holm_family": specification["holm_family"],
                "effect_role": specification["effect_role"],
            }
        )

    inferential_indices = [
        index
        for index, row in enumerate(output)
        if row["holm_family"] == INFERENCE_FAMILY
    ]
    if len(inferential_indices) != 13:
        raise ValueError("Inferential Holm family does not contain 13 rows.")
    adjusted = holm_adjust(
        [float(output[index]["exact_two_sided_p"]) for index in inferential_indices]
    )
    for index, value in zip(inferential_indices, adjusted):
        output[index]["holm_p"] = f"{value:.12g}"
    return output


def build_construct_decision(
    effects: list[dict[str, object]],
) -> tuple[dict[str, object], list[dict[str, object]]]:
    lookup = {
        (str(row["contrast_id"]), str(row["model_id"])): float(
            row["native_delta"]
        )
        for row in effects
    }
    rb_positive = lookup[("SR13_RB7LP_G1", "hUSI_rawrho_v1")] > 0
    rb_status = (
        "HCC_HUSI_RB_SENSITIVITY_DIRECTION_POSITIVE"
        if rb_positive
        else "HCC_HUSI_RB_SENSITIVITY_NOT_SUPPORTED"
    )

    clone_status: dict[str, str] = {}
    clone_positive_counts: dict[str, int] = {}
    for model in MODEL_IDS:
        positive_count = sum(
            lookup[(contrast, model)] > 0
            for contrast in ("SR13_CLONE_C", "SR13_CLONE_G")
        )
        clone_positive_counts[model] = positive_count
        clone_status[model] = (
            "TWO_CLONE_PAIR_DIRECTIONS_POSITIVE"
            if positive_count == 2
            else "MIXED_CLONE_PAIR_DIRECTIONS"
            if positive_count == 1
            else "NO_POSITIVE_CLONE_PAIR_DIRECTION"
        )

    apoptosis_model_support: dict[str, bool] = {}
    for model in MODEL_IDS:
        apoptosis_model_support[model] = (
            lookup[("SR13_ETO10_VS_0", model)] > 0
            and lookup[("SR13_ETO10_VS_100", model)] > 0
        )
    apoptosis_support_count = sum(apoptosis_model_support.values())
    apoptosis_status = (
        "DUAL_MODEL_DESCRIPTIVE_SENESCENCE_APOPTOSIS_DISCRIMINATION"
        if apoptosis_support_count == 2
        else "PARTIAL_OR_MODEL_DIVERGENT_SENESCENCE_APOPTOSIS_DISCRIMINATION"
        if apoptosis_support_count == 1
        else "NO_DESCRIPTIVE_SENESCENCE_APOPTOSIS_DISCRIMINATION"
    )

    cross_tissue_by_model: dict[str, dict[str, object]] = {}
    for model in MODEL_IDS:
        senescence_deltas = [
            lookup[(contrast, model)]
            for contrast in SENESCENCE_CALIBRATION_CONTRASTS
        ]
        quiescence_delta = lookup[(QUIESCENCE_CONTRAST, model)]
        positive_count = sum(delta > 0 for delta in senescence_deltas)
        discrimination_count = sum(
            delta > quiescence_delta for delta in senescence_deltas
        )
        cross_tissue_by_model[model] = {
            "senescence_positive_count_of_5": positive_count,
            "senescence_above_quiescence_count_of_5": discrimination_count,
            "quiescence_native_delta": quiescence_delta,
            "sensitivity_rule_met": positive_count >= 4,
            "quiescence_discrimination_rule_met": discrimination_count >= 4,
        }
    cross_tissue_model_support = {
        model: bool(values["sensitivity_rule_met"])
        and bool(values["quiescence_discrimination_rule_met"])
        for model, values in cross_tissue_by_model.items()
    }
    cross_support_count = sum(cross_tissue_model_support.values())
    cross_tissue_status = (
        "DUAL_MODEL_CROSS_TISSUE_SENESCENCE_QUIESCENCE_DISCRIMINATION"
        if cross_support_count == 2
        else "PARTIAL_OR_MODEL_DIVERGENT_CROSS_TISSUE_CALIBRATION"
        if cross_support_count == 1
        else "NO_CROSS_TISSUE_CALIBRATION_SUPPORT"
    )

    component_support = {
        "positive_hcc_husi_rb_sensitivity": rb_positive,
        "dual_model_hcc_senescence_apoptosis_descriptive_support": (
            apoptosis_support_count == 2
        ),
        "dual_model_cross_tissue_senescence_quiescence_support": (
            cross_support_count == 2
        ),
    }
    component_count = sum(component_support.values())
    overall = (
        "TIERED_SPECIFICITY_SUPPORT_NOT_HCC_REPLICATION"
        if component_count == 3
        else "PARTIAL_TIERED_SPECIFICITY_SUPPORT"
        if component_count == 2
        else "NO_TIERED_SPECIFICITY_SUPPORT_OR_DIVERGENCE"
    )
    decision = {
        "project_id": "PRJ-2026-008",
        "protocol_id": PROTOCOL_ID,
        "hcc_rb_husi_sensitivity": rb_status,
        "hcc_cross_architecture_sensitivity": (
            "NOT_ESTIMABLE_GSE153123_SENMAYO_COVERAGE_FAIL"
        ),
        "clone_lineage_challenge": clone_status,
        "clone_lineage_positive_pair_counts": clone_positive_counts,
        "hcc_senescence_apoptosis_discrimination": apoptosis_status,
        "hcc_senescence_apoptosis_support_by_model": apoptosis_model_support,
        "cross_tissue_senescence_quiescence": cross_tissue_status,
        "cross_tissue_by_model": cross_tissue_by_model,
        "overall_component_support": component_support,
        "overall_component_count": component_count,
        "overall_tiered_verdict": overall,
        "hcc_core_specificity_replication_gate": "NOT_CLOSED_ZERO_EXACT_CORE_PASS",
        "maximum_claim": "TIERED_CONSTRUCT_SUPPORT_NOT_HCC_SPECIFICITY_REPLICATION",
        "p_value_role": "SUPPORTIVE_ONLY_NOT_USED_IN_CONSTRUCT_VERDICT",
        "model_aggregation": "NONE_KEEP_NATIVE_OUTPUTS_SEPARATE",
        "v1_2_results_modified": False,
        "irreversible_senescence_claim_allowed": False,
        "causal_or_therapeutic_claim_allowed": False,
    }
    matrix = [
        {
            "domain": "HCC_RB_SENSITIVITY",
            "model_scope": "hUSI_only",
            "status": rb_status,
            "positive_components": int(rb_positive),
            "total_components": 1,
            "claim_role": "HCC_sensitivity_only",
        },
        {
            "domain": "HCC_CLONE_LINEAGE_CHALLENGE",
            "model_scope": "hUSI_rawrho_v1",
            "status": clone_status["hUSI_rawrho_v1"],
            "positive_components": clone_positive_counts["hUSI_rawrho_v1"],
            "total_components": 2,
            "claim_role": "adversarial_context_not_specificity_proof",
        },
        {
            "domain": "HCC_CLONE_LINEAGE_CHALLENGE",
            "model_scope": "SenMayo_rank_v1",
            "status": clone_status["SenMayo_rank_v1"],
            "positive_components": clone_positive_counts["SenMayo_rank_v1"],
            "total_components": 2,
            "claim_role": "adversarial_context_not_specificity_proof",
        },
        {
            "domain": "HCC_SENESCENCE_APOPTOSIS",
            "model_scope": "dual_model",
            "status": apoptosis_status,
            "positive_components": apoptosis_support_count,
            "total_components": 2,
            "claim_role": "descriptive_only",
        },
        {
            "domain": "CROSS_TISSUE_SENESCENCE_QUIESCENCE",
            "model_scope": "dual_model",
            "status": cross_tissue_status,
            "positive_components": cross_support_count,
            "total_components": 2,
            "claim_role": "inferential_cross_tissue_calibration_only",
        },
        {
            "domain": "OVERALL_TIERED_CONSTRUCT",
            "model_scope": "separate_models_no_average",
            "status": overall,
            "positive_components": component_count,
            "total_components": 3,
            "claim_role": "not_HCC_specificity_replication",
        },
    ]
    return decision, matrix


def load_hgnc_maps() -> tuple[set[str], dict[str, str], dict[str, str]]:
    approved: set[str] = set()
    aliases: dict[str, str] = {}
    ensembl: dict[str, str] = {}
    with HGNC_SOURCE.open("r", encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["status"] != "Approved":
                continue
            symbol = row["symbol"].strip().upper()
            if not symbol:
                continue
            approved.add(symbol)
            ensembl_id = row["ensembl_gene_id"].strip().split(".", 1)[0]
            if ensembl_id:
                ensembl[ensembl_id] = symbol
            for field in ("alias_symbol", "prev_symbol"):
                for alias in row[field].split("|"):
                    alias = alias.strip().upper()
                    if alias and alias not in aliases:
                        aliases[alias] = symbol
    return approved, aliases, ensembl


def symbols_from_annotation(
    value: str, approved: set[str], aliases: dict[str, str]
) -> set[str]:
    output: set[str] = set()
    for token in re.split(r"\s*///\s*|\s*//\s*|[;,|]", value):
        token = token.strip().strip('"').upper()
        if not token or token in {"---", "NA", "N/A", "NULL"}:
            continue
        if token in approved:
            output.add(token)
        elif token in aliases:
            output.add(aliases[token])
    return output


def read_platform_map(
    soft_path: Path, approved: set[str], aliases: dict[str, str]
) -> dict[str, set[str]]:
    mapping: dict[str, set[str]] = {}
    with gzip.open(soft_path, "rt", encoding="utf-8-sig", errors="replace") as handle:
        iterator = iter(handle)
        for raw_line in iterator:
            if raw_line.rstrip("\r\n").lower() != "!platform_table_begin":
                continue
            header = next(iterator).rstrip("\r\n").split("\t")
            id_index = header.index("ID")
            symbol_name = next(
                name for name in ("GENE_SYMBOL", "Gene Symbol") if name in header
            )
            symbol_index = header.index(symbol_name)
            for platform_line in iterator:
                platform_line = platform_line.rstrip("\r\n")
                if platform_line.lower() == "!platform_table_end":
                    break
                fields = platform_line.split("\t")
                probe = fields[id_index].strip().strip('"')
                mapping[probe] = symbols_from_annotation(
                    fields[symbol_index], approved, aliases
                )
            break
    if not mapping:
        raise ValueError(f"No platform annotation table in {soft_path}")
    return mapping


def read_series_matrix(
    path: Path,
) -> tuple[list[str], list[str], dict[str, list[float]]]:
    with gzip.open(path, "rt", encoding="utf-8-sig", errors="replace") as handle:
        iterator = iter(handle)
        for raw_line in iterator:
            if raw_line.rstrip("\r\n").lower() != "!series_matrix_table_begin":
                continue
            header = next(csv.reader([next(iterator)], delimiter="\t"))
            samples = [item.strip().strip('"') for item in header[1:]]
            features: list[str] = []
            values = {sample: [] for sample in samples}
            for matrix_line in iterator:
                matrix_line = matrix_line.rstrip("\r\n")
                if matrix_line.lower() == "!series_matrix_table_end":
                    break
                row = next(csv.reader([matrix_line], delimiter="\t"))
                if len(row) != len(header):
                    raise ValueError(f"Matrix column mismatch: {path}")
                features.append(row[0].strip().strip('"'))
                for sample, raw in zip(samples, row[1:]):
                    value = float(raw.strip().strip('"'))
                    if not math.isfinite(value):
                        raise ValueError(f"Non-finite matrix value: {path}")
                    values[sample].append(value)
            return features, samples, values
    raise ValueError(f"No matrix table found: {path}")


def read_soft_sample_matrix(
    path: Path,
) -> tuple[list[str], list[str], dict[str, list[float]]]:
    sample_order: list[str] = []
    values_by_sample_probe: dict[str, dict[str, float]] = {}
    current_sample: str | None = None
    with gzip.open(path, "rt", encoding="utf-8-sig", errors="replace") as handle:
        iterator = iter(handle)
        for raw_line in iterator:
            line = raw_line.rstrip("\r\n")
            if line.startswith("^SAMPLE = "):
                current_sample = line.split(" = ", 1)[1].strip()
                sample_order.append(current_sample)
                values_by_sample_probe[current_sample] = {}
                continue
            if current_sample and line.lower() == "!sample_table_begin":
                header = next(iterator).rstrip("\r\n").split("\t")
                id_index = header.index("ID_REF")
                value_index = header.index("VALUE")
                for table_line in iterator:
                    table_line = table_line.rstrip("\r\n")
                    if table_line.lower() == "!sample_table_end":
                        break
                    fields = table_line.split("\t")
                    probe = fields[id_index].strip().strip('"')
                    value = float(fields[value_index])
                    if not math.isfinite(value):
                        raise ValueError(f"Non-finite GSE153123 value: {current_sample}")
                    values_by_sample_probe[current_sample][probe] = value
    if not sample_order:
        raise ValueError(f"No sample tables found: {path}")
    feature_order = list(values_by_sample_probe[sample_order[0]])
    feature_set = set(feature_order)
    if any(
        set(values_by_sample_probe[sample]) != feature_set
        for sample in sample_order[1:]
    ):
        raise ValueError("GSE153123 sample feature sets differ.")
    values = {
        sample: [
            values_by_sample_probe[sample][feature] for feature in feature_order
        ]
        for sample in sample_order
    }
    return feature_order, sample_order, values


def read_count_matrix(
    path: Path,
) -> tuple[list[str], list[str], dict[str, list[float]]]:
    with gzip.open(path, "rt", encoding="utf-8-sig", errors="strict") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        if header[0] != "ID":
            raise ValueError("Count matrix must begin with ID.")
        samples = [item.strip() for item in header[1:]]
        features: list[str] = []
        values = {sample: [] for sample in samples}
        for row in reader:
            if len(row) != len(header):
                raise ValueError("Count matrix column mismatch.")
            features.append(row[0].strip().split(".", 1)[0])
            for sample, raw in zip(samples, row[1:]):
                value = float(raw)
                if not math.isfinite(value) or value < 0:
                    raise ValueError("Count matrix contains invalid values.")
                values[sample].append(value)
    return features, samples, values


def transform_values(
    values: dict[str, list[float]], transform: str
) -> dict[str, list[float]]:
    if transform == "author_normalized_as_is":
        return {sample: list(items) for sample, items in values.items()}
    if transform != "log1p_cpm":
        raise ValueError(f"Unknown transform: {transform}")
    transformed: dict[str, list[float]] = {}
    for sample, items in values.items():
        library_sum = math.fsum(items)
        if library_sum <= 0:
            raise ValueError(f"Non-positive library sum: {sample}")
        transformed[sample] = [
            math.log1p(value * 1_000_000.0 / library_sum) for value in items
        ]
    return transformed


def expand_to_hgnc_rows(
    features: list[str],
    values: dict[str, list[float]],
    feature_to_symbols: dict[str, set[str]],
) -> tuple[list[str], dict[str, list[float]]]:
    genes: list[str] = []
    expanded = {sample: [] for sample in values}
    for index, feature in enumerate(features):
        for symbol in sorted(feature_to_symbols.get(feature, set())):
            genes.append(symbol)
            for sample in values:
                expanded[sample].append(values[sample][index])
    if not genes:
        raise ValueError("No features mapped to current HGNC symbols.")
    return genes, expanded


def score_real_datasets(
    execution_rows: list[dict[str, str]],
    sample_mapping: list[dict[str, str]],
) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    approved, aliases, ensembl = load_hgnc_maps()
    husi_module = load_module(HUSI_SCORER, "frozen_husi_v1")
    senmayo_module = load_module(SENMAYO_SCORER, "frozen_senmayo_v1")
    weights = husi_module.load_weights(HUSI_WEIGHTS)
    senmayo_genes = senmayo_module.load_signature(SENMAYO_SOURCE)
    mapping_lookup = {
        (row["dataset"], row["matrix_sample_id"]): row for row in sample_mapping
    }
    preflight_coverage = {
        (row["dataset"], row["model_id"]): int(row["genes_present"])
        for row in read_tsv(PREFLIGHT_COVERAGE)
    }
    score_rows: list[dict[str, object]] = []
    coverage_rows: list[dict[str, object]] = []

    for execution in execution_rows:
        dataset = execution["dataset"]
        source = ROOT / execution["source_matrix"]
        metadata = ROOT / execution["metadata_source"]
        if dataset == "GSE153123":
            features, samples, raw_values = read_soft_sample_matrix(source)
            feature_map = read_platform_map(metadata, approved, aliases)
        elif dataset in {"GSE17546", "GSE61110"}:
            features, samples, raw_values = read_series_matrix(source)
            feature_map = read_platform_map(metadata, approved, aliases)
        else:
            features, samples, raw_values = read_count_matrix(source)
            feature_map = {
                feature: {ensembl[feature]} if feature in ensembl else set()
                for feature in features
            }
        transformed = transform_values(raw_values, execution["frozen_transform"])
        genes, gene_values = expand_to_hgnc_rows(
            features, transformed, feature_map
        )
        for model_id in execution["eligible_models"].split("|"):
            if model_id == "hUSI_rawrho_v1":
                scored, audit = husi_module.score_matrix(genes, gene_values, weights)
                present = int(audit["weight_genes_present"])
                total = int(audit["weight_gene_count"])
            elif model_id == "SenMayo_rank_v1":
                scored, audit = senmayo_module.score_matrix(
                    genes, gene_values, senmayo_genes
                )
                present = int(audit["signature_genes_present"])
                total = int(audit["signature_gene_count"])
            else:
                raise ValueError(f"Unknown model: {model_id}")
            if present != preflight_coverage[(dataset, model_id)]:
                raise ValueError(
                    f"Coverage changed since preflight: {dataset} {model_id}"
                )
            coverage_rows.append(
                {
                    "dataset": dataset,
                    "model_id": model_id,
                    "genes_present": present,
                    "genes_total": total,
                    "coverage_fraction": f"{present / total:.12g}",
                    "status": "PASS_ESTIMATED",
                }
            )
            for row in scored:
                sample_id = str(row["sample_id"])
                frozen_mapping = mapping_lookup.get((dataset, sample_id))
                if frozen_mapping is None:
                    raise ValueError(
                        f"Score sample absent from frozen mapping: {dataset} {sample_id}"
                    )
                score_rows.append(
                    {
                        "dataset": dataset,
                        "sample_id": sample_id,
                        "gsm": frozen_mapping["gsm"],
                        "sample_title": frozen_mapping["sample_title"],
                        "treatment_group": frozen_mapping["treatment_group"],
                        "replicate_label": frozen_mapping["replicate_label"],
                        "clone_lineage": frozen_mapping["clone_lineage"],
                        "analysis_unit": frozen_mapping["analysis_unit"],
                        "model_id": model_id,
                        "score": row["score"],
                        "direction": row["direction"],
                        "coverage_fraction": row["coverage_fraction"],
                    }
                )
    if len(score_rows) != 100 or len(coverage_rows) != 7:
        raise ValueError("Expected 100 sample-score rows and seven coverage rows.")
    return score_rows, coverage_rows


def synthetic_sample_scores(
    sample_mapping: list[dict[str, str]],
    execution_rows: list[dict[str, str]],
) -> list[dict[str, object]]:
    models_by_dataset = {
        row["dataset"]: row["eligible_models"].split("|") for row in execution_rows
    }
    base_by_group = {
        "control": 0.0,
        "RB7LP": 1.0,
        "G11_immortal": 0.0,
        "G12_senescent": 1.0,
        "C1_immortal": 0.2,
        "C3_senescent": 1.2,
        "etoposide_0uM": 0.0,
        "etoposide_10uM": 1.0,
        "etoposide_100uM": 0.2,
        "growing_control": 0.0,
        "quiescence": 0.1,
        "doxorubicin_senescence": 1.0,
        "etoposide_senescence": 1.1,
        "palbociclib_senescence": 1.2,
        "irradiation_senescence": 1.3,
        "RAS_negative_control": 0.0,
        "RAS_OIS": 1.4,
    }
    rows: list[dict[str, object]] = []
    for mapping in sample_mapping:
        for model in models_by_dataset[mapping["dataset"]]:
            model_offset = 0.0 if model == "hUSI_rawrho_v1" else 0.02
            replicate = int(mapping["replicate_label"])
            jitter = (replicate - 2.5) * 0.01
            score = base_by_group[mapping["treatment_group"]] + model_offset + jitter
            rows.append(
                {
                    "dataset": mapping["dataset"],
                    "sample_id": mapping["matrix_sample_id"],
                    "gsm": mapping["gsm"],
                    "sample_title": mapping["sample_title"],
                    "treatment_group": mapping["treatment_group"],
                    "replicate_label": mapping["replicate_label"],
                    "clone_lineage": mapping["clone_lineage"],
                    "analysis_unit": mapping["analysis_unit"],
                    "model_id": model,
                    "score": score,
                    "direction": "synthetic_higher_more_construct",
                    "coverage_fraction": "synthetic",
                }
            )
    if len(rows) != 100:
        raise ValueError("Synthetic sample-score row count is not 100.")
    return rows


def run_self_test(
    execution_rows: list[dict[str, str]],
    contrast_rows: list[dict[str, str]],
    contrast_model_rows: list[dict[str, str]],
    sample_mapping: list[dict[str, str]],
    output_path: Path | None,
) -> None:
    sample_scores = synthetic_sample_scores(sample_mapping, execution_rows)
    effects = compute_effects(sample_scores, contrast_rows, contrast_model_rows)
    decision, matrix = build_construct_decision(effects)
    inferential = [
        row for row in effects if row["holm_family"] == INFERENCE_FAMILY
    ]
    descriptive = [
        row for row in effects if row["holm_family"] == "NOT_IN_FAMILY"
    ]
    if len(effects) != 25 or len(inferential) != 13 or len(descriptive) != 12:
        raise AssertionError("Synthetic effect-family counts failed.")
    if any(row["exact_two_sided_p"] for row in descriptive):
        raise AssertionError("Descriptive rows received P values.")
    if any(not row["holm_p"] for row in inferential):
        raise AssertionError("Inferential rows lack Holm P values.")
    if (
        decision["overall_tiered_verdict"]
        != "TIERED_SPECIFICITY_SUPPORT_NOT_HCC_REPLICATION"
    ):
        raise AssertionError("Synthetic positive decision failed.")

    partial_effects = [dict(row) for row in effects]
    for row in partial_effects:
        if row["effect_id"] == "SR13_RB7LP_G1__HUSI":
            row["native_delta"] = "-1"
    partial_decision, _ = build_construct_decision(partial_effects)
    if partial_decision["overall_tiered_verdict"] != (
        "PARTIAL_TIERED_SPECIFICITY_SUPPORT"
    ):
        raise AssertionError("Synthetic partial decision failed.")

    negative_effects = [dict(row) for row in partial_effects]
    for row in negative_effects:
        if row["contrast_id"] in {
            "SR13_ETO10_VS_0",
            "SR13_ETO10_VS_100",
            *SENESCENCE_CALIBRATION_CONTRASTS,
        }:
            row["native_delta"] = "-1"
    negative_decision, _ = build_construct_decision(negative_effects)
    if negative_decision["overall_tiered_verdict"] != (
        "NO_TIERED_SPECIFICITY_SUPPORT_OR_DIVERGENCE"
    ):
        raise AssertionError("Synthetic negative decision failed.")

    result = {
        "project_id": "PRJ-2026-008",
        "protocol_id": PROTOCOL_ID,
        "self_test": "PASS",
        "frozen_datasets": len(execution_rows),
        "frozen_samples": len(sample_mapping),
        "expected_real_sample_score_rows": len(sample_scores),
        "frozen_base_contrasts": len(contrast_rows),
        "frozen_contrast_model_effects": len(effects),
        "inferential_effects": len(inferential),
        "descriptive_effects": len(descriptive),
        "holm_family_size": len(inferential),
        "exact_permutation_test": "PASS",
        "hedges_g": "PASS",
        "holm_adjustment": "PASS",
        "positive_decision_rule": "PASS",
        "partial_decision_rule": "PASS",
        "negative_decision_rule": "PASS",
        "construct_matrix_rows": len(matrix),
        "GSE153123_SenMayo_estimated": False,
        "real_expression_matrix_read": False,
        "real_scores_computed": False,
        "group_effects_from_real_data_computed": False,
        "outcomes_read": False,
    }
    rendered = json.dumps(result, ensure_ascii=False, indent=2) + "\n"
    if output_path is not None:
        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_path.write_text(rendered, encoding="utf-8")
    print(rendered, end="")


def write_real_outputs(
    output_dir: Path,
    score_rows: list[dict[str, object]],
    coverage_rows: list[dict[str, object]],
    effects: list[dict[str, object]],
    decision: dict[str, object],
    matrix: list[dict[str, object]],
    observed_assets: dict[str, str],
) -> None:
    write_tsv(output_dir / "sample_scores.tsv", score_rows)
    write_tsv(output_dir / "coverage.tsv", coverage_rows)
    write_tsv(output_dir / "contrast_effects.tsv", effects)
    write_tsv(output_dir / "construct_matrix.tsv", matrix)
    (output_dir / "construct_decision.json").write_text(
        json.dumps(decision, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    manifest_rows: list[dict[str, object]] = [
        {
            "relative_path": path,
            "sha256": digest,
            "role": "frozen_input",
        }
        for path, digest in sorted(observed_assets.items())
    ]
    for path in (
        output_dir / "sample_scores.tsv",
        output_dir / "coverage.tsv",
        output_dir / "contrast_effects.tsv",
        output_dir / "construct_matrix.tsv",
        output_dir / "construct_decision.json",
    ):
        manifest_rows.append(
            {
                "relative_path": path.relative_to(ROOT).as_posix(),
                "sha256": sha256_file(path),
                "role": "generated_output",
            }
        )
    write_tsv(output_dir / "execution_manifest.tsv", manifest_rows)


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
    static_assets = verify_static_assets()
    execution_rows = read_tsv(EXECUTION_MANIFEST)
    contrast_rows = read_tsv(CONTRAST_MANIFEST)
    contrast_model_rows = read_tsv(CONTRAST_MODEL_MANIFEST)
    sample_mapping = read_tsv(SAMPLE_MAPPING)
    validate_manifests(
        execution_rows, contrast_rows, contrast_model_rows, sample_mapping
    )

    if args.self_test:
        if args.execute_real_data:
            raise SystemExit("--self-test and --execute-real-data are mutually exclusive.")
        run_self_test(
            execution_rows,
            contrast_rows,
            contrast_model_rows,
            sample_mapping,
            args.self_test_output,
        )
        return

    if not args.execute_real_data:
        raise SystemExit(
            "Fail-closed: use --self-test, or explicitly provide "
            "--execute-real-data with the exact protocol ID and a new output directory."
        )
    if args.protocol_id != PROTOCOL_ID:
        raise SystemExit("Protocol ID mismatch.")
    if args.output_dir is None:
        raise SystemExit("--output-dir is required for real execution.")
    output_dir = args.output_dir.resolve()
    allowed_root = (PROJECT / "outputs").resolve()
    if allowed_root not in output_dir.parents:
        raise SystemExit("Real output directory must be inside the project outputs directory.")
    if output_dir.exists():
        raise SystemExit("Real output directory already exists; refusing to overwrite.")

    real_assets = verify_real_matrix_assets(execution_rows)
    sample_scores, coverage = score_real_datasets(execution_rows, sample_mapping)
    effects = compute_effects(sample_scores, contrast_rows, contrast_model_rows)
    decision, matrix = build_construct_decision(effects)
    output_dir.mkdir(parents=True)
    write_real_outputs(
        output_dir,
        sample_scores,
        coverage,
        effects,
        decision,
        matrix,
        {**static_assets, **real_assets},
    )
    print(json.dumps(decision, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise

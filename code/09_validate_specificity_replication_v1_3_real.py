#!/usr/bin/env python3
"""Independent standard-library validation of frozen v1.3 real outputs."""

from __future__ import annotations

import csv
import hashlib
import itertools
import json
import math
import statistics
from collections import defaultdict
from pathlib import Path


PROJECT = Path(__file__).resolve().parents[1]
ROOT = Path(__file__).resolve().parents[4]
OUTPUT = PROJECT / "outputs" / "specificity_replication_v1_3_real_execution"
CONTRASTS = PROJECT / "data" / "specificity_replication_v1_3_contrast_manifest.tsv"
CONTRAST_MODELS = (
    PROJECT / "data" / "specificity_replication_v1_3_contrast_model_manifest.tsv"
)
MODELS = ("hUSI_rawrho_v1", "SenMayo_rank_v1")
INFERENCE_FAMILY = "SR13_INFERENTIAL_13"
SENESCENCE_CONTRASTS = (
    "SR13_IMR90_DOXO",
    "SR13_IMR90_ETO",
    "SR13_IMR90_PALBO",
    "SR13_IMR90_IRRAD",
    "SR13_IMR90_RAS",
)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest().upper()


def mean_delta(target: list[float], reference: list[float]) -> float:
    return statistics.fmean(target) - statistics.fmean(reference)


def hedges_g(target: list[float], reference: list[float]) -> float:
    n1, n0 = len(target), len(reference)
    variance = (
        (n1 - 1) * statistics.variance(target)
        + (n0 - 1) * statistics.variance(reference)
    ) / (n1 + n0 - 2)
    pooled_sd = math.sqrt(variance)
    if pooled_sd == 0:
        return math.nan
    d = mean_delta(target, reference) / pooled_sd
    correction = 1 - 3 / (4 * (n1 + n0) - 9)
    return correction * d


def exact_two_sided_permutation(
    target: list[float], reference: list[float]
) -> tuple[float, int]:
    combined = target + reference
    target_n = len(target)
    observed = abs(mean_delta(target, reference))
    extreme = 0
    total = 0
    indices = range(len(combined))
    for chosen in itertools.combinations(indices, target_n):
        chosen_set = set(chosen)
        perm_target = [combined[i] for i in indices if i in chosen_set]
        perm_reference = [combined[i] for i in indices if i not in chosen_set]
        if abs(mean_delta(perm_target, perm_reference)) >= observed - 1e-15:
            extreme += 1
        total += 1
    return extreme / total, total


def holm(raw: dict[str, float]) -> dict[str, float]:
    ordered = sorted(raw, key=lambda key: (raw[key], key))
    m = len(ordered)
    adjusted: dict[str, float] = {}
    running = 0.0
    for rank, key in enumerate(ordered):
        candidate = min(1.0, (m - rank) * raw[key])
        running = max(running, candidate)
        adjusted[key] = running
    return adjusted


def main() -> None:
    scores = read_tsv(OUTPUT / "sample_scores.tsv")
    effects = read_tsv(OUTPUT / "contrast_effects.tsv")
    contrasts = {row["contrast_id"]: row for row in read_tsv(CONTRASTS)}
    effect_contract = read_tsv(CONTRAST_MODELS)
    decisions = json.loads(
        (OUTPUT / "construct_decision.json").read_text(encoding="utf-8")
    )

    if len(scores) != 100 or len({row["sample_id"] for row in scores}) != 53:
        raise ValueError("Unexpected sample-score or biological-sample count.")
    if len(effects) != 25 or len(effect_contract) != 25:
        raise ValueError("Unexpected effect count.")

    score_index: dict[tuple[str, str, str], list[float]] = defaultdict(list)
    for row in scores:
        score_index[(row["dataset"], row["model_id"], row["treatment_group"])].append(
            float(row["score"])
        )

    recomputed: dict[str, dict[str, float | int | None]] = {}
    for row in effect_contract:
        effect_id = row["effect_id"]
        contrast_id = row["contrast_id"]
        dataset = row["dataset"]
        model = row["model_id"]
        estimator = row["effect_estimator"]
        contrast = contrasts[contrast_id]

        if estimator == "MEAN_OF_TWO_CLONE_PAIR_DELTAS":
            suffix = "HUSI" if model == "hUSI_rawrho_v1" else "SENMAYO"
            native = statistics.fmean(
                [
                    float(recomputed[f"SR13_CLONE_C__{suffix}"]["native_delta"]),
                    float(recomputed[f"SR13_CLONE_G__{suffix}"]["native_delta"]),
                ]
            )
            recomputed[effect_id] = {
                "native_delta": native,
                "hedges_g": None,
                "exact_two_sided_p": None,
                "permutation_count": None,
            }
            continue

        target = score_index[(dataset, model, contrast["target_group"])]
        reference = score_index[(dataset, model, contrast["reference_group"])]
        if estimator == "CLONE_MEDIAN_PAIR_DELTA":
            native = statistics.median(target) - statistics.median(reference)
        else:
            native = mean_delta(target, reference)

        if row["holm_family"] == INFERENCE_FAMILY:
            p_value, permutations = exact_two_sided_permutation(target, reference)
            effect_size = hedges_g(target, reference)
        else:
            p_value, permutations, effect_size = None, None, None
        recomputed[effect_id] = {
            "native_delta": native,
            "hedges_g": effect_size,
            "exact_two_sided_p": p_value,
            "permutation_count": permutations,
        }

    raw_p = {
        effect_id: float(values["exact_two_sided_p"])
        for effect_id, values in recomputed.items()
        if values["exact_two_sided_p"] is not None
    }
    adjusted = holm(raw_p)

    output_index = {row["effect_id"]: row for row in effects}
    maximum_differences = {
        "native_delta": 0.0,
        "hedges_g": 0.0,
        "exact_two_sided_p": 0.0,
        "holm_p": 0.0,
    }
    for effect_id, values in recomputed.items():
        observed = output_index[effect_id]
        maximum_differences["native_delta"] = max(
            maximum_differences["native_delta"],
            abs(float(observed["native_delta"]) - float(values["native_delta"])),
        )
        if values["hedges_g"] is not None:
            maximum_differences["hedges_g"] = max(
                maximum_differences["hedges_g"],
                abs(float(observed["hedges_g"]) - float(values["hedges_g"])),
            )
            maximum_differences["exact_two_sided_p"] = max(
                maximum_differences["exact_two_sided_p"],
                abs(
                    float(observed["exact_two_sided_p"])
                    - float(values["exact_two_sided_p"])
                ),
            )
            maximum_differences["holm_p"] = max(
                maximum_differences["holm_p"],
                abs(float(observed["holm_p"]) - adjusted[effect_id]),
            )
            if int(observed["permutation_count"]) != values["permutation_count"]:
                raise ValueError(f"Permutation-count mismatch: {effect_id}")
        elif any(
            observed[field]
            for field in ("hedges_g", "exact_two_sided_p", "permutation_count", "holm_p")
        ):
            raise ValueError(f"Descriptive row has inferential output: {effect_id}")

    tolerance = 1e-9
    if any(value > tolerance for value in maximum_differences.values()):
        raise ValueError(f"Numerical validation failed: {maximum_differences}")

    delta = {
        effect_id: float(values["native_delta"])
        for effect_id, values in recomputed.items()
    }
    hcc_rb = delta["SR13_RB7LP_G1__HUSI"] > 0
    hcc_apoptosis = {
        "hUSI_rawrho_v1": (
            delta["SR13_ETO10_VS_0__HUSI"] > 0
            and delta["SR13_ETO10_VS_100__HUSI"] > 0
        ),
        "SenMayo_rank_v1": (
            delta["SR13_ETO10_VS_0__SENMAYO"] > 0
            and delta["SR13_ETO10_VS_100__SENMAYO"] > 0
        ),
    }
    cross_tissue: dict[str, bool] = {}
    cross_counts: dict[str, dict[str, int]] = {}
    for model, suffix in (
        ("hUSI_rawrho_v1", "HUSI"),
        ("SenMayo_rank_v1", "SENMAYO"),
    ):
        senescence = [delta[f"{contrast}__{suffix}"] for contrast in SENESCENCE_CONTRASTS]
        quiescence = delta[f"SR13_IMR90_QUIESC__{suffix}"]
        positive = sum(value > 0 for value in senescence)
        above = sum(value > quiescence for value in senescence)
        cross_counts[model] = {"positive": positive, "above_quiescence": above}
        cross_tissue[model] = positive >= 4 and above >= 4

    component_count = int(hcc_rb) + int(all(hcc_apoptosis.values())) + int(
        all(cross_tissue.values())
    )
    verdict = {
        3: "TIERED_SPECIFICITY_SUPPORT_NOT_HCC_REPLICATION",
        2: "PARTIAL_TIERED_SPECIFICITY_SUPPORT",
        1: "NO_TIERED_SPECIFICITY_SUPPORT_OR_DIVERGENCE",
        0: "NO_TIERED_SPECIFICITY_SUPPORT_OR_DIVERGENCE",
    }[component_count]
    if decisions["overall_component_count"] != component_count:
        raise ValueError("Overall component-count mismatch.")
    if decisions["overall_tiered_verdict"] != verdict:
        raise ValueError("Overall verdict mismatch.")
    if decisions["hcc_senescence_apoptosis_support_by_model"] != hcc_apoptosis:
        raise ValueError("HCC senescence-apoptosis decision mismatch.")
    for model, counts in cross_counts.items():
        observed = decisions["cross_tissue_by_model"][model]
        if observed["senescence_positive_count_of_5"] != counts["positive"]:
            raise ValueError(f"Cross-tissue positive-count mismatch: {model}")
        if (
            observed["senescence_above_quiescence_count_of_5"]
            != counts["above_quiescence"]
        ):
            raise ValueError(f"Cross-tissue quiescence comparison mismatch: {model}")

    execution_manifest = read_tsv(OUTPUT / "execution_manifest.tsv")
    generated = [row for row in execution_manifest if row["role"] == "generated_output"]
    for row in generated:
        path = ROOT / row["relative_path"]
        if sha256(path) != row["sha256"]:
            raise ValueError(f"Generated-output hash mismatch: {path}")

    validation = {
        "project_id": "PRJ-2026-008",
        "protocol_id": "PRJ008_SPECIFICITY_SCORE_EXEC_V1_3",
        "validation": "PASS",
        "method": "independent_python_standard_library_recomputation",
        "sample_score_rows": len(scores),
        "unique_biological_samples": len({row["sample_id"] for row in scores}),
        "effect_rows": len(effects),
        "inferential_effect_rows": len(raw_p),
        "descriptive_effect_rows": len(effects) - len(raw_p),
        "maximum_absolute_differences": maximum_differences,
        "generated_output_hashes": "PASS",
        "hcc_rb_husi_sensitivity_positive": hcc_rb,
        "hcc_senescence_apoptosis_support_by_model": hcc_apoptosis,
        "cross_tissue_support_by_model": cross_tissue,
        "overall_component_count": component_count,
        "overall_tiered_verdict": verdict,
        "outcomes_read": False,
        "v1_2_results_modified": False,
    }
    (OUTPUT / "independent_validation.json").write_text(
        json.dumps(validation, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(validation, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

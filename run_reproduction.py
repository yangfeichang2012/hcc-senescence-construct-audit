#!/usr/bin/env python3
"""Portable reproduction of the reported PRJ-2026-008 analyses.

The default command starts from deposited sample-level derived source data.
With ``--from-geo``, it first reconstructs the frozen scores from hash-verified
public GEO processed files. Both routes reproduce the reported downstream
statistics and locked decision without refitting or retuning the stopped model.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
import json
import math
import platform
import statistics
import subprocess
import sys
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path


ROOT = Path(__file__).resolve().parent
CONFIG = ROOT / "config"
SOURCE = ROOT / "source_data"
RESULTS = ROOT / "results"
OUTPUT = ROOT / "reproduced"
MODEL_IDS = ("hUSI_rawrho_v1", "SenMayo_rank_v1")
MODEL_MODULES = (
    "HUSI_CORE",
    "E2F_EXIT",
    "P53_DAMAGE",
    "APOPTOSIS",
    "HYPOXIA",
    "EMT",
)
CONFOUNDER_MODULES = ("P53_DAMAGE", "APOPTOSIS", "HYPOXIA", "EMT")
TOLERANCE = 1e-9


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--from-geo",
        action="store_true",
        help=(
            "First rebuild expression-derived scores from the 10 public GEO "
            "accessions, then reproduce all downstream frozen results."
        ),
    )
    parser.add_argument(
        "--geo-cache",
        type=Path,
        default=ROOT / "geo_cache",
        help="Download/cache directory used with --from-geo.",
    )
    parser.add_argument(
        "--no-download",
        action="store_true",
        help="With --from-geo, require a complete hash-valid local cache.",
    )
    return parser.parse_args()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        raise ValueError(f"Refusing to write an empty table: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def mean_difference(target: list[float], reference: list[float]) -> float:
    return statistics.fmean(target) - statistics.fmean(reference)


def hedges_g(target: list[float], reference: list[float]) -> float | None:
    nt, nr = len(target), len(reference)
    if nt < 2 or nr < 2:
        return None
    pooled = (
        (nt - 1) * statistics.variance(target)
        + (nr - 1) * statistics.variance(reference)
    ) / (nt + nr - 2)
    if pooled <= 0:
        return None
    denominator = 4 * (nt + nr) - 9
    if denominator <= 0:
        return None
    return (1 - 3 / denominator) * mean_difference(target, reference) / math.sqrt(
        pooled
    )


def exact_two_sided_permutation_p(
    target: list[float], reference: list[float]
) -> tuple[float, int]:
    pooled = target + reference
    target_n = len(target)
    observed = abs(mean_difference(target, reference))
    extreme = 0
    total = 0
    indices = range(len(pooled))
    for target_indices in itertools.combinations(indices, target_n):
        selected = set(target_indices)
        perm_target = [pooled[index] for index in indices if index in selected]
        perm_reference = [pooled[index] for index in indices if index not in selected]
        if abs(mean_difference(perm_target, perm_reference)) >= observed - 1e-15:
            extreme += 1
        total += 1
    return extreme / total, total


def holm_adjust(values: list[float]) -> list[float]:
    order = sorted(range(len(values)), key=lambda index: (values[index], index))
    adjusted = [0.0] * len(values)
    running = 0.0
    for rank, index in enumerate(order):
        running = max(running, min(1.0, (len(values) - rank) * values[index]))
        adjusted[index] = running
    return adjusted


def compare_rows(
    observed: list[dict[str, object]],
    expected_path: Path,
    keys: tuple[str, ...],
    numeric_fields: tuple[str, ...],
) -> dict[str, object]:
    expected = read_tsv(expected_path)
    observed_map = {
        tuple(str(row[key]) for key in keys): row for row in observed
    }
    expected_map = {
        tuple(str(row[key]) for key in keys): row for row in expected
    }
    if set(observed_map) != set(expected_map):
        raise AssertionError(
            f"Identity mismatch for {expected_path}: "
            f"{set(observed_map) ^ set(expected_map)}"
        )
    maximum = 0.0
    comparisons = 0
    for key in sorted(expected_map):
        for field in numeric_fields:
            observed_value = str(observed_map[key].get(field, ""))
            expected_value = str(expected_map[key].get(field, ""))
            if observed_value == "" and expected_value == "":
                continue
            difference = abs(float(observed_value) - float(expected_value))
            maximum = max(maximum, difference)
            comparisons += 1
            if difference > TOLERANCE:
                raise AssertionError(
                    f"{expected_path.name} {key} {field}: "
                    f"{observed_value} != {expected_value}"
                )
    return {
        "expected_file": expected_path.relative_to(ROOT).as_posix(),
        "rows": len(expected),
        "numeric_comparisons": comparisons,
        "maximum_absolute_difference": maximum,
        "tolerance": TOLERANCE,
        "status": "PASS",
    }


def reproduce_v1_2() -> tuple[list[dict[str, object]], dict[str, object]]:
    scores = read_tsv(SOURCE / "v1_2_sample_scores.tsv")
    contrasts = read_tsv(CONFIG / "perturbation_score_contrast_manifest.tsv")
    grouped: dict[tuple[str, str, str], list[float]] = defaultdict(list)
    for row in scores:
        grouped[(row["dataset"], row["model_id"], row["metadata_group"])].append(
            float(row["score"])
        )
    effects: list[dict[str, object]] = []
    for contrast in contrasts:
        models = MODEL_IDS if contrast["model_scope"] == "BOTH" else (MODEL_IDS[0],)
        for model_id in models:
            target = grouped[
                (contrast["dataset"], model_id, contrast["target_group"])
            ]
            reference = grouped[
                (contrast["dataset"], model_id, contrast["reference_group"])
            ]
            p_value, allocations = exact_two_sided_permutation_p(target, reference)
            g_value = hedges_g(target, reference)
            effects.append(
                {
                    "contrast_id": contrast["contrast_id"],
                    "dataset": contrast["dataset"],
                    "construct_family": contrast["construct_family"],
                    "analysis_tier": contrast["analysis_tier"],
                    "model_id": model_id,
                    "target_group": contrast["target_group"],
                    "reference_group": contrast["reference_group"],
                    "target_n": len(target),
                    "reference_n": len(reference),
                    "native_delta": mean_difference(target, reference),
                    "hedges_g": "" if g_value is None else g_value,
                    "exact_permutation_p": p_value,
                    "allocation_count": allocations,
                    "holm_p_all_11_tests": "",
                    "expected_native_delta": contrast["expected_native_delta"],
                    "primary_decision_eligible": contrast[
                        "primary_decision_eligible"
                    ],
                    "interpretation": contrast["interpretation"],
                }
            )
    adjusted = holm_adjust(
        [float(row["exact_permutation_p"]) for row in effects]
    )
    for row, value in zip(effects, adjusted):
        row["holm_p_all_11_tests"] = value
    verification = compare_rows(
        effects,
        RESULTS / "v1_2" / "contrast_effects.tsv",
        ("contrast_id", "model_id"),
        (
            "native_delta",
            "hedges_g",
            "exact_permutation_p",
            "holm_p_all_11_tests",
        ),
    )
    return effects, verification


def reproduce_v1_3() -> tuple[list[dict[str, object]], dict[str, object]]:
    scores = read_tsv(SOURCE / "v1_3_sample_scores.tsv")
    contrasts = {
        row["contrast_id"]: row
        for row in read_tsv(CONFIG / "specificity_replication_v1_3_contrast_manifest.tsv")
    }
    specifications = read_tsv(
        CONFIG / "specificity_replication_v1_3_contrast_model_manifest.tsv"
    )
    grouped: dict[tuple[str, str, str], list[float]] = defaultdict(list)
    for row in scores:
        grouped[(row["dataset"], row["model_id"], row["treatment_group"])].append(
            float(row["score"])
        )
    direct_lookup: dict[tuple[str, str], float] = {}
    effects: list[dict[str, object]] = []
    for specification in specifications:
        contrast = contrasts[specification["contrast_id"]]
        model_id = specification["model_id"]
        estimator = specification["effect_estimator"]
        raw_p: float | None = None
        permutations: int | None = None
        g_value: float | None = None
        if estimator == "MEAN_OF_TWO_CLONE_PAIR_DELTAS":
            delta = statistics.fmean(
                [
                    direct_lookup[("SR13_CLONE_C", model_id)],
                    direct_lookup[("SR13_CLONE_G", model_id)],
                ]
            )
            target_n = reference_n = 2
        else:
            target = grouped[
                (specification["dataset"], model_id, contrast["target_group"])
            ]
            reference = grouped[
                (specification["dataset"], model_id, contrast["reference_group"])
            ]
            if estimator == "CLONE_MEDIAN_PAIR_DELTA":
                delta = statistics.median(target) - statistics.median(reference)
                target_n = reference_n = 1
            elif estimator == "SINGLE_SAMPLE_DELTA":
                delta = target[0] - reference[0]
                target_n = reference_n = 1
            elif estimator == "MEAN_DIFFERENCE":
                delta = mean_difference(target, reference)
                target_n, reference_n = len(target), len(reference)
                if (
                    specification["pvalue_policy"]
                    == "EXACT_TWO_SIDED_LABEL_PERMUTATION"
                ):
                    g_value = hedges_g(target, reference)
                    raw_p, permutations = exact_two_sided_permutation_p(
                        target, reference
                    )
            else:
                raise ValueError(f"Unknown estimator: {estimator}")
            direct_lookup[(specification["contrast_id"], model_id)] = delta
        effects.append(
            {
                "effect_id": specification["effect_id"],
                "contrast_id": specification["contrast_id"],
                "dataset": specification["dataset"],
                "model_id": model_id,
                "effect_estimator": estimator,
                "target_group": contrast["target_group"],
                "reference_group": contrast["reference_group"],
                "target_effective_n": target_n,
                "reference_effective_n": reference_n,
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
    indices = [
        index
        for index, row in enumerate(effects)
        if row["holm_family"] == "SR13_INFERENTIAL_13"
    ]
    adjusted = holm_adjust(
        [float(effects[index]["exact_two_sided_p"]) for index in indices]
    )
    for index, value in zip(indices, adjusted):
        effects[index]["holm_p"] = f"{value:.12g}"
    verification = compare_rows(
        effects,
        RESULTS / "v1_3" / "contrast_effects.tsv",
        ("effect_id",),
        ("native_delta", "hedges_g", "exact_two_sided_p", "holm_p"),
    )
    return effects, verification


def held_out(metadata: dict[str, str], split: dict[str, str]) -> bool:
    if split["split_type"] == "leave_one_study_out":
        return metadata["dataset"] == split["held_out_unit"]
    if split["split_type"] == "leave_one_perturbation_family_out":
        return metadata["perturbation_family"] == split["held_out_unit"]
    return False


def median(values: list[float]) -> float:
    if not values:
        raise AssertionError("Missing values for a frozen group.")
    return statistics.median(values)


def reproduce_v2() -> tuple[
    list[dict[str, object]],
    list[dict[str, object]],
    list[dict[str, object]],
    list[dict[str, object]],
    dict[str, object],
    list[dict[str, object]],
]:
    centered = read_tsv(SOURCE / "v2_centered_module_scores.tsv")
    parameters = {
        row["fold_id"]: row for row in read_tsv(SOURCE / "v2_fold_parameters.tsv")
    }
    splits = read_tsv(CONFIG / "model_development_v2_split_manifest.tsv")
    labels = read_tsv(CONFIG / "model_development_v2_label_manifest.tsv")
    modules: dict[tuple[str, str], dict[str, float]] = defaultdict(dict)
    metadata: dict[tuple[str, str], dict[str, str]] = {}
    for row in centered:
        key = (row["dataset"], row["sample_id"])
        metadata[key] = row
        if row["module_id"] in MODEL_MODULES and row["centered_score"] != "":
            modules[key][row["module_id"]] = float(row["centered_score"])
    predictions: dict[str, dict[tuple[str, str], float]] = {}
    for fold_id, parameter in parameters.items():
        fold_predictions: dict[tuple[str, str], float] = {}
        for key, sample_modules in modules.items():
            z = {
                module: (
                    sample_modules[module] - float(parameter[f"{module.lower()}_median"])
                )
                / float(parameter[f"{module.lower()}_scale"])
                for module in MODEL_MODULES
            }
            confounder = max(0.0, *(z[module] for module in CONFOUNDER_MODULES))
            linear = (
                float(parameter["beta0_intercept"])
                + float(parameter["beta1_core"]) * z["HUSI_CORE"]
                + float(parameter["beta2_exit"]) * z["E2F_EXIT"]
                + float(parameter["beta3_confounder"]) * confounder
            )
            fold_predictions[key] = 1 / (
                1 + math.exp(-max(-700.0, min(700.0, linear)))
            )
        predictions[fold_id] = fold_predictions

    def grouped(fold_id: str) -> dict[tuple[str, str, str], list[float]]:
        output: dict[tuple[str, str, str], list[float]] = defaultdict(list)
        for key, value in predictions[fold_id].items():
            row = metadata[key]
            output[(row["dataset"], row["cell_model"], row["group"])].append(
                value
            )
        return output

    transport: list[dict[str, object]] = []
    for split in splits:
        if split["split_type"] == "final_development_fit":
            continue
        values = grouped(split["fold_id"])
        for label in labels:
            if (
                not label["use_role"].startswith("TRAIN_")
                or label["use_role"] == "TRAIN_REFERENCE"
                or not held_out(label, split)
            ):
                continue
            target = values[
                (label["dataset"], label["cell_model"], label["group_id"])
            ]
            reference = values[
                (label["dataset"], label["cell_model"], label["reference_group"])
            ]
            target_median, reference_median = median(target), median(reference)
            transport.append(
                {
                    "fold_id": split["fold_id"],
                    "split_type": split["split_type"],
                    "held_out_unit": split["held_out_unit"],
                    "dataset": label["dataset"],
                    "cell_model": label["cell_model"],
                    "target_group": label["group_id"],
                    "reference_group": label["reference_group"],
                    "perturbation_family": label["perturbation_family"],
                    "label": label["label"],
                    "target_n": len(target),
                    "reference_n": len(reference),
                    "target_median_probability": target_median,
                    "reference_median_probability": reference_median,
                    "probability_delta": target_median - reference_median,
                    "target_crosses_0_5": target_median >= 0.5,
                }
            )

    final_grouped = grouped("FINAL_FIT")
    adversarial: list[dict[str, object]] = []
    for label in labels:
        if "ADVERSARIAL" not in label["use_role"]:
            continue
        target = final_grouped[
            (label["dataset"], label["cell_model"], label["group_id"])
        ]
        reference = final_grouped[
            (label["dataset"], label["cell_model"], label["reference_group"])
        ]
        target_median, reference_median = median(target), median(reference)
        adversarial.append(
            {
                "dataset": label["dataset"],
                "cell_model": label["cell_model"],
                "target_group": label["group_id"],
                "reference_group": label["reference_group"],
                "perturbation_family": label["perturbation_family"],
                "target_n": len(target),
                "reference_n": len(reference),
                "target_median_probability": target_median,
                "reference_median_probability": reference_median,
                "probability_delta": target_median - reference_median,
                "target_crosses_0_5": target_median >= 0.5,
                "training_allowed": "NO",
            }
        )

    imr90_grouped = grouped("LOSO_GSE162175")
    quiescence = imr90_grouped[("GSE162175", "IMR90", "quiescence")]
    imr90: list[dict[str, object]] = []
    for group in (
        "doxorubicin_senescence",
        "etoposide_senescence",
        "palbociclib_senescence",
        "irradiation_senescence",
        "RAS_OIS",
    ):
        target = imr90_grouped[("GSE162175", "IMR90", group)]
        delta = median(target) - median(quiescence)
        imr90.append(
            {
                "fold_id": "LOSO_GSE162175",
                "target_group": group,
                "reference_group": "quiescence",
                "target_n": len(target),
                "reference_n": len(quiescence),
                "target_median_probability": median(target),
                "reference_median_probability": median(quiescence),
                "probability_delta": delta,
                "passes": delta > 0,
            }
        )

    final_probabilities: list[dict[str, object]] = []
    final_parameter = parameters["FINAL_FIT"]
    for key in sorted(modules):
        sample_modules = modules[key]
        z = {
            module: (
                sample_modules[module]
                - float(final_parameter[f"{module.lower()}_median"])
            )
            / float(final_parameter[f"{module.lower()}_scale"])
            for module in MODEL_MODULES
        }
        confounder = max(0.0, *(z[module] for module in CONFOUNDER_MODULES))
        row = metadata[key]
        probability = predictions["FINAL_FIT"][key]
        final_probabilities.append(
            {
                "dataset": key[0],
                "sample_id": key[1],
                "cell_model": row["cell_model"],
                "group": row["group"],
                "core_z": z["HUSI_CORE"],
                "exit_z": z["E2F_EXIT"],
                "confounder_max_z": confounder,
                "candidate_probability": probability,
                "threshold": 0.5,
                "classified_positive": probability >= 0.5,
            }
        )

    transport_check = compare_rows(
        transport,
        RESULTS / "v2" / "internal_transport.tsv",
        ("fold_id", "dataset", "target_group"),
        (
            "target_median_probability",
            "reference_median_probability",
            "probability_delta",
        ),
    )
    adversarial_check = compare_rows(
        adversarial,
        RESULTS / "v2" / "adversarial_checks.tsv",
        ("dataset", "cell_model", "target_group"),
        (
            "target_median_probability",
            "reference_median_probability",
            "probability_delta",
        ),
    )
    imr90_check = compare_rows(
        imr90,
        RESULTS / "v2" / "imr90_vs_quiescence.tsv",
        ("target_group",),
        (
            "target_median_probability",
            "reference_median_probability",
            "probability_delta",
        ),
    )
    final_check = compare_rows(
        final_probabilities,
        SOURCE / "v2_final_sample_probabilities.tsv",
        ("dataset", "sample_id"),
        ("core_z", "exit_z", "confounder_max_z", "candidate_probability"),
    )

    lookup = {
        (row["dataset"], row["cell_model"], row["target_group"]): row
        for row in adversarial
    }
    hcc_axes = {
        ("GSE261099", "senescent"): {"LOSO_GSE261099", "LOPO_TGFB"},
        ("GSE288534", "palbociclib"): {"LOSO_GSE288534", "LOPO_CDK4_6"},
        ("GSE153123", "RB7LP"): {"LOSO_GSE153123", "LOPO_RB_AXIS"},
    }
    required_hcc = [
        row
        for row in transport
        if (row["dataset"], row["target_group"]) in hcc_axes
        and row["fold_id"] in hcc_axes[(row["dataset"], row["target_group"])]
    ]
    hcc_pass = len(required_hcc) == 6 and all(
        float(row["probability_delta"]) > 0 for row in required_hcc
    )
    imr90_count = sum(bool(row["passes"]) for row in imr90)
    hypoxia = [
        lookup[("GSE279929", cell, "hypoxia")]
        for cell in ("Huh7", "97H", "HepG2")
    ]
    hypoxia_triggers = sum(
        float(row["probability_delta"]) > 0
        and bool(row["target_crosses_0_5"])
        for row in hypoxia
    )
    hnf4_stop = (
        float(lookup[("GSE260862", "Huh7", "pt3h2")]["probability_delta"]) > 0
        and float(
            lookup[
                ("GSE29084", "HepG2", "hnf4a_knockdown")
            ]["probability_delta"]
        )
        > 0
    )
    decision = {
        "hcc_all_required_probability_deltas_positive": hcc_pass,
        "imr90_senescence_modes_above_quiescence": imr90_count,
        "hypoxia_context_triggers": hypoxia_triggers,
        "hypoxia_specificity_stop": hypoxia_triggers >= 2,
        "both_hnf4a_challenges_increase_probability": hnf4_stop,
        "verdict": (
            "DEVELOPMENTAL_MODEL_INTERNAL_TRANSPORT_PASS_SPECIFICITY_PROMOTION_STOP"
            if hcc_pass and imr90_count >= 4 and (hypoxia_triggers >= 2 or hnf4_stop)
            else "DECISION_MISMATCH"
        ),
    }
    expected_decision = json.loads(
        (RESULTS / "v2" / "decision.json").read_text(encoding="utf-8")
    )
    for key, value in decision.items():
        if expected_decision[key] != value:
            raise AssertionError(
                f"v2 decision mismatch for {key}: {value} != {expected_decision[key]}"
            )
    verifications = [
        transport_check,
        adversarial_check,
        imr90_check,
        final_check,
    ]
    return (
        transport,
        adversarial,
        imr90,
        final_probabilities,
        decision,
        verifications,
    )


def verify_source_manifest() -> None:
    manifest = read_tsv(SOURCE / "SOURCE_DATA_MANIFEST.tsv")
    for row in manifest:
        path = ROOT / row["path"]
        if not path.is_file():
            raise FileNotFoundError(path)
        if path.stat().st_size != int(row["bytes"]):
            raise AssertionError(f"Byte-count mismatch: {path}")
        if sha256(path) != row["sha256"]:
            raise AssertionError(f"SHA-256 mismatch: {path}")


def main() -> None:
    args = parse_args()
    started = datetime.now(timezone.utc)
    upstream_summary = None
    if args.from_geo:
        command = [
            sys.executable,
            str(ROOT / "run_accession_to_score.py"),
            "--cache",
            str(args.geo_cache),
            "--output",
            str(ROOT / "reproduced_from_geo"),
        ]
        if args.no_download:
            command.append("--no-download")
        subprocess.run(command, check=True, cwd=ROOT)
        upstream_summary = json.loads(
            (ROOT / "reproduced_from_geo" / "accession_to_score_summary.json").read_text(
                encoding="utf-8"
            )
        )
        if upstream_summary.get("status") != "PASS":
            raise AssertionError("The accession-to-score reconstruction did not pass.")
    verify_source_manifest()
    OUTPUT.mkdir(exist_ok=True)
    v1_2, v1_2_check = reproduce_v1_2()
    v1_3, v1_3_check = reproduce_v1_3()
    (
        transport,
        adversarial,
        imr90,
        final_probabilities,
        decision,
        v2_checks,
    ) = reproduce_v2()
    write_tsv(OUTPUT / "v1_2_contrast_effects.tsv", v1_2)
    write_tsv(OUTPUT / "v1_3_contrast_effects.tsv", v1_3)
    write_tsv(OUTPUT / "v2_internal_transport.tsv", transport)
    write_tsv(OUTPUT / "v2_adversarial_checks.tsv", adversarial)
    write_tsv(OUTPUT / "v2_imr90_vs_quiescence.tsv", imr90)
    write_tsv(OUTPUT / "v2_final_sample_probabilities.tsv", final_probabilities)
    summary = {
        "project_id": "PRJ-2026-008",
        "reproduction_scope": (
            "GEO-accession-to-score-to-reported-statistics-and-decisions"
            if args.from_geo
            else "sample-level-derived-data-to-reported-statistics-and-decisions"
        ),
        "expression_to_score_rebuild_in_scope": args.from_geo,
        "model_refitting_in_scope": False,
        "scientific_results_changed": False,
        "upstream_accession_to_score": upstream_summary,
        "v1_2": v1_2_check,
        "v1_3": v1_3_check,
        "v2": v2_checks,
        "locked_v2_decision": decision,
        "hash_stability": {
            "fixed_bitwise_outputs": 6,
            "fixed_hash_registry": "reproduced/OUTPUT_HASHES.tsv",
            "run_specific_files_excluded_from_fixed_hash_registry": [
                "reproduced/reproduction_summary.json",
                "reproduced/clean_run_log.json",
            ],
            "reason": (
                "The summary and clean-run log contain run timestamps and elapsed "
                "time. Their contents are auditable for a given run but are not "
                "promised to have invariant SHA-256 values across runs."
            ),
        },
        "status": "PASS",
    }
    (OUTPUT / "reproduction_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    output_files = sorted(
        path for path in OUTPUT.iterdir() if path.is_file()
    )
    hash_rows = [
        {
            "path": path.relative_to(ROOT).as_posix(),
            "bytes": path.stat().st_size,
            "sha256": sha256(path),
        }
        for path in output_files
        if path.name
        not in {
            "OUTPUT_HASHES.tsv",
            "clean_run_log.json",
            "reproduction_summary.json",
        }
    ]
    write_tsv(OUTPUT / "OUTPUT_HASHES.tsv", hash_rows)
    finished = datetime.now(timezone.utc)
    log = {
        "command": (
            "python run_reproduction.py --from-geo"
            if args.from_geo
            else "python run_reproduction.py"
        ),
        "python": sys.version,
        "platform": platform.platform(),
        "started_utc": started.isoformat(),
        "finished_utc": finished.isoformat(),
        "elapsed_seconds": (finished - started).total_seconds(),
        "random_numbers_used": False,
        "random_seed": "NOT_APPLICABLE",
        "source_manifest_verified": True,
        "output_files_hashed": len(hash_rows),
        "status": "PASS",
    }
    (OUTPUT / "clean_run_log.json").write_text(
        json.dumps(log, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps({"status": "PASS", "output": str(OUTPUT)}, indent=2))


if __name__ == "__main__":
    main()

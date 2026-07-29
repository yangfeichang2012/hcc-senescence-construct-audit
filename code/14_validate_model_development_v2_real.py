#!/usr/bin/env python3
"""Independent post-run validation for model-development v2 real execution.

This validator does not import the execution script and never reads expression
matrices. It rebuilds all 10 frozen fits from the written centered module
scores, recomputes probabilities and decision gates, and verifies the execution
manifest hashes.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import statistics
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import scipy
from scipy.optimize import minimize


PROJECT = Path(__file__).resolve().parents[1]
ROOT = Path(__file__).resolve().parents[4]
DATA = PROJECT / "data"
OUT = PROJECT / "outputs" / "model_development_v2_real_execution"
MODEL_MODULES = (
    "HUSI_CORE", "E2F_EXIT", "P53_DAMAGE", "APOPTOSIS", "HYPOXIA", "EMT"
)
CONFOUNDERS = ("P53_DAMAGE", "APOPTOSIS", "HYPOXIA", "EMT")
TOLERANCE = 1e-9


def require(condition: bool, message: str) -> None:
    if not condition:
        raise RuntimeError(message)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def median(values: list[float]) -> float:
    return float(statistics.median(values))


def build_samples(
    centered: list[dict[str, str]],
) -> tuple[
    dict[tuple[str, str], dict[str, Any]],
    list[dict[str, Any]],
]:
    samples: dict[tuple[str, str], dict[str, Any]] = {}
    for row in centered:
        key = (row["dataset"], row["sample_id"])
        item = samples.setdefault(key, {
            "dataset": row["dataset"],
            "sample_id": row["sample_id"],
            "cell_model": row["cell_model"],
            "group": row["group"],
            "label": 1 if row["label"] == "senescence" else 0,
            "group_total_weight": (
                float(row["group_total_weight"])
                if row["group_total_weight"] else 0.0
            ),
            "perturbation_family": row["perturbation_family"],
            "use_role": row["use_role"],
            "modules": {},
        })
        if row["module_id"] in MODEL_MODULES:
            require(row["centered_score"] != "", f"Missing candidate score: {key}")
            item["modules"][row["module_id"]] = float(row["centered_score"])
    require(len(samples) == 92, f"Expected 92 samples, found {len(samples)}")
    for key, item in samples.items():
        require(set(item["modules"]) == set(MODEL_MODULES),
                f"Candidate module set incomplete: {key}")
    training = [
        item.copy() for item in samples.values()
        if str(item["use_role"]).startswith("TRAIN_")
    ]
    group_counts: dict[tuple[str, str, str], int] = defaultdict(int)
    for item in training:
        group_counts[(item["dataset"], item["cell_model"], item["group"])] += 1
    for item in training:
        count = group_counts[(item["dataset"], item["cell_model"], item["group"])]
        item["weight"] = item["group_total_weight"] / count
    require(len(training) == 50, f"Expected 50 training samples, found {len(training)}")
    return samples, training


def robust_parameters(rows: list[dict[str, Any]]) -> dict[str, tuple[float, float]]:
    result: dict[str, tuple[float, float]] = {}
    for module in MODEL_MODULES:
        values = np.asarray([row["modules"][module] for row in rows], dtype=float)
        center = float(np.median(values))
        scale = 1.4826 * float(np.median(np.abs(values - center)))
        require(math.isfinite(scale) and scale > 0, f"Invalid robust scale: {module}")
        result[module] = (center, scale)
    return result


def feature_vector(
    modules: dict[str, float],
    robust: dict[str, tuple[float, float]],
) -> np.ndarray:
    z = {
        module: (modules[module] - robust[module][0]) / robust[module][1]
        for module in MODEL_MODULES
    }
    confounder = max(0.0, *(z[module] for module in CONFOUNDERS))
    return np.asarray([z["HUSI_CORE"], z["E2F_EXIT"], confounder], dtype=float)


def fit(rows: list[dict[str, Any]]) -> tuple[
    np.ndarray, dict[str, tuple[float, float]], float
]:
    robust = robust_parameters(rows)
    x = np.vstack([feature_vector(row["modules"], robust) for row in rows])
    y = np.asarray([row["label"] for row in rows], dtype=float)
    weights = np.asarray([row["weight"] for row in rows], dtype=float)
    require(set(y.tolist()) == {0.0, 1.0}, "Training fold lacks a class.")

    def objective(beta: np.ndarray) -> tuple[float, np.ndarray]:
        linear = beta[0] + x @ beta[1:]
        loss = np.sum(weights * (np.logaddexp(0.0, linear) - y * linear))
        loss += 0.5 * np.sum(beta[1:] ** 2)
        probability = 1.0 / (1.0 + np.exp(-np.clip(linear, -700, 700)))
        residual = weights * (probability - y)
        gradient = np.empty(4, dtype=float)
        gradient[0] = np.sum(residual)
        gradient[1:] = x.T @ residual + beta[1:]
        return float(loss), gradient

    result = minimize(
        objective,
        np.zeros(4, dtype=float),
        method="L-BFGS-B",
        jac=True,
        bounds=[(None, None), (0.0, None), (0.0, None), (None, 0.0)],
        options={"maxiter": 10_000, "ftol": 2.220446049250313e-09},
    )
    require(bool(result.success), f"Independent optimizer failed: {result.message}")
    return np.asarray(result.x, dtype=float), robust, float(result.fun)


def held_out(row: dict[str, Any], split: dict[str, str]) -> bool:
    if split["split_type"] == "leave_one_study_out":
        return row["dataset"] == split["held_out_unit"]
    if split["split_type"] == "leave_one_perturbation_family_out":
        return row["perturbation_family"] == split["held_out_unit"]
    if split["split_type"] == "final_development_fit":
        return False
    raise RuntimeError(f"Unknown split type: {split['split_type']}")


def probability(beta: np.ndarray, vector: np.ndarray) -> float:
    linear = float(beta[0] + vector @ beta[1:])
    return 1.0 / (1.0 + math.exp(-max(-700.0, min(700.0, linear))))


def grouped(
    predictions: dict[tuple[str, str], float],
    samples: dict[tuple[str, str], dict[str, Any]],
) -> dict[tuple[str, str, str], list[float]]:
    result: dict[tuple[str, str, str], list[float]] = defaultdict(list)
    for key, value in predictions.items():
        item = samples[key]
        result[(item["dataset"], item["cell_model"], item["group"])].append(value)
    return result


def compare_float(observed: str | float, expected: float, label: str) -> float:
    difference = abs(float(observed) - float(expected))
    require(difference <= TOLERANCE, f"{label} differs by {difference}")
    return difference


def main() -> None:
    require(scipy.__version__ == "1.16.3", f"SciPy version changed: {scipy.__version__}")
    centered = read_tsv(OUT / "centered_module_scores.tsv")
    labels = read_tsv(DATA / "model_development_v2_label_manifest.tsv")
    splits = read_tsv(DATA / "model_development_v2_split_manifest.tsv")
    observed_fits = {
        row["fold_id"]: row for row in read_tsv(OUT / "fold_parameters.tsv")
    }
    samples, training = build_samples(centered)
    fit_objects: dict[str, tuple[np.ndarray, dict[str, tuple[float, float]]]] = {}
    predictions: dict[str, dict[tuple[str, str], float]] = {}
    maximum_difference = 0.0
    for split in splits:
        train = (
            list(training)
            if split["split_type"] == "final_development_fit"
            else [row for row in training if not held_out(row, split)]
        )
        beta, robust, objective = fit(train)
        fold = split["fold_id"]
        observed = observed_fits[fold]
        for index, field in enumerate((
            "beta0_intercept", "beta1_core", "beta2_exit", "beta3_confounder"
        )):
            maximum_difference = max(
                maximum_difference,
                compare_float(observed[field], beta[index], f"{fold}/{field}"),
            )
        for module in MODEL_MODULES:
            for suffix, expected in zip(("median", "scale"), robust[module]):
                field = f"{module.lower()}_{suffix}"
                maximum_difference = max(
                    maximum_difference,
                    compare_float(observed[field], expected, f"{fold}/{field}"),
                )
        maximum_difference = max(
            maximum_difference,
            compare_float(observed["objective"], objective, f"{fold}/objective"),
        )
        fit_objects[fold] = (beta, robust)
        predictions[fold] = {
            key: probability(beta, feature_vector(item["modules"], robust))
            for key, item in samples.items()
        }

    final_rows = {
        (row["dataset"], row["sample_id"]): row
        for row in read_tsv(OUT / "final_sample_probabilities.tsv")
    }
    beta, robust = fit_objects["FINAL_FIT"]
    for key, item in samples.items():
        vector = feature_vector(item["modules"], robust)
        observed = final_rows[key]
        for field, expected in zip(
            ("core_z", "exit_z", "confounder_max_z"), vector
        ):
            maximum_difference = max(
                maximum_difference,
                compare_float(observed[field], expected, f"{key}/{field}"),
            )
        maximum_difference = max(
            maximum_difference,
            compare_float(
                observed["candidate_probability"],
                predictions["FINAL_FIT"][key],
                f"{key}/candidate_probability",
            ),
        )

    observed_transport = read_tsv(OUT / "internal_transport.tsv")
    for row in observed_transport:
        group_values = grouped(predictions[row["fold_id"]], samples)
        target = median(group_values[(row["dataset"], row["cell_model"], row["target_group"])])
        reference = median(group_values[(row["dataset"], row["cell_model"], row["reference_group"])])
        maximum_difference = max(
            maximum_difference,
            compare_float(row["target_median_probability"], target, "transport target"),
            compare_float(row["reference_median_probability"], reference, "transport reference"),
            compare_float(row["probability_delta"], target - reference, "transport delta"),
        )

    observed_adversarial = read_tsv(OUT / "adversarial_checks.tsv")
    final_grouped = grouped(predictions["FINAL_FIT"], samples)
    for row in observed_adversarial:
        target = median(final_grouped[(row["dataset"], row["cell_model"], row["target_group"])])
        reference = median(final_grouped[(row["dataset"], row["cell_model"], row["reference_group"])])
        maximum_difference = max(
            maximum_difference,
            compare_float(row["target_median_probability"], target, "adversarial target"),
            compare_float(row["reference_median_probability"], reference, "adversarial reference"),
            compare_float(row["probability_delta"], target - reference, "adversarial delta"),
        )

    imr90_rows = read_tsv(OUT / "imr90_vs_quiescence.tsv")
    imr90_grouped = grouped(predictions["LOSO_GSE162175"], samples)
    imr90_pass_count = 0
    for row in imr90_rows:
        target = median(imr90_grouped[("GSE162175", "IMR90", row["target_group"])])
        reference = median(imr90_grouped[("GSE162175", "IMR90", "quiescence")])
        delta = target - reference
        maximum_difference = max(
            maximum_difference,
            compare_float(row["probability_delta"], delta, "IMR90 delta"),
        )
        imr90_pass_count += int(delta > 0)

    decision = json.loads((OUT / "decision.json").read_text(encoding="utf-8"))
    required_hcc = [
        row for row in observed_transport
        if (
            (row["dataset"], row["target_group"], row["fold_id"]) in {
                ("GSE261099", "senescent", "LOSO_GSE261099"),
                ("GSE261099", "senescent", "LOPO_TGFB"),
                ("GSE288534", "palbociclib", "LOSO_GSE288534"),
                ("GSE288534", "palbociclib", "LOPO_CDK4_6"),
                ("GSE153123", "RB7LP", "LOSO_GSE153123"),
                ("GSE153123", "RB7LP", "LOPO_RB_AXIS"),
            }
        )
    ]
    hcc_pass = len(required_hcc) == 6 and all(
        float(row["probability_delta"]) > 0 for row in required_hcc
    )
    adversarial_lookup = {
        (row["dataset"], row["cell_model"], row["target_group"]): row
        for row in observed_adversarial
    }
    hypoxia_triggers = sum(
        float(adversarial_lookup[("GSE279929", cell, "hypoxia")]["probability_delta"]) > 0
        and adversarial_lookup[("GSE279929", cell, "hypoxia")]["target_crosses_0_5"] == "True"
        for cell in ("Huh7", "97H", "HepG2")
    )
    hnf4_stop = (
        float(adversarial_lookup[("GSE260862", "Huh7", "pt3h2")]["probability_delta"]) > 0
        and float(adversarial_lookup[("GSE29084", "HepG2", "hnf4a_knockdown")]["probability_delta"]) > 0
    )
    damage_flag = (
        float(adversarial_lookup[("GSE47739", "HepG2", "senescent")]["probability_delta"]) > 0
    )
    apoptosis_flag = (
        float(adversarial_lookup[("GSE61110", "HepG2", "etoposide_100uM")]["probability_delta"]) > 0
    )
    require(decision["hcc_all_required_probability_deltas_positive"] == hcc_pass,
            "HCC decision mismatch.")
    require(decision["imr90_senescence_modes_above_quiescence"] == imr90_pass_count,
            "IMR90 decision mismatch.")
    require(decision["hypoxia_context_triggers"] == hypoxia_triggers,
            "Hypoxia decision mismatch.")
    require(decision["both_hnf4a_challenges_increase_probability"] == hnf4_stop,
            "HNF4A decision mismatch.")
    require(decision["damage_sensitivity_flag"] == damage_flag,
            "Damage decision mismatch.")
    require(decision["apoptosis_sensitivity_flag"] == apoptosis_flag,
            "Apoptosis decision mismatch.")

    manifest = read_tsv(OUT / "execution_manifest.tsv")
    generated = [row for row in manifest if row["role"] == "GENERATED_REAL_OUTPUT"]
    require(len(generated) == 10, f"Expected 10 generated manifest rows, found {len(generated)}")
    for row in generated:
        path = OUT / Path(row["file"]).name
        require(path.stat().st_size == int(row["bytes"]), f"Size mismatch: {path.name}")
        require(sha256_file(path) == row["sha256"], f"Hash mismatch: {path.name}")

    result = {
        "project_id": "PRJ-2026-008",
        "protocol_id": "PRJ008_HCC_SENESCENCE_MODEL_DEVELOPMENT_V2_0",
        "execution_contract_id": "PRJ008_HCC_SENESCENCE_MODEL_DEVELOPMENT_EXEC_V2_0_3",
        "validation": "PASS",
        "scipy_version": scipy.__version__,
        "centered_rows_read": len(centered),
        "biological_samples_reconstructed": len(samples),
        "training_samples_reconstructed": len(training),
        "model_fits_recomputed": len(fit_objects),
        "final_probabilities_recomputed": len(samples),
        "transport_rows_recomputed": len(observed_transport),
        "adversarial_rows_recomputed": len(observed_adversarial),
        "imr90_rows_recomputed": len(imr90_rows),
        "generated_files_hash_verified": len(generated),
        "maximum_numeric_difference": maximum_difference,
        "numeric_tolerance": TOLERANCE,
        "decision_recomputed": True,
        "expression_matrices_reread": False,
        "model_retrained_for_selection": False,
        "threshold_retuned": False,
    }
    (OUT / "independent_validation.json").write_text(
        json.dumps(result, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

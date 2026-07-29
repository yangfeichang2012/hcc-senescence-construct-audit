#!/usr/bin/env python3
"""Fail-closed validation for the frozen HCC model-development v2.0 protocol.

This validator reads protocol and manifest structure plus frozen source hashes.
It does not read any expression values, calculate module scores, compare groups,
fit a model, or inspect GSE279929 directions.
"""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path


PROJECT = Path(__file__).resolve().parents[1]
ROOT = Path(__file__).resolve().parents[4]
DATA = PROJECT / "data"
OUTPUT = PROJECT / "outputs" / "model_development_v2_protocol"

PROTOCOL = DATA / "model_development_v2_protocol.json"
MODULES = DATA / "model_development_v2_module_manifest.tsv"
LABELS = DATA / "model_development_v2_label_manifest.tsv"
DATASETS = DATA / "model_development_v2_dataset_manifest.tsv"
SPLITS = DATA / "model_development_v2_split_manifest.tsv"
DOWNLOADS = DATA / "model_development_v2_download_manifest.tsv"
REPORT = PROJECT / "14-HCC衰老模型开发协议-v2.0冻结.md"

EXPECTED_PROTOCOL_ID = "PRJ008_HCC_SENESCENCE_MODEL_DEVELOPMENT_V2_0"
EXPECTED_MODEL_ENTRIES = {
    "CORE_FEATURE": 1,
    "EXIT_FEATURE": 1,
    "CONFOUNDER_COMPONENT": 4,
    "ORTHOGONAL_AUDIT_ONLY": 1,
    "LINEAGE_FLAG_ONLY": 2,
}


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


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest().upper()


def require(condition: bool, message: str) -> None:
    if not condition:
        raise RuntimeError(message)


def gene_count(row: dict[str, str], path: Path) -> int:
    if row["feature_id"] == "HUSI_CORE":
        with path.open("r", encoding="utf-8-sig", newline="") as handle:
            return sum(1 for _ in csv.DictReader(handle))
    if row["feature_id"] == "SENMAYO_SASP":
        return sum(
            item["signature"] == "SenMayo"
            for item in read_tsv(path)
        )
    first = path.read_text(encoding="utf-8-sig").splitlines()[0]
    return len(first.split("\t")) - 2


def validate_contract(protocol: dict[str, object]) -> None:
    require(protocol["protocol_id"] == EXPECTED_PROTOCOL_ID, "Protocol ID mismatch.")
    require(
        protocol["status"] == "FROZEN_BEFORE_MINIMAL_MATRIX_DOWNLOAD",
        "Protocol is not frozen before download.",
    )
    require(
        protocol["claim_ceiling"]
        == "DEVELOPMENTAL_HCC_CALIBRATED_SENESCENCE_MODEL_NOT_EXTERNALLY_VALIDATED",
        "Claim ceiling mismatch.",
    )
    estimator = protocol["estimator"]
    require(estimator["family"] == "weighted_constrained_ridge_logistic_regression",
            "Estimator family mismatch.")
    require(estimator["l2_lambda"] == 1.0, "L2 lambda is not frozen at 1.")
    require(estimator["threshold"] == 0.5, "Threshold is not frozen at 0.5.")
    require(estimator["threshold_tuning"] is False, "Threshold tuning is enabled.")
    require(estimator["feature_selection"] is False, "Feature selection is enabled.")
    require(estimator["hyperparameter_search"] is False,
            "Hyperparameter search is enabled.")
    require(protocol["splits"]["random_sample_split"] is False,
            "Random sample splitting is enabled.")
    require(protocol["splits"]["adversarial_datasets_never_enter_training"] is True,
            "Adversarial training exclusion is not frozen.")
    authorization = protocol["current_authorization"]
    require(authorization["protocol_freeze"] is True, "Protocol freeze not authorized.")
    require(authorization["minimal_matrix_download_and_preflight"] is True,
            "Minimal download not authorized.")
    require(authorization["real_model_training"] is False,
            "Real model training was incorrectly authorized.")
    require(authorization["score_direction_viewing"] is False,
            "Score-direction viewing was incorrectly authorized.")


def main() -> None:
    protocol = json.loads(PROTOCOL.read_text(encoding="utf-8"))
    modules = read_tsv(MODULES)
    labels = read_tsv(LABELS)
    datasets = read_tsv(DATASETS)
    splits = read_tsv(SPLITS)
    downloads = read_tsv(DOWNLOADS)

    validate_contract(protocol)
    require(len(modules) == 9, "Module count is not 9.")
    observed_entries: dict[str, int] = {}
    module_checks: list[dict[str, object]] = []
    for row in modules:
        observed_entries[row["model_entry"]] = (
            observed_entries.get(row["model_entry"], 0) + 1
        )
        path = ROOT / row["source_path"]
        require(path.exists(), f"Missing frozen module source: {path}")
        observed_hash = sha256_file(path)
        require(observed_hash == row["source_sha256"],
                f"Module source hash mismatch: {row['feature_id']}")
        observed_count = gene_count(row, path)
        require(observed_count == int(row["expected_gene_count"]),
                f"Gene count mismatch: {row['feature_id']}")
        require(float(row["minimum_coverage"]) == 0.80,
                f"Coverage threshold mismatch: {row['feature_id']}")
        module_checks.append(
            {
                "feature_id": row["feature_id"],
                "source_hash": "PASS",
                "expected_gene_count": int(row["expected_gene_count"]),
                "observed_gene_count": observed_count,
                "coverage_threshold": row["minimum_coverage"],
                "status": "PASS",
            }
        )
    require(observed_entries == EXPECTED_MODEL_ENTRIES,
            "Model-entry partition mismatch.")

    require(len(datasets) == 10, "Dataset count is not 10.")
    training = [row for row in datasets if row["training_allowed"] == "YES"]
    adversarial = [row for row in datasets if row["training_allowed"] == "NO"]
    require(len(training) == 4 and len(adversarial) == 6,
            "Training/adversarial dataset partition mismatch.")
    require({row["dataset"] for row in training}
            == {"GSE261099", "GSE288534", "GSE153123", "GSE162175"},
            "Frozen training dataset set mismatch.")
    existing_checks: list[dict[str, object]] = []
    for row in datasets:
        if row["matrix_sha256"] == "PENDING_POST_FREEZE_DOWNLOAD":
            require(row["dataset"] == "GSE279929",
                    "Unexpected pending matrix hash.")
            require(not (ROOT / row["matrix_path"]).exists(),
                    "GSE279929 matrix exists before protocol validation.")
            continue
        path = ROOT / row["matrix_path"]
        require(path.exists(), f"Missing existing matrix: {path}")
        observed_hash = sha256_file(path)
        require(observed_hash == row["matrix_sha256"],
                f"Existing matrix hash mismatch: {row['dataset']}")
        existing_checks.append(
            {
                "dataset": row["dataset"],
                "matrix_hash": "PASS",
                "training_allowed": row["training_allowed"],
                "status": "PASS",
            }
        )

    positive_groups = [
        row for row in labels
        if row["use_role"] == "TRAIN_POSITIVE"
    ]
    reference_groups = [
        row for row in labels
        if row["use_role"] in {"TRAIN_REFERENCE", "TRAIN_NEGATIVE"}
    ]
    hcc_positive_axes = {
        (row["dataset"], row["perturbation_family"])
        for row in positive_groups
        if row["cell_model"] != "IMR90"
    }
    hcc_positive_models = {
        row["cell_model"] for row in positive_groups if row["cell_model"] != "IMR90"
    }
    high_cross_tissue = [
        row for row in positive_groups
        if row["dataset"] == "GSE162175" and row["label_confidence"] == "HIGH"
    ]
    require(len(hcc_positive_axes) == 3, "HCC positive-axis count is not 3.")
    require(len(hcc_positive_models) == 2, "HCC positive cell-model count is not 2.")
    require(len(high_cross_tissue) == 5,
            "Cross-tissue high-confidence positive count is not 5.")
    require(len(reference_groups) >= 6, "Reference/negative group count is too small.")
    require(all(row["use_role"] != "TRAIN_POSITIVE"
                for row in labels if row["dataset"] == "GSE279929"),
            "GSE279929 entered training labels.")

    require(len(splits) == 10, "Split count is not 10.")
    require(sum(row["split_type"] == "leave_one_study_out" for row in splits) == 4,
            "LOSO split count mismatch.")
    require(sum(row["split_type"] == "leave_one_perturbation_family_out"
                for row in splits) == 5,
            "LOPO split count mismatch.")
    require(all("random" not in row["split_type"].lower() for row in splits),
            "Random split found.")

    require(len(downloads) == 3, "Minimal download file count is not 3.")
    require({row["dataset"] for row in downloads} == {"GSE279929"},
            "More than one new dataset is authorized.")
    require(sum(int(row["expected_bytes"]) for row in downloads) == 28_819_910,
            "Expected minimal download byte total mismatch.")
    require(all("FASTQ" not in row["file_role"].upper()
                and "BAM" not in row["file_role"].upper()
                and "SRA" not in row["file_role"].upper()
                for row in downloads),
            "Raw sequencing artifact was authorized.")

    forbidden = [
        PROJECT / "outputs" / "model_development_v2_training",
        PROJECT / "outputs" / "model_development_v2_scores",
    ]
    require(not any(path.exists() for path in forbidden),
            "Training or score output exists before training GO.")

    self_tests = [
        {"test": "reject_wrong_protocol_id", "passed": False},
        {"test": "reject_random_sample_split", "passed": False},
        {"test": "reject_threshold_tuning", "passed": False},
        {"test": "reject_real_training_authorization", "passed": False},
        {"test": "reject_extra_download_dataset", "passed": False},
    ]
    mutations = []
    wrong = json.loads(json.dumps(protocol))
    wrong["protocol_id"] = "WRONG"
    mutations.append(wrong)
    wrong = json.loads(json.dumps(protocol))
    wrong["splits"]["random_sample_split"] = True
    mutations.append(wrong)
    wrong = json.loads(json.dumps(protocol))
    wrong["estimator"]["threshold_tuning"] = True
    mutations.append(wrong)
    wrong = json.loads(json.dumps(protocol))
    wrong["current_authorization"]["real_model_training"] = True
    mutations.append(wrong)
    for index, mutation in enumerate(mutations):
        try:
            validate_contract(mutation)
        except RuntimeError:
            self_tests[index]["passed"] = True
    try:
        require({row["dataset"] for row in downloads + [
            {"dataset": "GSE000000"}
        ]} == {"GSE279929"}, "extra")
    except RuntimeError:
        self_tests[4]["passed"] = True
    require(all(row["passed"] for row in self_tests), "Fail-closed self-test failed.")

    OUTPUT.mkdir(parents=True, exist_ok=True)
    write_tsv(OUTPUT / "module_source_integrity.tsv", module_checks)
    write_tsv(OUTPUT / "existing_matrix_integrity.tsv", existing_checks)
    (OUTPUT / "protocol_self_test.json").write_text(
        json.dumps(
            {
                "protocol_id": EXPECTED_PROTOCOL_ID,
                "tests": self_tests,
                "passed": sum(row["passed"] for row in self_tests),
                "total": len(self_tests),
                "status": "PASS",
            },
            ensure_ascii=False,
            indent=2,
        ) + "\n",
        encoding="utf-8",
    )

    freeze_files = [
        REPORT, PROTOCOL, MODULES, LABELS, DATASETS, SPLITS, DOWNLOADS,
        Path(__file__),
    ]
    freeze_rows = []
    for path in freeze_files:
        freeze_rows.append(
            {
                "file": path.relative_to(ROOT).as_posix(),
                "bytes": path.stat().st_size,
                "sha256": sha256_file(path),
                "status": "FROZEN",
            }
        )
    write_tsv(OUTPUT / "protocol_freeze_manifest.tsv", freeze_rows)

    summary = {
        "project_id": "PRJ-2026-008",
        "protocol_id": EXPECTED_PROTOCOL_ID,
        "protocol_status": "FROZEN_BEFORE_MINIMAL_MATRIX_DOWNLOAD",
        "module_sources": len(modules),
        "module_source_integrity": "PASS",
        "existing_matrices": len(existing_checks),
        "existing_matrix_integrity": "PASS",
        "training_datasets": len(training),
        "adversarial_datasets": len(adversarial),
        "hcc_positive_axes": len(hcc_positive_axes),
        "hcc_positive_cell_models": len(hcc_positive_models),
        "cross_tissue_high_confidence_positive_groups": len(high_cross_tissue),
        "splits": len(splits),
        "new_download_datasets": 1,
        "new_download_files": len(downloads),
        "expected_new_download_bytes": sum(
            int(row["expected_bytes"]) for row in downloads
        ),
        "real_model_training_authorized": False,
        "score_direction_viewing_authorized": False,
        "new_expression_matrix_read": 0,
        "real_model_fit": 0,
        "validation": "PASS",
    }
    (OUTPUT / "protocol_freeze_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

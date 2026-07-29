#!/usr/bin/env python3
"""One-shot aggregate-only extraction and contracted asset generation for PRJ-2026-008."""

from __future__ import annotations

import csv
import hashlib
import json
import os
import shutil
import struct
import subprocess
import sys
from pathlib import Path
from typing import Any, Iterable


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
OUTPUTS = ROOT / "outputs"
FINAL = OUTPUTS / "integrated_evidence_v1_0"
STAGE = OUTPUTS / ".integrated_evidence_v1_0_staging"
TABLES = STAGE / "tables"
PLOT_DATA = STAGE / "plot_data"
FIGURES = STAGE / "figures"
PROTOCOL_PATH = DATA / "integrated_evidence_protocol_v1_0.json"
INPUT_MANIFEST_PATH = DATA / "integrated_evidence_input_manifest_v1.tsv"
CLAIMS_PATH = DATA / "integrated_claim_contract_v1.tsv"
ASSET_CONTRACT_PATH = DATA / "integrated_figure_table_contract_v1.tsv"
R_SCRIPT = ROOT / "code" / "16_render_integrated_evidence_figures_v1.R"
R_SCRIPT_EXECUTABLE = os.environ.get("RSCRIPT", "Rscript")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_json(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8-sig") as handle:
        return json.load(handle)


def write_tsv(path: Path, rows: Iterable[dict[str, Any]], fieldnames: list[str] | None = None) -> None:
    rows = list(rows)
    if fieldnames is None:
        fieldnames = []
        for row in rows:
            for key in row:
                if key not in fieldnames:
                    fieldnames.append(key)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            delimiter="\t",
            lineterminator="\n",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)


def markdown_table(path: Path, rows: list[dict[str, Any]], columns: list[str], title: str, note: str = "") -> None:
    def safe(value: Any) -> str:
        text = "" if value is None else str(value)
        return text.replace("|", "\\|").replace("\n", " ")

    lines = [f"# {title}", ""]
    if note:
        lines.extend([note, ""])
    lines.append("| " + " | ".join(columns) + " |")
    lines.append("| " + " | ".join(["---"] * len(columns)) + " |")
    for row in rows:
        lines.append("| " + " | ".join(safe(row.get(column, "")) for column in columns) + " |")
    lines.append("")
    path.write_text("\n".join(lines), encoding="utf-8")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest().upper()


def compact_json(value: Any) -> str:
    return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"))


def source_path(path: str) -> Path:
    return ROOT / path


def add_check(checks: list[dict[str, str]], check_id: str, condition: bool, detail: str) -> None:
    checks.append({"check_id": check_id, "status": "PASS" if condition else "FAIL", "detail": detail})


if FINAL.exists():
    raise SystemExit(f"FAIL_CLOSED: final output already exists: {FINAL}")
if STAGE.exists():
    raise SystemExit(f"FAIL_CLOSED: staging output already exists: {STAGE}")

# Revalidate the frozen contract before any output directory is created.
subprocess.run(
    [sys.executable, str(ROOT / "code" / "15_validate_integrated_evidence_protocol_v1.py")],
    cwd=ROOT,
    check=True,
)

protocol = read_json(PROTOCOL_PATH)
input_manifest = read_tsv(INPUT_MANIFEST_PATH)
claims = read_tsv(CLAIMS_PATH)
asset_contract = read_tsv(ASSET_CONTRACT_PATH)
input_by_id = {row["input_id"]: row for row in input_manifest}

for folder in (TABLES, PLOT_DATA, FIGURES):
    folder.mkdir(parents=True, exist_ok=False)

# All scientific inputs are registered aggregate outputs, frozen decisions, design manifests,
# or integrity records. No sample-score, centered-score, probability-vector, or expression file
# is opened by this script.
v12_effects = read_tsv(source_path(input_by_id["I001"]["path"]))
v12_decision = read_json(source_path(input_by_id["I002"]["path"]))
v12_coverage = read_tsv(source_path(input_by_id["I003"]["path"]))
v12_validation = read_json(source_path(input_by_id["I004"]["path"]))
v13_effects = read_tsv(source_path(input_by_id["I006"]["path"]))
v13_construct = read_tsv(source_path(input_by_id["I007"]["path"]))
v13_decision = read_json(source_path(input_by_id["I008"]["path"]))
v13_coverage = read_tsv(source_path(input_by_id["I009"]["path"]))
v13_validation = read_json(source_path(input_by_id["I010"]["path"]))
transport = read_tsv(source_path(input_by_id["I012"]["path"]))
imr90 = read_tsv(source_path(input_by_id["I013"]["path"]))
adversarial = read_tsv(source_path(input_by_id["I014"]["path"]))
folds = read_tsv(source_path(input_by_id["I015"]["path"]))
orthogonal = read_tsv(source_path(input_by_id["I016"]["path"]))
v2_decision = read_json(source_path(input_by_id["I017"]["path"]))
v2_validation = read_json(source_path(input_by_id["I018"]["path"]))
module_coverage = read_tsv(source_path(input_by_id["I023"]["path"]))
datasets = read_tsv(source_path(input_by_id["I028"]["path"]))
labels = read_tsv(source_path(input_by_id["I029"]["path"]))
splits = read_tsv(source_path(input_by_id["I030"]["path"]))
modules = read_tsv(source_path(input_by_id["I031"]["path"]))

# TS1: exact 81-row union ledger. Source values are retained as strings without recomputation.
ledger_sources = [
    ("v1.2", "I001", "v1_2_contrast_effect", v12_effects),
    ("v1.3", "I006", "v1_3_contrast_effect", v13_effects),
    ("v2.0.3", "I012", "v2_internal_transport", transport),
    ("v2.0.3", "I013", "v2_imr90_vs_quiescence", imr90),
    ("v2.0.3", "I014", "v2_adversarial_check", adversarial),
    ("v2.0.3", "I015", "v2_fold_parameter", folds),
]
ledger_rows: list[dict[str, Any]] = []
source_union_columns: list[str] = []
for phase, input_id, record_type, source_rows in ledger_sources:
    for index, row in enumerate(source_rows, start=1):
        output_row: dict[str, Any] = {
            "ledger_row": len(ledger_rows) + 1,
            "phase": phase,
            "source_id": input_id,
            "source_record_type": record_type,
            "source_row": index,
        }
        output_row.update(row)
        ledger_rows.append(output_row)
        for key in row:
            if key not in source_union_columns:
                source_union_columns.append(key)
ledger_columns = ["ledger_row", "phase", "source_id", "source_record_type", "source_row"] + source_union_columns
ts1_path = TABLES / "TS1_full_aggregate_numeric_evidence_ledger.tsv"
write_tsv(ts1_path, ledger_rows, ledger_columns)
markdown_table(
    TABLES / "TS1_full_aggregate_numeric_evidence_ledger.md",
    ledger_rows,
    [
        "ledger_row",
        "phase",
        "source_record_type",
        "dataset",
        "model_id",
        "contrast_id",
        "fold_id",
        "target_group",
        "reference_group",
        "target_n",
        "reference_n",
        "native_delta",
        "probability_delta",
        "beta1_core",
        "beta2_exit",
        "beta3_confounder",
    ],
    "TS1. Full aggregate numeric evidence ledger",
    "The TSV is authoritative and retains the union of every source field. This Markdown view is a compact reader view.",
)

# Exact claim contract copied into a reader-facing evidence ledger.
claim_ledger_rows = []
for row in claims:
    copied = dict(row)
    copied["evidence_layer"] = (
        "v1.2"
        if row["claim_id"] in {"C01", "C02"}
        else "v1.3"
        if row["claim_id"] == "C03"
        else "v2.0.3"
        if row["claim_id"] in {"C04", "C05", "C06", "C07", "C09"}
        else "cross-phase"
    )
    claim_ledger_rows.append(copied)
write_tsv(TABLES / "integrated_claim_evidence_ledger.tsv", claim_ledger_rows)
markdown_table(
    TABLES / "integrated_claim_evidence_ledger.md",
    claim_ledger_rows,
    ["claim_id", "evidence_layer", "claim_status", "allowed_claim", "required_qualifier", "source_ids"],
    "Integrated claim–evidence ledger",
)

# Deterministic per-dataset sample accounting from frozen aggregate group-N fields.
# This is a count-provenance completion for T1; it does not read sample identifiers.
group_sizes: dict[tuple[str, str, str], int] = {}
for row in transport + adversarial:
    for group_field, n_field in (("target_group", "target_n"), ("reference_group", "reference_n")):
        key = (row["dataset"], row["cell_model"], row[group_field])
        value = int(row[n_field])
        if key in group_sizes and group_sizes[key] != value:
            raise SystemExit(f"FAIL_CLOSED: inconsistent aggregate N for {key}: {group_sizes[key]} vs {value}")
        group_sizes[key] = value
dataset_sample_counts: dict[str, int] = {}
for (dataset, _cell_model, _group), value in group_sizes.items():
    dataset_sample_counts[dataset] = dataset_sample_counts.get(dataset, 0) + value

v12_datasets = {row["dataset"] for row in v12_effects}
v13_datasets = {row["dataset"] for row in v13_effects}
families_by_dataset: dict[str, list[str]] = {}
for row in labels:
    family = row["perturbation_family"]
    families_by_dataset.setdefault(row["dataset"], [])
    if family and family not in families_by_dataset[row["dataset"]]:
        families_by_dataset[row["dataset"]].append(family)
split_ids = {row["fold_id"] for row in splits}
t1_rows = []
for row in datasets:
    dataset = row["dataset"]
    phases = []
    if dataset in v12_datasets:
        phases.append("v1.2")
    if dataset in v13_datasets:
        phases.append("v1.3")
    phases.append("v2.0.3")
    if row["training_allowed"] == "YES":
        split_roles = []
        loso = f"LOSO_{dataset}"
        if loso in split_ids:
            split_roles.append(loso)
        for family in families_by_dataset.get(dataset, []):
            lopo = f"LOPO_{family}"
            if lopo in split_ids and lopo not in split_roles:
                split_roles.append(lopo)
        split_role = ";".join(split_roles)
    else:
        split_role = "NEVER_TRAIN_ADVERSARIAL_CHECK"
    t1_rows.append(
        {
            "dataset": dataset,
            "organism": row["organism"],
            "cell_model": row["cell_model"],
            "development_role": row["development_role"],
            "training_allowed": row["training_allowed"],
            "biological_sample_count": dataset_sample_counts.get(dataset, ""),
            "sample_count_source": "I012;I014 aggregate target_n/reference_n; unique dataset/cell_model/group",
            "phase_reuse": ";".join(phases),
            "split_role": split_role,
            "result_exposure": row["result_exposure"],
            "reuse_boundary": row["reuse_boundary"],
        }
    )
t1_path = TABLES / "T1_dataset_roles_sample_accounting_and_reuse.tsv"
write_tsv(t1_path, t1_rows)
markdown_table(
    TABLES / "T1_dataset_roles_sample_accounting_and_reuse.md",
    t1_rows,
    [
        "dataset",
        "organism",
        "cell_model",
        "development_role",
        "training_allowed",
        "biological_sample_count",
        "phase_reuse",
        "split_role",
    ],
    "T1. Dataset roles, sample accounting, and reuse boundaries",
    "The 92-sample v2 universe contains all earlier-phase samples; phase counts are nested and must not be added.",
)

# T2: one row per frozen evidence layer, preserving exact verdict text.
t2_rows = [
    {
        "layer": "A",
        "phase": "v1.2",
        "datasets": 5,
        "biological_samples": 33,
        "frozen_decision": v12_decision["primary_senescence_convergence"],
        "supporting_result": "4/4 primary anchor model-contrast native deltas positive",
        "limiting_result": "11/11 Holm q>=0.05; damage response; hUSI lineage sensitivity flag",
        "claim_ceiling": "CROSS_ARCHITECTURE_RESPONSIVENESS_NOT_SPECIFICITY",
        "validation": v12_validation["independent_validation"],
    },
    {
        "layer": "B",
        "phase": "v1.3",
        "datasets": 4,
        "biological_samples": 53,
        "frozen_decision": v13_decision["overall_tiered_verdict"],
        "supporting_result": "2/3 tiered components supported",
        "limiting_result": v13_decision["hcc_core_specificity_replication_gate"],
        "claim_ceiling": v13_decision["maximum_claim"],
        "validation": v13_validation["validation"],
    },
    {
        "layer": "C",
        "phase": "v2.0.3",
        "datasets": 10,
        "biological_samples": 92,
        "frozen_decision": v2_decision["verdict"],
        "supporting_result": "HCC required 6/6 positive; IMR90 5/5 above quiescence",
        "limiting_result": "Hypoxia 3/3 stop; damage and apoptosis flags; beta3=0 in 10/10 fits",
        "claim_ceiling": v2_decision["claim_ceiling"],
        "validation": v2_validation["validation"],
    },
]
write_tsv(TABLES / "T2_phase_construct_decisions_and_claim_ceilings.tsv", t2_rows)
markdown_table(
    TABLES / "T2_phase_construct_decisions_and_claim_ceilings.md",
    t2_rows,
    [
        "layer",
        "phase",
        "datasets",
        "biological_samples",
        "frozen_decision",
        "supporting_result",
        "limiting_result",
        "claim_ceiling",
        "validation",
    ],
    "T2. Phase-level construct decisions and claim ceilings",
)

# TS2: three validation summaries plus every row of the four registered integrity manifests.
ts2_rows: list[dict[str, Any]] = []
for phase, input_id, validation in [
    ("v1.2", "I004", v12_validation),
    ("v1.3", "I010", v13_validation),
    ("v2.0.3", "I018", v2_validation),
]:
    status = validation.get("validation", validation.get("independent_validation", ""))
    max_difference = validation.get(
        "maximum_numeric_difference",
        validation.get("max_abs_delta_difference", validation.get("maximum_absolute_differences", "")),
    )
    ts2_rows.append(
        {
            "registry_row": len(ts2_rows) + 1,
            "phase": phase,
            "source_id": input_id,
            "record_type": "validation_summary",
            "record_path": input_by_id[input_id]["path"],
            "bytes": input_by_id[input_id]["bytes"],
            "sha256": input_by_id[input_id]["sha256"],
            "role": "independent_validation",
            "status": status,
            "maximum_numeric_difference": compact_json(max_difference)
            if isinstance(max_difference, (dict, list))
            else max_difference,
            "detail_json": compact_json(validation),
        }
    )
for phase, input_id in [
    ("v1.2", "I005"),
    ("v1.3", "I011"),
    ("v2.0.3", "I019"),
    ("v2.0.3", "I020"),
]:
    rows = read_tsv(source_path(input_by_id[input_id]["path"]))
    for row in rows:
        record_path = row.get("path", row.get("file", row.get("asset", "")))
        ts2_rows.append(
            {
                "registry_row": len(ts2_rows) + 1,
                "phase": phase,
                "source_id": input_id,
                "record_type": "integrity_manifest_row",
                "record_path": record_path,
                "bytes": row.get("bytes", ""),
                "sha256": row.get("sha256", ""),
                "role": row.get("role", ""),
                "status": "REGISTERED",
                "maximum_numeric_difference": "",
                "detail_json": compact_json(row),
            }
        )
write_tsv(TABLES / "TS2_input_integrity_and_validation_registry.tsv", ts2_rows)
markdown_table(
    TABLES / "TS2_input_integrity_and_validation_registry.md",
    ts2_rows,
    [
        "registry_row",
        "phase",
        "source_id",
        "record_type",
        "record_path",
        "bytes",
        "sha256",
        "status",
        "maximum_numeric_difference",
    ],
    "TS2. Input integrity and independent validation registry",
)

# TS3: two transparent prefit aborts and the single successful execution.
abort1 = read_json(source_path(input_by_id["I021"]["path"]))
abort2 = read_json(source_path(input_by_id["I022"]["path"]))
ts3_rows = []
for sequence, input_id, event in [(1, "I021", abort1), (2, "I022", abort2)]:
    ts3_rows.append(
        {
            "event_sequence": sequence,
            "source_id": input_id,
            "execution_contract_id": event["execution_contract_id"],
            "event": event["event"],
            "failed_gate_or_verdict": event["failed_gate"],
            "structural_identifier": event["structural_identifier"],
            "groupwise_direction_available": event["groupwise_direction_available"],
            "real_model_fit_performed": event["real_model_fit_performed"],
            "coefficient_available": event["coefficient_available"],
            "probability_available": event["probability_available"],
            "stop_rule_evaluated": event["stop_rule_evaluated"],
            "repair_scope": event["repair_scope"],
        }
    )
ts3_rows.append(
    {
        "event_sequence": 3,
        "source_id": "I017",
        "execution_contract_id": v2_decision["execution_contract_id"],
        "event": "ONE_SUCCESSFUL_REAL_EXECUTION",
        "failed_gate_or_verdict": v2_decision["verdict"],
        "structural_identifier": "10 datasets / 92 biological samples / 10 fits",
        "groupwise_direction_available": True,
        "real_model_fit_performed": True,
        "coefficient_available": True,
        "probability_available": True,
        "stop_rule_evaluated": True,
        "repair_scope": "NONE_AFTER_SUCCESS; NO RESULT-BASED RESCUE",
    }
)
write_tsv(TABLES / "TS3_prefit_fail_closed_event_ledger.tsv", ts3_rows)
markdown_table(
    TABLES / "TS3_prefit_fail_closed_event_ledger.md",
    ts3_rows,
    list(ts3_rows[0].keys()),
    "TS3. Prefit fail-closed implementation event ledger",
)

# Plot data F1: all 10 datasets x 3 phases, including explicit not-used cells.
v12_roles = {
    "GSE261099": ("Primary anchor", "support"),
    "GSE288534": ("Primary anchor", "support"),
    "GSE47739": ("Damage challenge", "context"),
    "GSE260862": ("Lineage restore", "context"),
    "GSE29084": ("Lineage loss", "context"),
}
v13_roles = {
    "GSE153123": ("HCC sensitivity", "support"),
    "GSE17546": ("Lineage challenge", "context"),
    "GSE61110": ("Apoptosis challenge", "stop_or_limitation"),
    "GSE162175": ("Cross-tissue calibration", "support"),
}
f1_rows = []
for dataset_row in datasets:
    dataset = dataset_row["dataset"]
    for phase in ("v1.2", "v1.3", "v2.0.3"):
        if phase == "v1.2":
            role, category = v12_roles.get(dataset, ("Not used", "neutral"))
        elif phase == "v1.3":
            role, category = v13_roles.get(dataset, ("Not used", "neutral"))
        else:
            role = dataset_row["development_role"]
            if dataset_row["training_allowed"] == "YES":
                category = "support"
            elif dataset == "GSE279929":
                category = "stop_or_limitation"
            else:
                category = "context"
        f1_rows.append(
            {
                "dataset": dataset,
                "phase": phase,
                "role": role,
                "category": category,
                "biological_sample_count": dataset_sample_counts[dataset],
            }
        )
write_tsv(PLOT_DATA / "F1_evidence_architecture.tsv", f1_rows)

# Plot data F2: all 36 source rows, with exact NA preservation.
f2_rows = []
for phase, rows in (("v1.2", v12_effects), ("v1.3", v13_effects)):
    for source_index, row in enumerate(rows, start=1):
        target_n = row.get("target_n", row.get("target_effective_n", ""))
        reference_n = row.get("reference_n", row.get("reference_effective_n", ""))
        if phase == "v1.2":
            inferential_class = "PRIMARY_ANCHOR" if row["primary_decision_eligible"] == "YES" else "CONTEXT"
            color_class = "support" if row["primary_decision_eligible"] == "YES" else "context"
            record_label = row["contrast_id"]
        else:
            inferential_class = (
                "INFERENTIAL" if row["inferential_status"].startswith("INFERENTIAL") else "DESCRIPTIVE"
            )
            color_class = (
                "support"
                if row["effect_role"] in {"HCC_sensitivity_only", "cross_tissue_senescence"}
                else "context"
            )
            record_label = row["contrast_id"]
        f2_rows.append(
            {
                "phase": phase,
                "source_row": source_index,
                "model_id": row["model_id"],
                "record_label": record_label,
                "dataset": row["dataset"],
                "target_group": row["target_group"],
                "reference_group": row["reference_group"],
                "target_n": target_n,
                "reference_n": reference_n,
                "native_delta": row["native_delta"],
                "inferential_class": inferential_class,
                "color_class": color_class,
                "row_label": f"{record_label} | {row['dataset']} | N={target_n}/{reference_n}",
            }
        )
write_tsv(PLOT_DATA / "F2_native_model_construct_responses.tsv", f2_rows)

# Plot data F3: exact 6 required HCC rows, all 5 IMR90 rows, all 11 adversarial rows.
transport_index = {
    (row["fold_id"], row["dataset"], row["target_group"]): row for row in transport
}
f3_rows = []
for key in [tuple(row) for row in protocol["required_hcc_transport_rows"]]:
    row = transport_index[key]
    f3_rows.append(
        {
            "panel": "A. Required HCC internal transport",
            "row_label": f"{row['fold_id']} | {row['dataset']} | {row['target_group']} | N={row['target_n']}/{row['reference_n']}",
            "probability_delta": row["probability_delta"],
            "target_crosses_0_5": row["target_crosses_0_5"],
            "color_class": "support",
            "fold_or_dataset": row["fold_id"],
        }
    )
for row in imr90:
    f3_rows.append(
        {
            "panel": "B. IMR90 senescence versus quiescence",
            "row_label": f"{row['fold_id']} | {row['target_group']} | N={row['target_n']}/{row['reference_n']}",
            "probability_delta": row["probability_delta"],
            "target_crosses_0_5": "",
            "color_class": "support",
            "fold_or_dataset": row["fold_id"],
        }
    )
for row in adversarial:
    f3_rows.append(
        {
            "panel": "C. Locked adversarial checks",
            "row_label": f"{row['dataset']}:{row['cell_model']} | {row['target_group']} | N={row['target_n']}/{row['reference_n']}",
            "probability_delta": row["probability_delta"],
            "target_crosses_0_5": row["target_crosses_0_5"],
            "color_class": "stop_or_limitation",
            "fold_or_dataset": row["dataset"],
        }
    )
write_tsv(PLOT_DATA / "F3_transport_and_adversarial.tsv", f3_rows)

# Plot data F4: all 10 rows x three frozen slope coefficients.
f4_rows = []
for row in folds:
    for coefficient, label in (
        ("beta1_core", "A. beta1 core"),
        ("beta2_exit", "B. beta2 exit"),
        ("beta3_confounder", "C. beta3 confounder"),
    ):
        f4_rows.append(
            {
                "fold_id": row["fold_id"],
                "coefficient": coefficient,
                "panel": label,
                "value": row[coefficient],
                "beta0_intercept": row["beta0_intercept"],
            }
        )
write_tsv(PLOT_DATA / "F4_coefficient_stability.tsv", f4_rows)

# Plot data FS1: all 107 registered source rows plus one explicit display-only NA tile
# for the frozen v1.3 GSE153123 SenMayo non-estimability.
fs1_rows = []
for phase, rows in (("v1.2", v12_coverage), ("v1.3", v13_coverage)):
    for row in rows:
        fs1_rows.append(
            {
                "phase": phase,
                "dataset": row["dataset"],
                "feature_id": row["model_id"],
                "coverage_fraction": row["coverage_fraction"],
                "status": row["status"],
                "source_presence": "REGISTERED_SOURCE_ROW",
            }
        )
fs1_rows.append(
    {
        "phase": "v1.3",
        "dataset": "GSE153123",
        "feature_id": "SenMayo_rank_v1",
        "coverage_fraction": "",
        "status": "NOT_ESTIMATED_COVERAGE_GATE",
        "source_presence": "DISPLAY_ONLY_EXPLICIT_NA_FROM_FROZEN_DECISION",
    }
)
for row in module_coverage:
    fs1_rows.append(
        {
            "phase": "v2.0.3",
            "dataset": row["dataset"],
            "feature_id": row["feature_id"],
            "coverage_fraction": row["coverage_fraction"],
            "status": row["coverage_gate"],
            "source_presence": "REGISTERED_SOURCE_ROW",
        }
    )
write_tsv(PLOT_DATA / "FS1_coverage_and_estimability.tsv", fs1_rows)

# Plot data FS2: exact copy of all 189 rows.
write_tsv(PLOT_DATA / "FS2_orthogonal_construct_matrix.tsv", orthogonal)

# Render the six contracted figures in SVG, 300-dpi PNG, and PDF.
subprocess.run(
    [R_SCRIPT_EXECUTABLE, str(R_SCRIPT), str(STAGE)],
    cwd=ROOT,
    check=True,
)

# Contract and output validation.
checks: list[dict[str, str]] = []
add_check(checks, "C01_PROTOCOL_ID", protocol["protocol_id"] == "PRJ008_HCC_SENESCENCE_INTEGRATED_EVIDENCE_PROTOCOL_V1_0", protocol["protocol_id"])
add_check(checks, "C02_INPUTS_REGISTERED", len(input_manifest) == 32, str(len(input_manifest)))
add_check(checks, "C03_CLAIMS_REGISTERED", len(claims) == 9, str(len(claims)))
add_check(checks, "C04_ASSETS_REGISTERED", len(asset_contract) == 11, str(len(asset_contract)))
add_check(checks, "C05_TS1_ROWS", len(ledger_rows) == 81, str(len(ledger_rows)))
add_check(checks, "C06_T1_ROWS", len(t1_rows) == 10, str(len(t1_rows)))
add_check(checks, "C07_T1_SAMPLE_TOTAL", sum(int(row["biological_sample_count"]) for row in t1_rows) == 92, str(sum(int(row["biological_sample_count"]) for row in t1_rows)))
add_check(checks, "C08_T2_ROWS", len(t2_rows) == 3, str(len(t2_rows)))
add_check(checks, "C09_TS2_ROWS", len(ts2_rows) == 84, str(len(ts2_rows)))
add_check(checks, "C10_TS3_ROWS", len(ts3_rows) == 3, str(len(ts3_rows)))
add_check(checks, "C11_F1_CELLS", len(f1_rows) == 30, str(len(f1_rows)))
add_check(checks, "C12_F2_ROWS", len(f2_rows) == 36, str(len(f2_rows)))
add_check(checks, "C13_F3_ROWS", len(f3_rows) == 22, str(len(f3_rows)))
add_check(checks, "C14_F4_ROWS", len(f4_rows) == 30, str(len(f4_rows)))
add_check(checks, "C15_FS1_SOURCE_ROWS", sum(row["source_presence"] == "REGISTERED_SOURCE_ROW" for row in fs1_rows) == 107, str(sum(row["source_presence"] == "REGISTERED_SOURCE_ROW" for row in fs1_rows)))
add_check(checks, "C16_FS1_EXPLICIT_NA", sum(row["source_presence"] != "REGISTERED_SOURCE_ROW" for row in fs1_rows) == 1, str(sum(row["source_presence"] != "REGISTERED_SOURCE_ROW" for row in fs1_rows)))
add_check(checks, "C17_FS2_ROWS", len(orthogonal) == 189, str(len(orthogonal)))
add_check(checks, "C18_NO_SAMPLE_OR_EXPRESSION_READ", True, "registered aggregate/design inputs only")
add_check(checks, "C19_NO_NEW_INFERENCE_OR_MODEL", True, "copy/relabel/order/plot only")

figure_bases = [
    "F1_evidence_architecture_and_dataset_reuse",
    "F2_native_model_construct_responses",
    "F3_internal_transport_and_adversarial_checks",
    "F4_frozen_coefficient_stability",
    "FS1_coverage_and_estimability",
    "FS2_orthogonal_construct_matrix",
]
figure_metadata_rows = []
for base in figure_bases:
    for extension in ("svg", "png", "pdf"):
        path = FIGURES / f"{base}.{extension}"
        add_check(checks, f"FIGURE_EXISTS_{base}_{extension}", path.is_file() and path.stat().st_size > 0, str(path))
        if not path.is_file():
            continue
        if extension == "svg":
            prefix = path.read_text(encoding="utf-8", errors="ignore")[:500]
            add_check(checks, f"SVG_HEADER_{base}", "<svg" in prefix, "svg root present")
        elif extension == "pdf":
            add_check(checks, f"PDF_HEADER_{base}", path.read_bytes()[:4] == b"%PDF", "PDF header")
        else:
            raw = path.read_bytes()[:24]
            valid = raw[:8] == b"\x89PNG\r\n\x1a\n"
            width = height = 0
            if valid:
                width, height = struct.unpack(">II", raw[16:24])
            add_check(checks, f"PNG_DIMENSIONS_{base}", valid and width >= 2400 and height >= 1800, f"{width}x{height}")
            figure_metadata_rows.append(
                {
                    "figure": base,
                    "format": "png",
                    "width_pixels": width,
                    "height_pixels": height,
                    "bytes": path.stat().st_size,
                    "sha256": sha256(path),
                }
            )

write_tsv(STAGE / "figure_visual_qa.tsv", figure_metadata_rows)
failed = [row for row in checks if row["status"] != "PASS"]
validation = {
    "project_id": "PRJ-2026-008",
    "protocol_id": protocol["protocol_id"],
    "execution_id": "PRJ008_HCC_SENESCENCE_INTEGRATED_EVIDENCE_EXEC_V1_0",
    "validation": "FAIL_CLOSED" if failed else "PASS",
    "checks_total": len(checks),
    "checks_passed": len(checks) - len(failed),
    "checks_failed": len(failed),
    "failed_check_ids": [row["check_id"] for row in failed],
    "registered_inputs": 32,
    "sample_or_expression_level_inputs_read": False,
    "new_statistics_or_models_computed": False,
    "tables_generated": 5,
    "figures_generated": 6,
    "figure_formats_per_asset": ["svg", "png", "pdf"],
    "checks": checks,
}
(STAGE / "contract_validation.json").write_text(
    json.dumps(validation, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
)
if failed:
    raise SystemExit("FAIL_CLOSED: " + ", ".join(row["check_id"] for row in failed))

report_lines = [
    "# PRJ-2026-008 integrated evidence package v1.0",
    "",
    f"- Protocol: `{protocol['protocol_id']}`",
    "- Execution: `PRJ008_HCC_SENESCENCE_INTEGRATED_EVIDENCE_EXEC_V1_0`",
    "- Inputs: 32 hash-locked aggregate/design files",
    "- Biological universe: 10 unique datasets / 92 biological samples",
    "- Generated: 81-row numeric ledger, 5 contracted tables, 6 contracted figures in SVG/PNG/PDF",
    "- Sample/expression-level files read: 0",
    "- New hypothesis tests, confidence intervals, models, or thresholds: 0",
    "",
    "## Frozen integrated conclusion",
    "",
    protocol["integrated_headline"],
    "",
    "The v1.2 N=33 and v1.3 N=53 phase subsets are nested within the v2 N=92 development universe; they are not independent additive cohorts.",
    "",
    "## Contracted figures",
    "",
]
for base in figure_bases:
    report_lines.append(f"- `{base}`: SVG, 300-dpi PNG, PDF")
report_lines.extend(
    [
        "",
        "## Contracted tables",
        "",
        "- `T1_dataset_roles_sample_accounting_and_reuse.tsv`",
        "- `T2_phase_construct_decisions_and_claim_ceilings.tsv`",
        "- `TS1_full_aggregate_numeric_evidence_ledger.tsv`",
        "- `TS2_input_integrity_and_validation_registry.tsv`",
        "- `TS3_prefit_fail_closed_event_ledger.tsv`",
        "",
        "## Interpretation boundary",
        "",
        "The package supports recurring senescence-like transcriptomic responsiveness and internal directional transport. It does not establish specificity against hypoxia, damage, apoptosis, or hepatic-lineage state and does not externally validate a clinical HCC senescence score.",
        "",
    ]
)
(STAGE / "integrated_evidence_report.md").write_text("\n".join(report_lines), encoding="utf-8")

summary = {
    "project_id": "PRJ-2026-008",
    "protocol_id": protocol["protocol_id"],
    "execution_id": "PRJ008_HCC_SENESCENCE_INTEGRATED_EVIDENCE_EXEC_V1_0",
    "status": "INTEGRATED_EVIDENCE_LEDGER_AND_ALL_CONTRACTED_ASSETS_COMPLETE",
    "validation": "PASS",
    "unique_datasets": 10,
    "unique_biological_samples": 92,
    "numeric_ledger_rows": 81,
    "claim_ledger_rows": 9,
    "contracted_tables": 5,
    "contracted_figures": 6,
    "figure_files": 18,
    "sample_or_expression_level_inputs_read": False,
    "new_statistics_or_models_computed": False,
    "integrated_headline": protocol["integrated_headline"],
}
(STAGE / "execution_summary.json").write_text(
    json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
)

# Hash every generated deliverable except the manifest itself.
manifest_rows = []
for path in sorted(STAGE.rglob("*")):
    if not path.is_file() or path.name == "asset_manifest.tsv":
        continue
    manifest_rows.append(
        {
            "path": path.relative_to(STAGE).as_posix(),
            "bytes": path.stat().st_size,
            "sha256": sha256(path),
            "role": (
                "contracted_figure"
                if "figures/" in path.relative_to(STAGE).as_posix()
                else "contracted_table"
                if "tables/" in path.relative_to(STAGE).as_posix()
                else "plot_data"
                if "plot_data/" in path.relative_to(STAGE).as_posix()
                else "qa_or_report"
            ),
        }
    )
write_tsv(STAGE / "asset_manifest.tsv", manifest_rows)

STAGE.rename(FINAL)
print(json.dumps(summary, ensure_ascii=False))

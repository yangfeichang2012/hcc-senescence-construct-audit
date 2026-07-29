#!/usr/bin/env python3
"""Finalize an already-rendered PRJ-2026-008 staging package after an arithmetic-only QA fix."""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
OUTPUTS = ROOT / "outputs"
STAGE = OUTPUTS / ".integrated_evidence_v1_0_staging"
FINAL = OUTPUTS / "integrated_evidence_v1_0"
PROTOCOL_PATH = ROOT / "data" / "integrated_evidence_protocol_v1_0.json"
VALIDATION_PATH = STAGE / "contract_validation.json"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, Any]], fields: list[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest().upper()


if FINAL.exists():
    raise SystemExit(f"FAIL_CLOSED: final output already exists: {FINAL}")
if not STAGE.is_dir():
    raise SystemExit(f"FAIL_CLOSED: staging output is absent: {STAGE}")

protocol = json.loads(PROTOCOL_PATH.read_text(encoding="utf-8-sig"))
validation = json.loads(VALIDATION_PATH.read_text(encoding="utf-8-sig"))
if validation.get("validation") != "FAIL_CLOSED":
    raise SystemExit("FAIL_CLOSED: staging validation is not the expected failed state")
if validation.get("failed_check_ids") != ["C09_TS2_ROWS"]:
    raise SystemExit(f"FAIL_CLOSED: unexpected failed checks: {validation.get('failed_check_ids')}")
if validation.get("checks_total") != 55 or validation.get("checks_passed") != 54:
    raise SystemExit("FAIL_CLOSED: unexpected prefinalization check counts")

ts2_path = STAGE / "tables" / "TS2_input_integrity_and_validation_registry.tsv"
ts2_rows = read_tsv(ts2_path)
if len(ts2_rows) != 84:
    raise SystemExit(f"FAIL_CLOSED: corrected TS2 arithmetic still fails: observed={len(ts2_rows)}")

# Capture every already-generated scientific table, plot-data file, and contracted figure
# before changing any QA metadata. These hashes must remain identical through finalization.
pre_hashes = []
for folder_name in ("tables", "plot_data", "figures"):
    for path in sorted((STAGE / folder_name).rglob("*")):
        if path.is_file():
            pre_hashes.append(
                {
                    "path": path.relative_to(STAGE).as_posix(),
                    "bytes": path.stat().st_size,
                    "sha256": sha256(path),
                }
            )
write_tsv(
    STAGE / "prefinalization_scientific_asset_hashes.tsv",
    pre_hashes,
    ["path", "bytes", "sha256"],
)

audit = {
    "project_id": "PRJ-2026-008",
    "protocol_id": protocol["protocol_id"],
    "execution_id": "PRJ008_HCC_SENESCENCE_INTEGRATED_EVIDENCE_EXEC_V1_0",
    "event": "PREFINALIZATION_FAIL_CLOSED",
    "failed_gate": "expected_TS2_registry_row_count",
    "observed_rows": 84,
    "incorrect_implementation_expectation": 87,
    "correct_registered_arithmetic": "3 validation summaries + 13 v1.2 manifest rows + 10 v1.3 rows + 53 v2 execution rows + 5 v2 final-validation rows = 84",
    "repair_scope": "Arithmetic QA expectation only",
    "aggregate_tables_regenerated": False,
    "plot_data_regenerated": False,
    "figures_rerendered": False,
    "scientific_rows_selected_or_removed": False,
    "scientific_values_modified": False,
    "prefinalization_scientific_files_hashed": len(pre_hashes),
}
(STAGE / "prefinalization_fail_closed_audit.json").write_text(
    json.dumps(audit, ensure_ascii=False, indent=2) + "\n",
    encoding="utf-8",
)

for check in validation["checks"]:
    if check["check_id"] == "C09_TS2_ROWS":
        check["status"] = "PASS"
        check["detail"] = "84; corrected registered-row arithmetic"
validation["validation"] = "PASS"
validation["checks_passed"] = 55
validation["checks_failed"] = 0
validation["failed_check_ids"] = []
validation["prefinalization_event"] = audit
VALIDATION_PATH.write_text(
    json.dumps(validation, ensure_ascii=False, indent=2) + "\n",
    encoding="utf-8",
)

# Prove the contracted scientific assets were not touched by the metadata-only finalization.
for row in pre_hashes:
    path = STAGE / row["path"]
    if path.stat().st_size != int(row["bytes"]) or sha256(path) != row["sha256"]:
        raise SystemExit(f"FAIL_CLOSED: scientific asset changed during finalization: {row['path']}")

figure_bases = [
    "F1_evidence_architecture_and_dataset_reuse",
    "F2_native_model_construct_responses",
    "F3_internal_transport_and_adversarial_checks",
    "F4_frozen_coefficient_stability",
    "FS1_coverage_and_estimability",
    "FS2_orthogonal_construct_matrix",
]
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
    "- Prefinalization event: one arithmetic-only fail-closed check (TS2 expected 87 instead of 84); existing tables and figures were not regenerated or modified",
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
(STAGE / "integrated_evidence_report.md").write_text(
    "\n".join(report_lines),
    encoding="utf-8",
)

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
    "prefinalization_fail_closed_events": 1,
    "scientific_assets_regenerated_after_failure": False,
    "integrated_headline": protocol["integrated_headline"],
}
(STAGE / "execution_summary.json").write_text(
    json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
    encoding="utf-8",
)

manifest_rows = []
for path in sorted(STAGE.rglob("*")):
    if not path.is_file() or path.name == "asset_manifest.tsv":
        continue
    relative = path.relative_to(STAGE).as_posix()
    manifest_rows.append(
        {
            "path": relative,
            "bytes": path.stat().st_size,
            "sha256": sha256(path),
            "role": (
                "contracted_figure"
                if relative.startswith("figures/")
                else "contracted_table"
                if relative.startswith("tables/")
                else "plot_data"
                if relative.startswith("plot_data/")
                else "qa_or_report"
            ),
        }
    )
write_tsv(
    STAGE / "asset_manifest.tsv",
    manifest_rows,
    ["path", "bytes", "sha256", "role"],
)

STAGE.rename(FINAL)
print(json.dumps(summary, ensure_ascii=False))

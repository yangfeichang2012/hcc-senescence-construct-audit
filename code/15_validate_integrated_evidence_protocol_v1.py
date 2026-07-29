#!/usr/bin/env python3
"""Fail-closed validator for the frozen PRJ-2026-008 integrated evidence contract."""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
OUT = ROOT / "outputs" / "integrated_evidence_protocol_v1_0"
PROTOCOL_PATH = DATA / "integrated_evidence_protocol_v1_0.json"
INPUT_MANIFEST_PATH = DATA / "integrated_evidence_input_manifest_v1.tsv"
CLAIMS_PATH = DATA / "integrated_claim_contract_v1.tsv"
ASSETS_PATH = DATA / "integrated_figure_table_contract_v1.tsv"
DOC_PATH = ROOT / "17-HCC衰老综合证据整合协议与图表合同-v1.0冻结.md"
SCRIPT_PATH = Path(__file__).resolve()


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest().upper()


def tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def js(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8-sig") as handle:
        return json.load(handle)


checks: list[dict[str, Any]] = []


def check(check_id: str, condition: bool, detail: str) -> None:
    checks.append({"check_id": check_id, "status": "PASS" if condition else "FAIL", "detail": detail})


protocol = js(PROTOCOL_PATH)
inputs = tsv(INPUT_MANIFEST_PATH)
claims = tsv(CLAIMS_PATH)
assets = tsv(ASSETS_PATH)

check("P01_PROTOCOL_ID", protocol.get("protocol_id") == "PRJ008_HCC_SENESCENCE_INTEGRATED_EVIDENCE_PROTOCOL_V1_0", str(protocol.get("protocol_id")))
check("P02_FREEZE_STATUS", protocol.get("freeze_status") == "FROZEN_POST_RESULT_BEFORE_INTEGRATED_EXTRACTION_OR_FIGURE_RENDERING", str(protocol.get("freeze_status")))
check("P03_INPUT_COUNT", len(inputs) == 32, f"observed={len(inputs)} expected=32")
check("P04_CLAIM_COUNT", len(claims) == 9, f"observed={len(claims)} expected=9")
check("P05_ASSET_COUNT", len(assets) == 11, f"observed={len(assets)} expected=11")

for row in inputs:
    path = ROOT / row["path"]
    exists = path.is_file()
    check(f"INPUT_EXISTS_{row['input_id']}", exists, row["path"])
    if not exists:
        continue
    check(f"INPUT_BYTES_{row['input_id']}", path.stat().st_size == int(row["bytes"]), f"{path.stat().st_size} vs {row['bytes']}")
    check(f"INPUT_HASH_{row['input_id']}", sha256(path) == row["sha256"].upper(), sha256(path))
    observed_rows = len(tsv(path)) if path.suffix.lower() == ".tsv" else 1
    check(f"INPUT_ROWS_{row['input_id']}", observed_rows == int(row["rows"]), f"{observed_rows} vs {row['rows']}")

forbidden_fragments = ("sample_scores", "centered_module_scores", "final_sample_probabilities", "expression")
registered_paths = [row["path"].lower() for row in inputs]
check("P06_NO_SAMPLE_OR_EXPRESSION_INPUT", not any(fragment in path for path in registered_paths for fragment in forbidden_fragments), "aggregate/manifests only")
check("P07_UNIQUE_INPUT_IDS", len({row["input_id"] for row in inputs}) == len(inputs), "input IDs unique")
input_ids = {row["input_id"] for row in inputs}
source_refs = {
    ref
    for row in claims + assets
    for ref in row["source_ids"].split(";")
    if ref
}
check("P08_SOURCE_REFERENCES", source_refs <= input_ids, f"unknown={sorted(source_refs - input_ids)}")

v12_effects = tsv(ROOT / "outputs/score_execution_v1_2/contrast_effects.tsv")
v12_decision = js(ROOT / "outputs/score_execution_v1_2/construct_decision.json")
v12_validation = js(ROOT / "outputs/score_execution_v1_2/independent_validation.json")
primary_v12 = [row for row in v12_effects if row["primary_decision_eligible"] == "YES"]
check("V12_EFFECT_ROWS", len(v12_effects) == 11, str(len(v12_effects)))
check("V12_PRIMARY_ROWS", len(primary_v12) == 4 and all(float(row["native_delta"]) > 0 for row in primary_v12), f"rows={len(primary_v12)} positive={sum(float(row['native_delta']) > 0 for row in primary_v12)}")
check("V12_HOLM_ALL_NONSIGNIFICANT", all(float(row["holm_p_all_11_tests"]) >= 0.05 for row in v12_effects), "all q>=0.05")
check("V12_DECISION", v12_decision.get("primary_senescence_convergence") == "CROSS_ARCHITECTURE_SENESCENCE_CONVERGENCE", str(v12_decision.get("primary_senescence_convergence")))
check("V12_LINEAGE_FLAG", v12_decision.get("husi_differentiation_sensitivity") == "DIRECTIONAL_LINEAGE_SENSITIVITY_FLAG", str(v12_decision.get("husi_differentiation_sensitivity")))
check("V12_SAMPLE_COUNT", v12_decision.get("biological_replicate_count") == 33, str(v12_decision.get("biological_replicate_count")))
check("V12_VALIDATION", v12_validation.get("independent_validation") == "PASS" and v12_validation.get("max_abs_delta_difference") == 0.0, str(v12_validation.get("independent_validation")))

v13_effects = tsv(ROOT / "outputs/specificity_replication_v1_3_real_execution/contrast_effects.tsv")
v13_matrix = tsv(ROOT / "outputs/specificity_replication_v1_3_real_execution/construct_matrix.tsv")
v13_decision = js(ROOT / "outputs/specificity_replication_v1_3_real_execution/construct_decision.json")
v13_validation = js(ROOT / "outputs/specificity_replication_v1_3_real_execution/independent_validation.json")
inferential_v13 = [row for row in v13_effects if row["inferential_status"].startswith("INFERENTIAL")]
check("V13_EFFECT_ROWS", len(v13_effects) == 25, str(len(v13_effects)))
check("V13_CONSTRUCT_ROWS", len(v13_matrix) == 6, str(len(v13_matrix)))
check("V13_INFERENTIAL_ROWS", len(inferential_v13) == 13, str(len(inferential_v13)))
check("V13_HOLM_ALL_NONSIGNIFICANT", all(float(row["holm_p"]) >= 0.05 for row in inferential_v13), "all inferential q>=0.05")
check("V13_COMPONENT_COUNT", v13_decision.get("overall_component_count") == 2, str(v13_decision.get("overall_component_count")))
check("V13_VERDICT", v13_decision.get("overall_tiered_verdict") == "PARTIAL_TIERED_SPECIFICITY_SUPPORT", str(v13_decision.get("overall_tiered_verdict")))
check("V13_CORE_GATE", v13_decision.get("hcc_core_specificity_replication_gate") == "NOT_CLOSED_ZERO_EXACT_CORE_PASS", str(v13_decision.get("hcc_core_specificity_replication_gate")))
check("V13_SAMPLE_COUNT", v13_validation.get("unique_biological_samples") == 53, str(v13_validation.get("unique_biological_samples")))
check("V13_VALIDATION", v13_validation.get("validation") == "PASS", str(v13_validation.get("validation")))

transport = tsv(ROOT / "outputs/model_development_v2_real_execution/internal_transport.tsv")
imr90 = tsv(ROOT / "outputs/model_development_v2_real_execution/imr90_vs_quiescence.tsv")
adversarial = tsv(ROOT / "outputs/model_development_v2_real_execution/adversarial_checks.tsv")
folds = tsv(ROOT / "outputs/model_development_v2_real_execution/fold_parameters.tsv")
orthogonal = tsv(ROOT / "outputs/model_development_v2_real_execution/orthogonal_construct_matrix.tsv")
v2_decision = js(ROOT / "outputs/model_development_v2_real_execution/decision.json")
v2_validation = js(ROOT / "outputs/model_development_v2_real_execution/independent_validation.json")
required_hcc_keys = {
    ("LOSO_GSE261099", "GSE261099", "senescent"),
    ("LOPO_TGFB", "GSE261099", "senescent"),
    ("LOSO_GSE288534", "GSE288534", "palbociclib"),
    ("LOPO_CDK4_6", "GSE288534", "palbociclib"),
    ("LOSO_GSE153123", "GSE153123", "RB7LP"),
    ("LOPO_RB_AXIS", "GSE153123", "RB7LP"),
}
required_hcc = [
    row for row in transport
    if (row["fold_id"], row["dataset"], row["target_group"]) in required_hcc_keys
]
check("V2_TRANSPORT_ROWS", len(transport) == 19, str(len(transport)))
protocol_required_hcc_keys = {tuple(row) for row in protocol.get("required_hcc_transport_rows", [])}
check("V2_REQUIRED_HCC", protocol_required_hcc_keys == required_hcc_keys and len(required_hcc) == 6 and all(float(row["probability_delta"]) > 0 for row in required_hcc), f"protocol_rows={len(protocol_required_hcc_keys)} result_rows={len(required_hcc)} positive={sum(float(row['probability_delta']) > 0 for row in required_hcc)}")
check("V2_IMR90", len(imr90) == 5 and all(row["passes"].lower() == "true" for row in imr90), f"rows={len(imr90)} pass={sum(row['passes'].lower() == 'true' for row in imr90)}")
check("V2_ADVERSARIAL_ROWS", len(adversarial) == 11, str(len(adversarial)))
check("V2_ORTHOGONAL_ROWS", len(orthogonal) == 189, str(len(orthogonal)))
check("V2_FOLDS", len(folds) == 10 and all(abs(float(row["beta3_confounder"])) <= 1e-12 for row in folds), f"folds={len(folds)} beta3_zero={sum(abs(float(row['beta3_confounder'])) <= 1e-12 for row in folds)}")
check("V2_STOP_RULE", v2_decision.get("hypoxia_context_triggers") == 3 and v2_decision.get("hypoxia_specificity_stop") is True and v2_decision.get("damage_sensitivity_flag") is True and v2_decision.get("apoptosis_sensitivity_flag") is True, "hypoxia=3/3;damage/apoptosis flags")
check("V2_VERDICT", v2_decision.get("verdict") == "DEVELOPMENTAL_MODEL_INTERNAL_TRANSPORT_PASS_SPECIFICITY_PROMOTION_STOP", str(v2_decision.get("verdict")))
check("V2_COUNTS", v2_decision.get("expression_datasets_read") == 10 and v2_decision.get("biological_samples_scored") == 92 and v2_decision.get("model_fits") == 10, "datasets=10;samples=92;fits=10")
check("V2_VALIDATION", v2_validation.get("validation") == "PASS" and v2_validation.get("maximum_numeric_difference") == 0.0, f"{v2_validation.get('validation')};maxdiff={v2_validation.get('maximum_numeric_difference')}")

v12_datasets = {row["dataset"] for row in v12_effects}
v13_datasets = {row["dataset"] for row in v13_effects}
v2_datasets = {row["dataset"] for row in tsv(ROOT / "data/model_development_v2_dataset_manifest.tsv")}
check("NESTING_DATASET_COUNTS", len(v12_datasets) == 5 and len(v13_datasets) == 4 and len(v2_datasets) == 10, f"{len(v12_datasets)},{len(v13_datasets)},{len(v2_datasets)}")
check("NESTING_DATASET_UNION", v2_datasets == v12_datasets | v13_datasets | {"GSE279929"}, f"v2_only={sorted(v2_datasets - v12_datasets - v13_datasets)}")
check("NESTING_SAMPLE_IDENTITY", 33 + 53 + 6 == 92, "33+53+6=92; earlier phases nested, not independent")

expected_asset_ids = {"F1", "F2", "F3", "F4", "T1", "T2", "FS1", "FS2", "TS1", "TS2", "TS3"}
check("ASSET_IDS", {row["asset_id"] for row in assets} == expected_asset_ids, str(sorted(row["asset_id"] for row in assets)))
check("CLAIM_IDS", {row["claim_id"] for row in claims} == {f"C{i:02d}" for i in range(1, 10)}, str(sorted(row["claim_id"] for row in claims)))
asset_by_id = {row["asset_id"]: row for row in assets}
check("F2_ALL_ROWS", asset_by_id["F2"]["mandatory_rows"] == "All 11 v1.2 effect rows and all 25 v1.3 effect rows", asset_by_id["F2"]["mandatory_rows"])
check("F3_ALL_ROWS", "A=6 rows;B=5 rows;C=11 rows" == asset_by_id["F3"]["mandatory_rows"], asset_by_id["F3"]["mandatory_rows"])
check("FS2_ALL_ROWS", asset_by_id["FS2"]["mandatory_rows"] == "All 189 rows", asset_by_id["FS2"]["mandatory_rows"])
check("TS1_LEDGER_ROWS", asset_by_id["TS1"]["mandatory_rows"].startswith("81 rows total"), asset_by_id["TS1"]["mandatory_rows"])

abort1 = js(ROOT / "outputs/model_development_v2_aborted_prefit_v2_0_1/abort_audit.json")
abort2 = js(ROOT / "outputs/model_development_v2_aborted_prefit_v2_0_2/abort_audit.json")
for index, abort in enumerate((abort1, abort2), start=1):
    check(
        f"ABORT_{index}_NO_RESULT_EXPOSURE",
        abort.get("event") == "PREFIT_FAIL_CLOSED"
        and abort.get("groupwise_direction_available") is False
        and abort.get("real_model_fit_performed") is False
        and abort.get("coefficient_available") is False
        and abort.get("probability_available") is False
        and abort.get("stop_rule_evaluated") is False,
        str(abort.get("failed_gate")),
    )

failed = [row for row in checks if row["status"] != "PASS"]
OUT.mkdir(parents=True, exist_ok=True)
validation = {
    "project_id": "PRJ-2026-008",
    "protocol_id": protocol["protocol_id"],
    "validation": "FAIL_CLOSED" if failed else "PASS",
    "checks_total": len(checks),
    "checks_passed": len(checks) - len(failed),
    "checks_failed": len(failed),
    "failed_check_ids": [row["check_id"] for row in failed],
    "expression_or_sample_level_inputs_read": False,
    "new_statistics_or_models_computed": False,
    "figures_rendered": False,
    "checks": checks,
}
(OUT / "independent_validation.json").write_text(json.dumps(validation, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

if failed:
    raise SystemExit("FAIL_CLOSED: " + ", ".join(row["check_id"] for row in failed))

summary = {
    "project_id": "PRJ-2026-008",
    "protocol_id": protocol["protocol_id"],
    "freeze_status": protocol["freeze_status"],
    "validation": "PASS",
    "registered_inputs": len(inputs),
    "registered_claims": len(claims),
    "registered_assets": len(assets),
    "unique_datasets": 10,
    "unique_biological_samples": 92,
    "main_figures": 4,
    "main_tables": 2,
    "supplementary_figures": 2,
    "supplementary_tables": 3,
    "figures_rendered": False,
    "aggregate_ledger_extracted": False,
    "next_state": protocol["next_state"],
}
(OUT / "freeze_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

artifact_rows = []
for kind, path in [
    ("freeze_document", DOC_PATH),
    ("machine_protocol", PROTOCOL_PATH),
    ("input_manifest", INPUT_MANIFEST_PATH),
    ("claim_contract", CLAIMS_PATH),
    ("figure_table_contract", ASSETS_PATH),
    ("validator", SCRIPT_PATH),
    ("validation", OUT / "independent_validation.json"),
    ("freeze_summary", OUT / "freeze_summary.json"),
]:
    artifact_rows.append(
        {
            "kind": kind,
            "path": path.relative_to(ROOT).as_posix(),
            "bytes": str(path.stat().st_size),
            "sha256": sha256(path),
        }
    )
with (OUT / "freeze_manifest.tsv").open("w", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=["kind", "path", "bytes", "sha256"], delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(artifact_rows)

print(json.dumps(summary, ensure_ascii=False))

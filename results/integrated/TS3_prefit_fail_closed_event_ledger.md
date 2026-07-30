# TS3. Prefit fail-closed implementation event ledger

| event_sequence | source_id | execution_contract_id | event | failed_gate_or_verdict | structural_identifier | groupwise_direction_available | real_model_fit_performed | coefficient_available | probability_available | stop_rule_evaluated | repair_scope |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | I021 | PRJ008_HCC_SENESCENCE_MODEL_DEVELOPMENT_EXEC_V2_0_1 | PREFIT_FAIL_CLOSED | runtime_module_coverage_equals_preflight_coverage | GSE261099/P53_DAMAGE | False | False | False | False | False | HGNC canonicalization parity with frozen preflight only |
| 2 | I022 | PRJ008_HCC_SENESCENCE_MODEL_DEVELOPMENT_EXEC_V2_0_2 | PREFIT_FAIL_CLOSED | all_sample_groups_connect_to_frozen_label_or_reference_metadata | GSE17546/Huh7_clones/G11_immortal | False | False | False | False | False | deterministic reference-group metadata materialization only |
| 3 | I017 | PRJ008_HCC_SENESCENCE_MODEL_DEVELOPMENT_EXEC_V2_0_3 | ONE_SUCCESSFUL_REAL_EXECUTION | DEVELOPMENTAL_MODEL_INTERNAL_TRANSPORT_PASS_SPECIFICITY_PROMOTION_STOP | 10 datasets / 92 biological samples / 10 fits | True | True | True | True | True | NONE_AFTER_SUCCESS; NO RESULT-BASED RESCUE |

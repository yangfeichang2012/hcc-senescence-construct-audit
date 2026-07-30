# Source-data dictionary

These tables contain the individual project-derived values underlying the
reported statistics, directional gates, probability threshold checks, and
figures. All identifiers refer to public experimental samples or cell-line
replicates. No private patient-level data are included.

| File | Rows represented | Purpose |
|---|---:|---|
| `v1_2_sample_scores.tsv` | 60 score rows | Native hUSI/SenMayo values, biological group, unit, direction, and coverage |
| `v1_3_sample_scores.tsv` | 100 score rows | Native scores, GEO/GSM identity, treatment group, replicate/clone annotation, direction, and coverage |
| `v2_sample_module_scores.tsv` | 828 module rows | Per-sample values for the nine frozen modules and coverage |
| `v2_centered_module_scores.tsv` | 828 module rows | Reference-centered values plus frozen label, role, perturbation family, and group weight |
| `v2_final_sample_probabilities.tsv` | 92 sample rows | Final-fit feature values, candidate probabilities, fixed 0.5 threshold, and classification |
| `v2_fold_parameters.tsv` | 10 fit rows | Coefficients, training-fold medians/scales, optimizer diagnostics, and split identity |
| `v2_execution_manifest.tsv` | 81 asset rows | Input/output integrity records from the frozen execution |

`SOURCE_DATA_MANIFEST.tsv` records byte counts and SHA-256 hashes. Missing or
coverage-gated values remain explicit; no imputation or post-review score
change was performed.

The clean-run command reproduces reported statistics and decisions from these
derived values. It does not claim to reconstruct the upstream expression
matrices or external hUSI/SenMayo source resources.

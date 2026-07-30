# Version and phase chronology

## Reader-facing map

| Item | Version/identity | Status |
|---|---|---|
| Original reviewed manuscript | PLOS ONE manuscript v1.2 | Reviewed package |
| Revised manuscript | Major-revision manuscript/package v2.0.3 before identifier backfill | Technical packaging/audit correction of v2.0 with no scientific-result change; the submission package is rebuilt after public-release identifiers are verified |
| Native-model phase | v1.2 / `PRJ008_SCORE_EXEC_V1_2` | Frozen scientific result |
| Tiered-discrimination phase | v1.3 / `PRJ008_SPECIFICITY_SCORE_EXEC_V1_3` | Frozen scientific result |
| Development phase | v2.0 with implementation amendments v2.0.1-v2.0.3 | Frozen scientific result |
| Integration phase | v1.0 | Post-result display/integration contract |
| Public archive cited by reviewed manuscript | Zenodo v1.0.1, DOI `10.5281/zenodo.21683046`; Git tag `v1.0.1`; commit `e5ae4d6bc5990601e065846d7e8842154d653c87` | Published but not clean-run complete |
| Corrected archive | Zenodo version DOI `10.5281/zenodo.21707461`; concept DOI `10.5281/zenodo.21683045`; Git tag `v1.1.0`; commit `5bbe6a207ed01a230a1c86adbddd4de6dd277361` | Published and independently download-verified; complete accession-to-score route |
| Corrected archive integrity | Standalone GitHub asset SHA-256 `8cce9c2ffda0cf4203a7239d6f6e75f51647ea087f5d014a320594a4fa57eecf`; Zenodo source ZIP SHA-256 `872b091b34e781ae2346a7749574e3ae980df1f0c81a092b1287d91755551ae1`; Zenodo-recorded MD5 `9d146c9805396ac85458b5fa14c622be` | GitHub asset 173/173 archive-manifest PASS; Zenodo source ZIP 173/173 archive-manifest and 8/8 source-data PASS |
| Technical-revision submission ZIP before identifier backfill | v2.0.3; SHA-256 `823a2e7ba743c49b16f4d48bdce58f7afaaf1aeaa0711b0ede09b38b752e3706` | Integrity verified; intentionally superseded by the final package after identifier backfill |

The Zenodo DOI, tagged commit, and archive hashes above were recorded only
after public release and independent download verification.

## Dated internal chronology

| Date | Record | Timing statement |
|---|---|---|
| 2026-07-29 | Phase-v1.2 score execution protocol | Internally frozen before the corresponding real-score execution |
| 2026-07-29 | Phase-v1.3 score execution protocol | Internally frozen before the corresponding real-score execution |
| 2026-07-29 | Model-development protocol v2.0 | Internally frozen before downloading or inspecting the direction of the locked GSE279929 challenge |
| 2026-07-29 | Input amendment v2.0.1 | Frozen before score or direction inspection for GSE279929 |
| 2026-07-29 | Implementation amendments v2.0.2-v2.0.3 | Recorded after fail-closed prefit implementation errors and before the single successful fit; labels, features, splits, penalty, threshold, and stopping rules were unchanged |
| 2026-07-29 | Integrated-evidence protocol v1.0 | Frozen after phase results but before integrated extraction and figure rendering |
| 2026-07-30 | Manuscript/submission package v1.2 | Initial reviewed package |
| 2026-07-30 | Major-revision archive/manuscript candidate v2.0-v2.0.3 | Reproducibility, reporting, and figure repair only; no scientific result changed |
| 2026-07-31 | Corrected reproducibility release v1.1.0 | Public-release step only; no model refit, tuning, new test, or scientific-result change |
| 2026-07-31 | Zenodo v1.1.0 verification | DOI, tag, commit, and both public archive hashes verified before manuscript backfill |

These records were not deposited prospectively in an external preregistration
registry. Their dates and hashes provide project-level integrity evidence, not
independent proof of prospective registration.

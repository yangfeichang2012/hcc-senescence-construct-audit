# T1. Dataset roles, sample accounting, and reuse boundaries

The 92-sample v2 universe contains all earlier-phase samples; phase counts are nested and must not be added.

| dataset | organism | cell_model | development_role | training_allowed | biological_sample_count | phase_reuse | split_role |
| --- | --- | --- | --- | --- | --- | --- | --- |
| GSE261099 | Homo sapiens | Huh7 | TRAIN_HCC_POSITIVE | YES | 9 | v1.2;v2.0.3 | LOSO_GSE261099;LOPO_TGFB |
| GSE288534 | Homo sapiens | Huh7 | TRAIN_HCC_POSITIVE | YES | 6 | v1.2;v2.0.3 | LOSO_GSE288534;LOPO_CDK4_6 |
| GSE153123 | Homo sapiens | HepG2 | TRAIN_HCC_MODERATE | YES | 6 | v1.3;v2.0.3 | LOSO_GSE153123;LOPO_RB_AXIS |
| GSE162175 | Homo sapiens | IMR90 | TRAIN_CROSS_TISSUE_POSITIVE_AND_QUIESCENCE | YES | 32 | v1.3;v2.0.3 | LOSO_GSE162175;LOPO_RAS;LOPO_DNA_DAMAGE;LOPO_CDK4_6 |
| GSE17546 | Homo sapiens | Huh7_clones | ADVERSARIAL_LINEAGE | NO | 12 | v1.3;v2.0.3 | NEVER_TRAIN_ADVERSARIAL_CHECK |
| GSE61110 | Homo sapiens | HepG2 | ADVERSARIAL_APOPTOSIS | NO | 3 | v1.3;v2.0.3 | NEVER_TRAIN_ADVERSARIAL_CHECK |
| GSE47739 | Homo sapiens | HepG2 | ADVERSARIAL_OXIDATIVE_DAMAGE | NO | 8 | v1.2;v2.0.3 | NEVER_TRAIN_ADVERSARIAL_CHECK |
| GSE260862 | Homo sapiens | Huh7 | ADVERSARIAL_HNF4A_RESTORE | NO | 6 | v1.2;v2.0.3 | NEVER_TRAIN_ADVERSARIAL_CHECK |
| GSE29084 | Homo sapiens | HepG2 | ADVERSARIAL_HNF4A_LOSS | NO | 4 | v1.2;v2.0.3 | NEVER_TRAIN_ADVERSARIAL_CHECK |
| GSE279929 | Homo sapiens | Huh7_97H_HepG2 | LOCKED_ADVERSARIAL_HYPOXIA | NO | 6 | v2.0.3 | NEVER_TRAIN_ADVERSARIAL_CHECK |

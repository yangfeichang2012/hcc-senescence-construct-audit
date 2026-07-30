# TS1. Full aggregate numeric evidence ledger

The TSV is authoritative and retains the union of every source field. This Markdown view is a compact reader view.

| ledger_row | phase | source_record_type | dataset | model_id | contrast_id | fold_id | target_group | reference_group | target_n | reference_n | native_delta | probability_delta | beta1_core | beta2_exit | beta3_confounder |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | v1.2 | v1_2_contrast_effect | GSE261099 | hUSI_rawrho_v1 | SEN1_TGFB |  | senescent | control | 3 | 3 | 0.04650668853256666 |  |  |  |  |
| 2 | v1.2 | v1_2_contrast_effect | GSE261099 | SenMayo_rank_v1 | SEN1_TGFB |  | senescent | control | 3 | 3 | 0.027793653598000012 |  |  |  |  |
| 3 | v1.2 | v1_2_contrast_effect | GSE288534 | hUSI_rawrho_v1 | SEN2_PALBO |  | palbociclib | control | 3 | 3 | 0.0581911086662 |  |  |  |  |
| 4 | v1.2 | v1_2_contrast_effect | GSE288534 | SenMayo_rank_v1 | SEN2_PALBO |  | palbociclib | control | 3 | 3 | 0.04165470650366676 |  |  |  |  |
| 5 | v1.2 | v1_2_contrast_effect | GSE47739 | hUSI_rawrho_v1 | SEN3_H2O2 |  | senescent | control | 4 | 4 | 0.068417462926175 |  |  |  |  |
| 6 | v1.2 | v1_2_contrast_effect | GSE47739 | SenMayo_rank_v1 | SEN3_H2O2 |  | senescent | control | 4 | 4 | 0.047128172950250014 |  |  |  |  |
| 7 | v1.2 | v1_2_contrast_effect | GSE261099 | hUSI_rawrho_v1 | ESC1_TGFB_ESCAPE |  | escape | senescent | 3 | 3 | -0.04226169157986667 |  |  |  |  |
| 8 | v1.2 | v1_2_contrast_effect | GSE261099 | SenMayo_rank_v1 | ESC1_TGFB_ESCAPE |  | escape | senescent | 3 | 3 | -0.010234550187000035 |  |  |  |  |
| 9 | v1.2 | v1_2_contrast_effect | GSE260862 | hUSI_rawrho_v1 | DIF1_HNF4A_RESTORE |  | pt3h2 | inactive_control | 3 | 3 | 0.029878746518866663 |  |  |  |  |
| 10 | v1.2 | v1_2_contrast_effect | GSE29084 | hUSI_rawrho_v1 | DIF2_HNF4A_KD |  | control | hnf4a_knockdown | 2 | 2 | 0.00654113914085 |  |  |  |  |
| 11 | v1.2 | v1_2_contrast_effect | GSE29084 | SenMayo_rank_v1 | DIF2_HNF4A_KD |  | control | hnf4a_knockdown | 2 | 2 | -0.01110134794100004 |  |  |  |  |
| 12 | v1.3 | v1_3_contrast_effect | GSE153123 | hUSI_rawrho_v1 | SR13_RB7LP_G1 |  | RB7LP | control |  |  | 0.0125323723122 |  |  |  |  |
| 13 | v1.3 | v1_3_contrast_effect | GSE17546 | hUSI_rawrho_v1 | SR13_CLONE_C |  | C3_senescent | C1_immortal |  |  | 0.0516597981209 |  |  |  |  |
| 14 | v1.3 | v1_3_contrast_effect | GSE17546 | SenMayo_rank_v1 | SR13_CLONE_C |  | C3_senescent | C1_immortal |  |  | 0.036126696833 |  |  |  |  |
| 15 | v1.3 | v1_3_contrast_effect | GSE17546 | hUSI_rawrho_v1 | SR13_CLONE_G |  | G12_senescent | G11_immortal |  |  | 0.0257765123923 |  |  |  |  |
| 16 | v1.3 | v1_3_contrast_effect | GSE17546 | SenMayo_rank_v1 | SR13_CLONE_G |  | G12_senescent | G11_immortal |  |  | 0.002207171703 |  |  |  |  |
| 17 | v1.3 | v1_3_contrast_effect | GSE17546 | hUSI_rawrho_v1 | SR13_CLONE_PAIR_SUMMARY |  | senescent_clone_pair | immortal_clone_pair |  |  | 0.0387181552566 |  |  |  |  |
| 18 | v1.3 | v1_3_contrast_effect | GSE17546 | SenMayo_rank_v1 | SR13_CLONE_PAIR_SUMMARY |  | senescent_clone_pair | immortal_clone_pair |  |  | 0.019166934268 |  |  |  |  |
| 19 | v1.3 | v1_3_contrast_effect | GSE61110 | hUSI_rawrho_v1 | SR13_ETO10_VS_0 |  | etoposide_10uM | etoposide_0uM |  |  | 0.0126669295807 |  |  |  |  |
| 20 | v1.3 | v1_3_contrast_effect | GSE61110 | SenMayo_rank_v1 | SR13_ETO10_VS_0 |  | etoposide_10uM | etoposide_0uM |  |  | 0.013510661647 |  |  |  |  |
| 21 | v1.3 | v1_3_contrast_effect | GSE61110 | hUSI_rawrho_v1 | SR13_ETO100_VS_0 |  | etoposide_100uM | etoposide_0uM |  |  | 0.0560744812379 |  |  |  |  |
| 22 | v1.3 | v1_3_contrast_effect | GSE61110 | SenMayo_rank_v1 | SR13_ETO100_VS_0 |  | etoposide_100uM | etoposide_0uM |  |  | 0.011161807162 |  |  |  |  |
| 23 | v1.3 | v1_3_contrast_effect | GSE61110 | hUSI_rawrho_v1 | SR13_ETO10_VS_100 |  | etoposide_10uM | etoposide_100uM |  |  | -0.0434075516572 |  |  |  |  |
| 24 | v1.3 | v1_3_contrast_effect | GSE61110 | SenMayo_rank_v1 | SR13_ETO10_VS_100 |  | etoposide_10uM | etoposide_100uM |  |  | 0.002348854485 |  |  |  |  |
| 25 | v1.3 | v1_3_contrast_effect | GSE162175 | hUSI_rawrho_v1 | SR13_IMR90_DOXO |  | doxorubicin_senescence | growing_control |  |  | 0.0954641379657 |  |  |  |  |
| 26 | v1.3 | v1_3_contrast_effect | GSE162175 | SenMayo_rank_v1 | SR13_IMR90_DOXO |  | doxorubicin_senescence | growing_control |  |  | 0.030655972046 |  |  |  |  |
| 27 | v1.3 | v1_3_contrast_effect | GSE162175 | hUSI_rawrho_v1 | SR13_IMR90_ETO |  | etoposide_senescence | growing_control |  |  | 0.101281992178 |  |  |  |  |
| 28 | v1.3 | v1_3_contrast_effect | GSE162175 | SenMayo_rank_v1 | SR13_IMR90_ETO |  | etoposide_senescence | growing_control |  |  | 0.0387409008677 |  |  |  |  |
| 29 | v1.3 | v1_3_contrast_effect | GSE162175 | hUSI_rawrho_v1 | SR13_IMR90_PALBO |  | palbociclib_senescence | growing_control |  |  | 0.0779016817796 |  |  |  |  |
| 30 | v1.3 | v1_3_contrast_effect | GSE162175 | SenMayo_rank_v1 | SR13_IMR90_PALBO |  | palbociclib_senescence | growing_control |  |  | 0.0148394999245 |  |  |  |  |
| 31 | v1.3 | v1_3_contrast_effect | GSE162175 | hUSI_rawrho_v1 | SR13_IMR90_IRRAD |  | irradiation_senescence | growing_control |  |  | 0.0786808150713 |  |  |  |  |
| 32 | v1.3 | v1_3_contrast_effect | GSE162175 | SenMayo_rank_v1 | SR13_IMR90_IRRAD |  | irradiation_senescence | growing_control |  |  | 0.0108493151422 |  |  |  |  |
| 33 | v1.3 | v1_3_contrast_effect | GSE162175 | hUSI_rawrho_v1 | SR13_IMR90_RAS |  | RAS_OIS | RAS_negative_control |  |  | 0.0770245850768 |  |  |  |  |
| 34 | v1.3 | v1_3_contrast_effect | GSE162175 | SenMayo_rank_v1 | SR13_IMR90_RAS |  | RAS_OIS | RAS_negative_control |  |  | 0.0797068087353 |  |  |  |  |
| 35 | v1.3 | v1_3_contrast_effect | GSE162175 | hUSI_rawrho_v1 | SR13_IMR90_QUIESC |  | quiescence | growing_control |  |  | 0.0145416375019 |  |  |  |  |
| 36 | v1.3 | v1_3_contrast_effect | GSE162175 | SenMayo_rank_v1 | SR13_IMR90_QUIESC |  | quiescence | growing_control |  |  | 0.00652711972075 |  |  |  |  |
| 37 | v2.0.3 | v2_internal_transport | GSE261099 |  |  | LOSO_GSE261099 | senescent | control | 3 | 3 |  | 0.2678680374633182 |  |  |  |
| 38 | v2.0.3 | v2_internal_transport | GSE288534 |  |  | LOSO_GSE288534 | palbociclib | control | 3 | 3 |  | 0.4616764352182765 |  |  |  |
| 39 | v2.0.3 | v2_internal_transport | GSE153123 |  |  | LOSO_GSE153123 | RB7LP | control | 3 | 3 |  | 0.08620729695897744 |  |  |  |
| 40 | v2.0.3 | v2_internal_transport | GSE162175 |  |  | LOSO_GSE162175 | quiescence | growing_control | 4 | 4 |  | 0.6804072510767236 |  |  |  |
| 41 | v2.0.3 | v2_internal_transport | GSE162175 |  |  | LOSO_GSE162175 | RAS_negative_control | growing_control | 4 | 4 |  | -0.027409491550755033 |  |  |  |
| 42 | v2.0.3 | v2_internal_transport | GSE162175 |  |  | LOSO_GSE162175 | doxorubicin_senescence | growing_control | 4 | 4 |  | 0.8262342719442046 |  |  |  |
| 43 | v2.0.3 | v2_internal_transport | GSE162175 |  |  | LOSO_GSE162175 | etoposide_senescence | growing_control | 4 | 4 |  | 0.8262698941576047 |  |  |  |
| 44 | v2.0.3 | v2_internal_transport | GSE162175 |  |  | LOSO_GSE162175 | palbociclib_senescence | growing_control | 4 | 4 |  | 0.825798445032514 |  |  |  |
| 45 | v2.0.3 | v2_internal_transport | GSE162175 |  |  | LOSO_GSE162175 | irradiation_senescence | growing_control | 4 | 4 |  | 0.8257983232636128 |  |  |  |
| 46 | v2.0.3 | v2_internal_transport | GSE162175 |  |  | LOSO_GSE162175 | RAS_OIS | RAS_negative_control | 4 | 4 |  | 0.8518931500245709 |  |  |  |
| 47 | v2.0.3 | v2_internal_transport | GSE261099 |  |  | LOPO_TGFB | senescent | control | 3 | 3 |  | 0.2678680374633182 |  |  |  |
| 48 | v2.0.3 | v2_internal_transport | GSE288534 |  |  | LOPO_CDK4_6 | palbociclib | control | 3 | 3 |  | 0.5986919921662748 |  |  |  |
| 49 | v2.0.3 | v2_internal_transport | GSE162175 |  |  | LOPO_CDK4_6 | palbociclib_senescence | growing_control | 4 | 4 |  | 0.7229034605111935 |  |  |  |
| 50 | v2.0.3 | v2_internal_transport | GSE153123 |  |  | LOPO_RB_AXIS | RB7LP | control | 3 | 3 |  | 0.08620729695897744 |  |  |  |
| 51 | v2.0.3 | v2_internal_transport | GSE162175 |  |  | LOPO_DNA_DAMAGE | doxorubicin_senescence | growing_control | 4 | 4 |  | 0.8839010938352838 |  |  |  |
| 52 | v2.0.3 | v2_internal_transport | GSE162175 |  |  | LOPO_DNA_DAMAGE | etoposide_senescence | growing_control | 4 | 4 |  | 0.8859700739458907 |  |  |  |
| 53 | v2.0.3 | v2_internal_transport | GSE162175 |  |  | LOPO_DNA_DAMAGE | irradiation_senescence | growing_control | 4 | 4 |  | 0.8660273448040481 |  |  |  |
| 54 | v2.0.3 | v2_internal_transport | GSE162175 |  |  | LOPO_RAS | RAS_negative_control | growing_control | 4 | 4 |  | -0.002791846919060814 |  |  |  |
| 55 | v2.0.3 | v2_internal_transport | GSE162175 |  |  | LOPO_RAS | RAS_OIS | RAS_negative_control | 4 | 4 |  | 0.5546741432059175 |  |  |  |
| 56 | v2.0.3 | v2_imr90_vs_quiescence |  |  |  | LOSO_GSE162175 | doxorubicin_senescence | quiescence | 4 | 4 |  | 0.145827020867481 |  |  |  |
| 57 | v2.0.3 | v2_imr90_vs_quiescence |  |  |  | LOSO_GSE162175 | etoposide_senescence | quiescence | 4 | 4 |  | 0.14586264308088104 |  |  |  |
| 58 | v2.0.3 | v2_imr90_vs_quiescence |  |  |  | LOSO_GSE162175 | palbociclib_senescence | quiescence | 4 | 4 |  | 0.14539119395579037 |  |  |  |
| 59 | v2.0.3 | v2_imr90_vs_quiescence |  |  |  | LOSO_GSE162175 | irradiation_senescence | quiescence | 4 | 4 |  | 0.14539107218688918 |  |  |  |
| 60 | v2.0.3 | v2_imr90_vs_quiescence |  |  |  | LOSO_GSE162175 | RAS_OIS | quiescence | 4 | 4 |  | 0.14407640739709227 |  |  |  |
| 61 | v2.0.3 | v2_adversarial_check | GSE261099 |  |  |  | escape | control | 3 | 3 |  | 0.017051917147155232 |  |  |  |
| 62 | v2.0.3 | v2_adversarial_check | GSE17546 |  |  |  | G12_senescent | G11_immortal | 3 | 3 |  | 0.2996051634939912 |  |  |  |
| 63 | v2.0.3 | v2_adversarial_check | GSE17546 |  |  |  | C3_senescent | C1_immortal | 3 | 3 |  | 0.5333218164316779 |  |  |  |
| 64 | v2.0.3 | v2_adversarial_check | GSE61110 |  |  |  | etoposide_10uM | etoposide_0uM | 1 | 1 |  | 0.0038796734627333795 |  |  |  |
| 65 | v2.0.3 | v2_adversarial_check | GSE61110 |  |  |  | etoposide_100uM | etoposide_0uM | 1 | 1 |  | 0.6374401544708281 |  |  |  |
| 66 | v2.0.3 | v2_adversarial_check | GSE47739 |  |  |  | senescent | control | 4 | 4 |  | 0.6468934610819809 |  |  |  |
| 67 | v2.0.3 | v2_adversarial_check | GSE260862 |  |  |  | pt3h2 | inactive_control | 3 | 3 |  | 0.3856599385715701 |  |  |  |
| 68 | v2.0.3 | v2_adversarial_check | GSE29084 |  |  |  | hnf4a_knockdown | control | 2 | 2 |  | -0.06584474683511757 |  |  |  |
| 69 | v2.0.3 | v2_adversarial_check | GSE279929 |  |  |  | hypoxia | control | 1 | 1 |  | 0.4383285140393323 |  |  |  |
| 70 | v2.0.3 | v2_adversarial_check | GSE279929 |  |  |  | hypoxia | control | 1 | 1 |  | 0.5522737806694167 |  |  |  |
| 71 | v2.0.3 | v2_adversarial_check | GSE279929 |  |  |  | hypoxia | control | 1 | 1 |  | 0.43337339818301707 |  |  |  |
| 72 | v2.0.3 | v2_fold_parameter |  |  |  | LOSO_GSE261099 |  |  |  |  |  |  | 1.176391956849734 | 0.9576366846368809 | 0.0 |
| 73 | v2.0.3 | v2_fold_parameter |  |  |  | LOSO_GSE288534 |  |  |  |  |  |  | 1.2306222722045148 | 0.7899153287203058 | 0.0 |
| 74 | v2.0.3 | v2_fold_parameter |  |  |  | LOSO_GSE153123 |  |  |  |  |  |  | 1.3142549459471848 | 0.9788220715958723 | 0.0 |
| 75 | v2.0.3 | v2_fold_parameter |  |  |  | LOSO_GSE162175 |  |  |  |  |  |  | 0.6445424464576109 | 0.5993175238654266 | 0.0 |
| 76 | v2.0.3 | v2_fold_parameter |  |  |  | LOPO_TGFB |  |  |  |  |  |  | 1.176391956849734 | 0.9576366846368809 | 0.0 |
| 77 | v2.0.3 | v2_fold_parameter |  |  |  | LOPO_CDK4_6 |  |  |  |  |  |  | 1.2457833157225568 | 0.36417236447210577 | 0.0 |
| 78 | v2.0.3 | v2_fold_parameter |  |  |  | LOPO_RB_AXIS |  |  |  |  |  |  | 1.3142549459471848 | 0.9788220715958723 | 0.0 |
| 79 | v2.0.3 | v2_fold_parameter |  |  |  | LOPO_DNA_DAMAGE |  |  |  |  |  |  | 1.1455420881754637 | 0.3118061615073926 | 0.0 |
| 80 | v2.0.3 | v2_fold_parameter |  |  |  | LOPO_RAS |  |  |  |  |  |  | 1.2260696995583746 | 0.7821749199663289 | 0.0 |
| 81 | v2.0.3 | v2_fold_parameter |  |  |  | FINAL_FIT |  |  |  |  |  |  | 1.3450297870539274 | 0.8837212316196168 | 0.0 |

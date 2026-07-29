# HCC 衰老综合证据账本与全部图表 v1.0

- 项目：`PRJ-2026-008`
- 冻结协议：`PRJ008_HCC_SENESCENCE_INTEGRATED_EVIDENCE_PROTOCOL_V1_0`
- 执行合同：`PRJ008_HCC_SENESCENCE_INTEGRATED_EVIDENCE_EXEC_V1_0`
- 执行日期：2026-07-29
- 状态：`INTEGRATED_EVIDENCE_LEDGER_AND_ALL_CONTRACTED_ASSETS_COMPLETE`
- 合同验证：`PASS / 55 OF 55`

## 1. 执行边界

本次只读取冻结合同登记的聚合结果、设计清单、冻结判定和完整性记录。没有读取表达矩阵、样本级评分、中心化模块分数或样本概率向量；没有新增假设检验、置信区间、标准化、模型拟合、阈值或特征选择。

v1.2、v1.3和v2.0.3仍是三个回答不同问题的证据层，不进行效应合并、Meta分析、模型平均、跨模型标准化或多数表决。v1.2的33个样本与v1.3的53个样本嵌套在v2的92个样本开发宇宙内；不能把阶段样本数相加为独立证据。

## 2. 综合证据账本

已生成：

- `TS1_full_aggregate_numeric_evidence_ledger.tsv`：81行，构成为11项v1.2效应、25项v1.3效应、19项v2内部运输、5项IMR90相对静息、11项对抗检查和10组拟合系数。
- `integrated_claim_evidence_ledger.tsv`：9条冻结主张及其证据来源和禁止升级边界。
- `TS2_input_integrity_and_validation_registry.tsv`：84行，包括3条独立验证摘要和81条完整性清单记录。
- `TS3_prefit_fail_closed_event_ledger.tsv`：两次预拟合失败关闭与一次成功执行，共3行。

权威数值账本：`outputs/integrated_evidence_v1_0/tables/TS1_full_aggregate_numeric_evidence_ledger.tsv`。

## 3. 全部合同资产

| ID | 资产 | 完成状态 |
|---|---|---|
| F1 | 三阶段证据架构与10个数据集复用矩阵 | SVG、300-dpi PNG、PDF |
| F2 | v1.2与v1.3两个原生模型的全部36行响应 | SVG、300-dpi PNG、PDF |
| F3 | HCC 6行、IMR90 5行及对抗检查11行 | SVG、300-dpi PNG、PDF |
| F4 | 10个冻结拟合的core、exit、confounder系数 | SVG、300-dpi PNG、PDF |
| T1 | 10个数据集角色、92样本记账与复用边界 | TSV、Markdown |
| T2 | 三阶段冻结判定和主张上限 | TSV、Markdown |
| FS1 | 10+7+90个登记覆盖率行及1个显式NA展示 | SVG、300-dpi PNG、PDF |
| FS2 | 189/189行正交构念矩阵 | SVG、300-dpi PNG、PDF |
| TS1 | 81行完整聚合数值账本 | TSV、Markdown |
| TS2 | 输入完整性和独立验证登记 | TSV、Markdown |
| TS3 | 预封闭实现事件账本 | TSV、Markdown |

六幅图的PNG尺寸为：

- F1：3600×3300
- F2：4200×5400
- F3：4200×3600
- F4：4200×3000
- FS1：4500×3000
- FS2：4800×4200

六幅PNG已逐图视觉检查：标题、面板、标签、坐标范围、零线、缺失值、全部规定行及谱系模块分隔均可见，无裁切或空白图。

## 4. 综合结果

固定的综合结论保持不变：

> 在冻结的HCC和IMR90扰动分析中，衰老样转录响应及内部方向运输具有重复性；但相对于缺氧、损伤、凋亡和肝细胞谱系状态的特异性未建立，因此开发模型不得晋级。

具体证据层为：

1. v1.2：两个原生模型在4/4个主锚“对比×模型”行中方向为正，但11/11个Holm结果不显著；两模型也响应氧化损伤，hUSI存在谱系敏感性。
2. v1.3：分层构念支持为2/3，冻结判定`PARTIAL_TIERED_SPECIFICITY_SUPPORT`；精确HCC核心门仍为0通过。
3. v2.0.3：HCC必需内部留出6/6为正，IMR90衰老相对静息5/5为正；但缺氧3/3触发停止，损伤与凋亡旗标阳性。
4. 10/10个拟合的`beta3_confounder=0`，模型没有学出有效的负向去混杂。
5. FS2按全部189行确定对称色阶`±0.102`，缺失项保留为NA；没有选择模块或裁剪不利方向。

因此，本包不支持“HCC特异性衰老评分”“外部验证模型”“不可逆衰老”“因果机制”“临床标志物”或“治疗指导”。

## 5. 失败关闭与实现透明度

第一次正式封包在所有表格和18个图文件已经生成后，因实现检查把TS2预期行数误写为87而`FAIL_CLOSED`。正确算术为：

`3条验证摘要 + 13条v1.2清单 + 10条v1.3清单 + 53条v2执行清单 + 5条v2最终验证清单 = 84行`。

修复只改变该算术QA期望；81行数值账本、5张表、绘图数据和18个图文件均未重新抽取、未重新绘制、未改值或筛行。修复前科学资产逐文件哈希已保存，最终事件记录为：

- `outputs/integrated_evidence_v1_0/prefinalization_fail_closed_audit.json`
- `outputs/integrated_evidence_v1_0/prefinalization_scientific_asset_hashes.tsv`

## 6. QA与交付

- 合同检查：55/55 PASS
- 输出清单：42个文件，重新核验哈希不一致0
- 数值账本：81行
- 主张账本：9行
- 合同表格：5张
- 合同图：6张、18个图文件
- 样本级/表达级输入读取：0
- 新统计或新模型：0

输出入口：

- `outputs/integrated_evidence_v1_0/integrated_evidence_report.md`
- `outputs/integrated_evidence_v1_0/execution_summary.json`
- `outputs/integrated_evidence_v1_0/contract_validation.json`
- `outputs/integrated_evidence_v1_0/asset_manifest.tsv`
- `outputs/integrated_evidence_v1_0/tables/`
- `outputs/integrated_evidence_v1_0/figures/`

当前阶段可以进入基于冻结主张和已生成资产的结果写作；不得再以版面或叙事为由更换数据、对比、方向、坐标、模型或结论。

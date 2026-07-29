---
type: result-blind-input-implementation-amendment
project_id: PRJ-2026-008
parent_protocol_id: PRJ008_HCC_SENESCENCE_MODEL_DEVELOPMENT_V2_0
amendment_id: PRJ008_HCC_SENESCENCE_MODEL_DEVELOPMENT_INPUT_V2_0_1
status: frozen-before-gse279929-score-or-direction
created: 2026-07-29
updated: 2026-07-29
tags: [科研/HCC, 科研/衰老, 科研/输入审计, 科研/协议修订]
---

# HCC衰老模型开发输入实现修订 v2.0.1

## 触发事实

GSE279929的6个作者FPKM文件通过结构读取后确认：

- 每个文件只包含`FPKM>0`的行，源文件中0值行均为0；
- 6个文件的数值NCBI Gene ID行数为14,218–14,806；
- 共同交集12,639，合并并集16,588；
- 另有无HGNC符号的`BGI_novel_G...`和`NONHSAG...`行；
- 本发现仅来自文件结构和ID集合，没有比较control与hypoxia的表达方向。

因此，直接用各文件现有行分别计算rank会造成样本间特征轴不同，违反v2.0的
共同模块定义。

## 冻结修订

在任何模块分数、组间方向或模型训练之前，GSE279929固定按以下规则重建：

1. 以6个文件中**数值NCBI Gene ID的并集**作为共同特征轴；
2. 某样本中缺失的数值Gene ID固定填为`FPKM=0`；
3. 在Gene ID层完成共同轴后做`log1p(FPKM)`；
4. 使用作者`Symbol`列并经当前HGNC规范化；
5. 多个Gene ID映射同一规范符号时，对`log1p(FPKM)`取均值；
6. 无HGNC符号的BGI novel与NONHSAG行全部排除；
7. 禁止再按表达量、组别、方差、差异或模块结果过滤基因。

该0填充不是结果后插补，而是作者“只输出正FPKM行”的固定逆向重建。机器可读
版本见`data/model_development_v2_input_amendment_v2_0_1.json`。

## 未改变内容

- v2.0训练标签、九个模块、三特征估计器、拆分和停止规则不变；
- GSE279929仍是永不进入训练的锁模后缺氧对抗挑战；
- 每个细胞系每状态仍只有1个文库，不能写成N=3/组；
- 当前仍不授权模块评分、方向查看或模型训练。

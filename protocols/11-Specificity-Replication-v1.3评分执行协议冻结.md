---
type: protocol-freeze
project_id: PRJ-2026-008
protocol_id: PRJ008_SPECIFICITY_SCORE_EXEC_V1_3
version: 1.3.0
date_frozen: 2026-07-29
status: frozen-awaiting-explicit-real-execution-go
---

# Specificity Replication v1.3 评分执行协议冻结

## 冻结结论

已在不读取四个真实表达矩阵、不计算真实分数和不查看效应方向的条件下，冻结
`PRJ008_SPECIFICITY_SCORE_EXEC_V1_3`。协议已通过 Python 编译、合成数据自检、
默认 fail-closed 和错误协议号 fail-closed 检查。

当前允许的下一步只有一次性真实评分执行；执行仍需用户另行明确批准。

## 冻结输入

| 数据集 | 生物学样本 | 可执行模型 | 证据层 |
|---|---:|---|---|
| GSE153123 | 7 | hUSI | HCC RB 轴敏感性 |
| GSE17546 | 6 | hUSI、SenMayo | 克隆/谱系对抗性挑战，描述性 |
| GSE61110 | 3 | hUSI、SenMayo | HCC 衰老—凋亡对照，描述性 |
| GSE162175 | 37 | hUSI、SenMayo | 跨组织衰老—静息校准 |

合计冻结 4 个数据集、53 个样本、100 个预期样本分数行。GSE153123 的
SenMayo 固定输出 `NOT_ESTIMATED_COVERAGE_GATE`，不得降覆盖门、插补或返回
RAW 数据救援。

## 冻结效应与统计家族

- 13 个基础对比扩展为 25 个“对比 × 模型”效应行。
- 13 行为有限推断：原生均值差、Hedges g、精确双侧标签置换 P 值。
- 12 行为描述性：只报告冻结聚合方式下的原生差值，不产生 P 值或 Hedges g。
- 13 个推断行组成唯一 `SR13_INFERENTIAL_13` 家族，统一作 Holm 校正。
- P 值只作支持性信息，不参与构念判定；不允许因显著性改变方向规则。

## 冻结构念判定

最终矩阵保留三个互不替代的组成部分：

1. GSE153123 的 HCC hUSI RB 敏感性；
2. GSE61110 的双模型 HCC 衰老—凋亡描述性区分；
3. GSE162175 的双模型跨组织衰老敏感性与静息区分。

GSE17546 单独报告为克隆/谱系对抗性挑战，不作为必须为正的证据。

三个组成部分全部通过时，最高标签仅为
`TIERED_SPECIFICITY_SUPPORT_NOT_HCC_REPLICATION`；两个通过为
`PARTIAL_TIERED_SPECIFICITY_SUPPORT`；零或一个通过为
`NO_TIERED_SPECIFICITY_SUPPORT_OR_DIVERGENCE`。由于第二批数据中完整 HCC
核心门为 0 通过，v1.3 无论得到什么方向，都不能写成 HCC 特异性复现。

## 执行锁

执行器：`code/08_execute_specificity_replication_v1_3.py`。

- 默认调用只会 fail-closed。
- 合成自检不会读取真实矩阵。
- 真实执行必须同时提供 `--execute-real-data`、精确协议号和项目 outputs 下一个
  尚不存在的新目录。
- 执行前核验所有冻结资产与四个输入文件的 SHA-256；不一致即停止。
- 不覆盖已有输出，不写出标准化表达矩阵。

## 冻结验证

合成自检固定检查：

- 4 个数据集、53 个样本、100 个预期分数行；
- 13 个基础对比、25 个效应行；
- 13 个推断行、12 个描述行和 13 项 Holm 家族；
- 精确置换、Hedges g、Holm 的数值路径；
- 阳性、部分和阴性/分歧三条判定路径；
- GSE153123 SenMayo 不可估计；
- 真实矩阵读取、真实评分、真实效应和结局读取均为 `false`。

资产哈希见
`outputs/specificity_replication_v1_3_protocol/protocol_integrity.tsv`，机器可读冻结状态见
`outputs/specificity_replication_v1_3_protocol/execution_protocol_freeze.json`。

## 当前状态

`READY_FOR_ONE_SHOT_TIERED_REAL_SCORE_EXECUTION_AWAITING_USER_GO`

本步没有读取真实表达矩阵、没有计算真实模型分数、效应、P 值，也没有读取任何结局。

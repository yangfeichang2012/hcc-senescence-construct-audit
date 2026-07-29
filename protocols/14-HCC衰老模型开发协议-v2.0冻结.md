---
type: frozen-model-development-protocol
project_id: PRJ-2026-008
protocol_id: PRJ008_HCC_SENESCENCE_MODEL_DEVELOPMENT_V2_0
status: frozen-before-minimal-matrix-download
created: 2026-07-29
updated: 2026-07-29
tags: [科研/HCC, 科研/衰老, 科研/模型开发, 科研/协议冻结]
---

# HCC-Senescence Model Development Protocol v2.0

## 冻结状态

协议ID：

`PRJ008_HCC_SENESCENCE_MODEL_DEVELOPMENT_V2_0`

本协议在下载GSE279929表达归档、查看该队列任何组间方向、训练模型、筛基因、
定权重或计算候选概率之前冻结。v1.2与v1.3的输入、模型、结果和判定保持不变。

当前授权仅包括：

1. 冻结协议与机器可读清单；
2. 下载最小开发矩阵包；
3. 做文件、物种、基因ID、样本映射、归一化结构和模块覆盖率预检。

当前**不授权**真实训练、查看新队列分数方向、选择模型或修改停止规则。

## 目标与结论上限

目标不是再造一个预后分数，而是开发一个低自由度的
HCC校准衰老概率，同时显式保存损伤、凋亡、缺氧、EMT和肝细胞谱系警报。

在未来出现锁模后、未触碰、每组至少3个生物学重复的人HCC真阳性队列前，
结论上限固定为：

`DEVELOPMENTAL_HCC_CALIBRATED_SENESCENCE_MODEL_NOT_EXTERNALLY_VALIDATED`

## 冻结训练标签

### 高置信阳性

- GSE261099：Huh7 TGF-β senescent vs control；
- GSE288534：Huh7 palbociclib vs control；
- GSE162175：IMR90 doxorubicin、etoposide、palbociclib、irradiation及
  RAS-OIS五类衰老。

### 中等置信阳性

- GSE153123：HepG2 RB7LP vs control，组总权重固定为0.5。该状态混合停滞、
  衰老和凋亡，且SenMayo覆盖门失败；只能以中等权重进入使用hUSI核心特征的
  开发模型，SenMayo仍输出不可估计，不得插补或降门。

### 明确非衰老参照

- 各HCC阳性扰动的同实验control；
- GSE162175 growing control、quiescence和RAS negative control。

### 永不进入训练的竞争构念

- GSE17546：clone/肝细胞分化混杂；
- GSE61110：低剂量senescence-like与高剂量apoptosis，均为N=1；
- GSE47739：H2O2损伤—衰老混合；
- GSE260862与GSE29084：相反方向的HNF4A分化挑战；
- GSE279929：Huh7、97H、HepG2缺氧挑战，方向在锁模前保持封存；
- GSE261099长期TGF-β resistant escape。

完整标签见`data/model_development_v2_label_manifest.tsv`。

## 冻结模块

### 候选模型的三个自由特征

1. `CORE`：同数据集对照中心化后的`hUSI_rawrho_v1`，在训练折内用
   median与`1.4826×MAD`稳健标准化；
2. `EXIT`：Hallmark E2F targets的负向rank模块，即
   `1 - mean within-sample percentile rank`，同样只在训练折内标准化；
3. `CONFOUNDER`：P53、apoptosis、hypoxia、EMT四个对照中心化模块经训练折
   标准化后取`max(0, z_P53, z_apoptosis, z_hypoxia, z_EMT)`。

### 只审计、不进入拟合的模块

- SenMayo：SASP/衰老正交审计；
- Hoshida S3：肝细胞分化身份警报；
- Hallmark xenobiotic metabolism：肝细胞代谢身份警报。

所有模块来源、哈希、基因数、方向及80%覆盖门见
`data/model_development_v2_module_manifest.tsv`。不得新增、删除、合并模块，
不得用训练结果筛基因。

## 冻结估计器

样本先在同数据集、同细胞背景内减去冻结reference group均值。模型固定为：

`logit(p) = β0 + β1×CORE + β2×EXIT + β3×CONFOUNDER`

约束：

- `β1 ≥ 0`；
- `β2 ≥ 0`；
- `β3 ≤ 0`；
- 固定L2惩罚`λ=1`，截距不惩罚；
- 固定使用SciPy L-BFGS-B；
- 概率阈值固定0.5；
- 禁止阈值优化、特征选择、超参数搜索、逐步法、LASSO或结果后改方向。

每个训练group的总权重固定为1；GSE153123各group为0.5。组内每个生物学
重复的权重为组总权重除以重复数。细胞数、探针数和技术重复不增加N。

## 冻结拆分

不允许随机样本拆分。固定两类内部运输：

1. leave-one-study-out：依次整体留出GSE261099、GSE288534、GSE153123、
   GSE162175；
2. leave-one-perturbation-family-out：依次整体留出TGF-β、CDK4/6、RB、
   DNA damage和RAS。

评价单位为`研究×细胞模型×扰动`的生物学group，中位候选概率和相对reference
的概率差为主要输出。完整折叠见
`data/model_development_v2_split_manifest.tsv`。

GSE279929及所有其他竞争构念永不进入训练或调参。

## 最小开发矩阵包

九个既有矩阵只读复用，不重复下载：

- 训练：GSE261099、GSE288534、GSE153123、GSE162175；
- 对抗性：GSE17546、GSE61110、GSE47739、GSE260862、GSE29084。

唯一新增数据集固定为GSE279929，仅允许下载：

1. `GSE279929_RAW.tar`，官方声明为6个样本的逐样本处理后FPKM文件；
2. `GSE279929_series_matrix.txt.gz`；
3. `GSE279929_family.soft.gz`。

总预期下载约28.82 MB。禁止FASTQ、BAM、SRA和其他队列。下载前清单见
`data/model_development_v2_download_manifest.tsv`。

## 停止规则

以下任一触发即fail closed：

1. 协议、模块、标签、拆分或既有矩阵任一哈希不符；
2. GSE279929不是恰好6个人HCC处理后FPKM样本，或不能闭合
   Huh7/97H/HepG2各自control—hypoxia映射；
3. 任一正式训练数据的候选模型模块覆盖低于80%；
4. HCC阳性不足3条扰动轴或不足2个HCC细胞模型；
5. 高置信跨组织衰老group不足5个，或明确非衰老reference不足3个；
6. 任一训练折MAD为0，或任一约束优化不收敛；
7. 三条HCC阳性轴中任一留出概率差不大于0；
8. IMR90五类衰老中少于4类在留出评估中高于quiescence；
9. GSE279929三个细胞系中至少2个出现正向概率差且跨越0.5，则停止
   “特异性模型”晋级；
10. HNF4A恢复和HNF4A敲低两个相反方向挑战均提高候选概率，则停止
    “特异性模型”晋级；
11. 无论内部结果如何，没有未来未触碰HCC真阳性外部测试时，永不升级为
    “已验证HCC衰老评分”。

凋亡和H2O2响应因现有数据N或构念混合，不单独删除模型，但必须产生
`APOPTOSIS_SENSITIVITY_FLAG`或`DAMAGE_SENSITIVITY_FLAG`并限制解释。

## 执行边界

- 本协议冻结时，新表达矩阵读取0、训练0、候选概率0、组间方向0；
- 下载后只允许结构与覆盖率预检；
- 真实训练必须等待新的用户明确GO；
- 任何失败不得通过换队列、换模块、降覆盖门、插补、选阈值或改停止规则救援。

机器可读协议见`data/model_development_v2_protocol.json`。

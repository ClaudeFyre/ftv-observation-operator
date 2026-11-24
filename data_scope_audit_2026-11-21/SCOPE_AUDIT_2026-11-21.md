# 数据核实范围扩展审计（只读）

生成时间：2026-11-21T03:53:25.917474+00:00。

本审计只读 `cohort/` 与冻结分区清单，统计此前未单独报告的**测量定义事实**；
不重训模型、不读取预留结局、不改动任何冻结输出。它不构成性能结论。

## 1. 队列结构

| 项目 | 值 |
|---|---:|
| 访视表行数 | 3163 |
| 唯一患者 | 832 |
| 患者表行数 | 985 |
| 无患者键的头记录行（已排除） | 118 |
| T0/T1/T3 三次齐全的患者 | 696 |
| 核心访视不全的患者 | 136 |
| 重复 患者×访视 键 | 0 |

访视标签分布：T0 817；T1 782；T2 730；T3 716。

## 2. PE 阈值跨访视一致性

| 项目 | 值 |
|---|---:|
| 三次核心访视阈值一致的患者 | 828 |
| 三次核心访视阈值不一致的患者 | 4 |

核心访视阈值分布：70.0% 2226 次（96.16%）；50.0% 42 次（1.81%）；60.0% 23 次（0.99%）；40.0% 20 次（0.86%）；30.0% 3 次（0.13%）；80.0% 1 次（0.04%）。

## 3. 采集覆盖（跨中心/厂商的算子适用性证据）

匿名中心数：22。按中心的患者数分布见 `scope_audit.json`。

厂商（核心访视）：GE MEDICAL SYSTEMS 2290（75.21%）；Philips Medical Systems 400（13.14%）；SIEMENS 344（11.3%）；Philips Healthcare 11（0.36%）。

场强（核心访视）：1.5 T 2121（69.66%）；3.0 T 914（30.02%）；MISSING T 8（0.26%）；0.0 T 2（0.07%）。

## 4. FTV 值与体素计数一致性

| 项目 | 值 |
|---|---:|
| valid_ftv_pe 为真的访视 | 3045 |
| FTV_PE 为零的访视 | 51 |
| 缺失 FTV_PE 的访视 | 0 |
| 体素残差样本数 | 3039 |
| 残差绝对值中位数 (mL) | 3.199973619416596e-11 |
| 残差绝对值最大值 (mL) | 3.095789224971668e-08 |
| 残差 > 1e-6 mL 的访视 | 0 |

## 5. 分区与预留中心构成

分区角色：development 544；confirmation_reserved_not_scored 148；not_in_partition 140。

预留患者 148 人；中心构成：AAN 116；AAA 32；厂商构成：GE MEDICAL SYSTEMS 116；Philips Medical Systems 32。

## 6. 解释边界

- Cohort-membership and source-table facts only; no new performance estimate and no reserved-center scoring.
- Manufacturer/field-strength are acquisition metadata; they do not establish scanner-protocol harmonisation.
- Residual field reflects stored voxel-volume arithmetic agreement, not pixel-level mask re-derivation.
- Reserved patients were not read for outcome or scored here; their composition is reported from the frozen manifest only.

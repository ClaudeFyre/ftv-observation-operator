# S2/S3 只读审计：厂商分层复现与阈值来源

生成时间：2026-11-21T04:23:31.053905+00:00。只读，不重新下载、不重训、不读预留结局、不改冻结输出。

## S2 · 厂商与场强分层的算子复现

数据来源：v4 开发集逐访视 Dice（3D 26 邻域算子），与队列表的采集元数据 join；共 240 次访视，成功 join 240 次，未匹配 0 次。

按厂商：

| 厂商 | n | Dice 中位数 | 最小 | <0.95 例数 | <0.95 比例 |
|---|---:|---:|---:|---:|---:|
| GE MEDICAL SYSTEMS | 186 | 0.9986 | 0.0 | 7 | 3.8% |
| Philips Medical Systems | 18 | 0.9846 | 0.8377 | 4 | 22.2% |
| SIEMENS | 36 | 0.9992 | 0.9659 | 0 | 0.0% |

按场强：

| 场强 | n | Dice 中位数 | <0.95 例数 |
|---|---:|---:|---:|
| 1.5 T | 185 | 0.9986 | 9 |
| 3.0 T | 54 | 0.9978 | 2 |
| MISSING T | 1 | 0.9989 | 0 |

按厂商×场强：

| 组合 | n | Dice 中位数 | <0.95 例数 |
|---|---:|---:|---:|
| GE MEDICAL SYSTEMS | 1.5T | 161 | 0.9988 | 7 |
| GE MEDICAL SYSTEMS | 3.0T | 24 | 0.9966 | 0 |
| GE MEDICAL SYSTEMS | MISSINGT | 1 | 0.9989 | 0 |
| Philips Medical Systems | 1.5T | 10 | 0.9866 | 2 |
| Philips Medical Systems | 3.0T | 8 | 0.9845 | 2 |
| SIEMENS | 1.5T | 14 | 0.9985 | 0 |
| SIEMENS | 3.0T | 22 | 0.9993 | 0 |

覆盖 16 个匿名中心；中心级明细见 JSON。

解释边界：这是**已有复现结果的分层报告**，不是新采集数据或新复现。小层（如 Philips 3.0T 仅 8 次）仅作描述，不足以作厂商间优劣判断。

## S3 · 跨集合重复与阈值来源

- 跨 I-SPY2 / ACRIN-6698 两个集合出现的患者：0 人。在此派生队列中未发现跨集合重复入组；这不等于原始 TCIA 集合间无重叠。
- 核心访视（T0/T1/T3）出现非 70% PE 阈值的患者：33 人。
- 阈值跨访视发生变化的患者：4 人；个体编号在公开代码包中隐去，四人均在冻结分区之外（not_in_partition）。

The frozen cohort excluded patients whose PE threshold changed across T0/T1/T3; the four discovered here match that exclusion rule. No re-inclusion was performed.

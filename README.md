# GLT_align配套程序说明书
## 1. 程序说明
本项目为论文配套的 RNA 结构比对与聚类复现实验程序。程序以 bpRNA `.st` 结构文件为输入，完成 RNA 二级结构解析、两两结构比对、GLT 融合相似度计算、Affinity Propagation 聚类和聚类指标评价。
核心相似度模型为：
GLT_align = Global self-normalized similarity + Local self-normalized similarity + Token Jaccard similarity

主要程序文件如下：
| 文件 | 说明 |
| `V7_bpRNA_align_plus.py` | RNA 结构比对核心程序 |
| `scripts/run_pairwise.py` | 生成两两比对得分矩阵和相似度矩阵 |
| `scripts/run_cluster_eval.py` | 基于相似度矩阵进行聚类评价 |
| `scripts/run_all_reproduction.py` | 论文实验复现总入口 |

## 2. 运行方法
进入项目目录并安装依赖：

```bash
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
```

运行论文中的三个实验：
```bash
.venv/bin/python scripts/run_all_reproduction.py --experiment main
.venv/bin/python scripts/run_all_reproduction.py --experiment ablation
.venv/bin/python scripts/run_all_reproduction.py --experiment seq-weight
```
其中 `main` 为五个正式数据集的GLT_align主实验，`ablation` 为Global/Local/Token消融实验，`seq-weight` 为序列权重参数扫描实验。运行结果会输出到 `results/reproduction_runs/` 目录。

## 3. 原始数据
原始数据位于：data/benchmarks/
每个数据集包含：
- `manifest.tsv`：RNA 编号、家族标签和结构文件路径；
- `structures/*.st`：bpRNA 格式的 RNA 二级结构文件。
正式实验数据集如下：
| 数据集 | RNA 数量 |
|---|---:|
| `riboswitch` | 42 |
| `miRNA` | 56 |
| `three_segment` | 55 |
| `four_segment` | 42 |
| `combined` | 195 |

## 4. 数据处理流程
程序处理步骤如下：
1. 读取 `manifest.tsv` 中的 RNA 记录和家族标签。
2. 解析对应的 bpRNA `.st` 结构文件。
3. 对每个数据集内 RNA 进行两两结构比对。
4. 计算 Global、Local 和 Token 三类相似度。
5. 融合得到 GLT 相似度矩阵。
6. 使用 Affinity Propagation 对 RNA 进行聚类。
7. 输出 accuracy、Jaccard、silhouette 等评价指标。

## 5. 处理后的数据
实验结果位于：results/reproduction_runs/submission_paper_full_20260612_124656/
主要结果文件如下：
| 文件或目录 | 说明 |
|---|---|
| `summary.tsv` | 全部实验结果汇总 |
| `run_config.json` | 实验参数配置 |
| `run.log` | 实验运行日志 |
| `<experiment>/<dataset>/pairwise/` | 两两比对矩阵和相似度矩阵 |
| `<experiment>/<dataset>/cluster_eval/` | 聚类评价结果 |

典型输出文件包括：
| 文件 | 说明 |
|---|---|
| `optimized_similarity_matrix.tsv` | GLT 融合相似度矩阵 |
| `score_matrix.tsv` | 全局结构比对得分矩阵 |
| `local_self_norm_matrix.tsv` | 局部归一化相似度矩阵 |
| `token_jaccard_matrix.tsv` | token Jaccard 相似度矩阵 |
| `metrics.json` | 聚类评价指标 |
| `cluster_eval_report.md` | 聚类评价报告 |

当前结果集包含 55 条正式实验结果：

| 实验 | 数量 |
|---|---:|    
| 主实验 `main` | 5 |             ----------5个数据集*1种情况
| 消融实验 `ablation` | 20 |      ----------5个数据集*4种情况
| 序列权重扫描 `seq-weight` | 30 |---------5个数据集*6种情况
| 合计 | 55 |


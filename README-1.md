# GLT_align Supporting Program Manual

## 1. Program Description

This project provides the reproduction code for the RNA structural alignment and clustering experiments associated with the paper. The program takes bpRNA `.st` structure files as input and performs RNA secondary structure parsing, pairwise structural alignment, GLT fused similarity calculation, Affinity Propagation clustering, and clustering metric evaluation.

The core similarity model is:

GLT_align = Global self-normalized similarity + Local self-normalized similarity + Token Jaccard similarity

Main program files:

| File | Description |
|---|---|
| `V7_bpRNA_align_plus.py` | Core RNA structural alignment program |
| `scripts/run_pairwise.py` | Generates pairwise alignment score matrices and similarity matrices |
| `scripts/run_cluster_eval.py` | Performs clustering evaluation based on similarity matrices |
| `scripts/run_all_reproduction.py` | Main entry point for reproducing the paper experiments |

## 2. How to Run

Enter the project directory and install dependencies:

```bash
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
```

Run the three experiments from the paper:

```bash
.venv/bin/python scripts/run_all_reproduction.py --experiment main
.venv/bin/python scripts/run_all_reproduction.py --experiment ablation
.venv/bin/python scripts/run_all_reproduction.py --experiment seq-weight
```

Here, `main` is the main GLT_align experiment on the five official datasets, `ablation` is the Global/Local/Token ablation experiment, and `seq-weight` is the sequence weight parameter sweep experiment. Results are written to the `results/reproduction_runs/` directory.

## 3. Raw Data

The raw data are located in:

`data/benchmarks/`

Each dataset contains:

- `manifest.tsv`: RNA IDs, family labels, and structure file paths;
- `structures/*.st`: RNA secondary structure files in bpRNA format.

Official experimental datasets:

| Dataset | Number of RNAs |
|---|---:|
| `riboswitch` | 42 |
| `miRNA` | 56 |
| `three_segment` | 55 |
| `four_segment` | 42 |
| `combined` | 195 |

## 4. Data Processing Workflow

The processing steps are:

1. Read RNA records and family labels from `manifest.tsv`.
2. Parse the corresponding bpRNA `.st` structure files.
3. Perform pairwise structural alignment for RNAs within each dataset.
4. Compute Global, Local, and Token similarities.
5. Fuse them into the GLT similarity matrix.
6. Cluster RNAs using Affinity Propagation.
7. Output evaluation metrics such as accuracy, Jaccard, and silhouette score.

## 5. Processed Data

Experimental results are located in:

`results/reproduction_runs/submission_paper_full_20260612_124656/`

Main result files:

| File or Directory | Description |
|---|---|
| `summary.tsv` | Summary of all experimental results |
| `run_config.json` | Experimental parameter configuration |
| `run.log` | Experiment run log |
| `<experiment>/<dataset>/pairwise/` | Pairwise alignment matrices and similarity matrices |
| `<experiment>/<dataset>/cluster_eval/` | Clustering evaluation results |

Typical output files include:

| File | Description |
|---|---|
| `optimized_similarity_matrix.tsv` | GLT fused similarity matrix |
| `score_matrix.tsv` | Global structural alignment score matrix |
| `local_self_norm_matrix.tsv` | Local normalized similarity matrix |
| `token_jaccard_matrix.tsv` | Token Jaccard similarity matrix |
| `metrics.json` | Clustering evaluation metrics |
| `cluster_eval_report.md` | Clustering evaluation report |

The current result set contains 55 official experimental results:

| Experiment | Count |
|---|---:|
| Main experiment `main` | 5 |
| Ablation experiment `ablation` | 20 |
| Sequence weight sweep `seq-weight` | 30 |
| Total | 55 |

Breakdown:

- Main experiment: 5 datasets x 1 condition
- Ablation experiment: 5 datasets x 4 conditions
- Sequence weight sweep: 5 datasets x 6 conditions

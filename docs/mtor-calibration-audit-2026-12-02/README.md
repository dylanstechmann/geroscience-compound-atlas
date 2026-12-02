# ChEMBL mTOR Probability Calibration Audit (`2026-12-02`)

> **AI-assisted personal hobby and learning diagnostic (`AGENTS.md` item #3).**
> Evaluates probability calibration on the **existing frozen** ChEMBL mTOR
> (`CHEMBL2842`) dataset (`561` compounds, `477` active / `84` inactive at
> `pChEMBL >= 6.0`) and **unmodified** `artifacts/splits.json` scaffold and random
> partitions across seeds `42`, `123`, and `456`. Zero splits, thresholds, model
> hyperparameters, or target families were modified, and **no post-hoc calibrator**
> was fit. This is a computational surrogate diagnostic — **not** a formulary,
> clinical guide, or evidence of biological efficacy or rejuvenation.

## Why Apparent In-Distribution Calibration Fails Externally

On the frozen internal splits, both Logistic Regression (baseline) and
HistGradientBoostingClassifier (contender) look strongly discriminative and
moderately calibrated (`Brier 0.0486–0.1159`, positive Brier Skill Score).
When those exact trained models were evaluated on the `2026-10-04` external
source-document and structure holdout (`2,910` rows across `170` documents and
`194` assays; `2,461` active / `449` inactive; median max training Tanimoto
`~0.26`), discrimination collapsed (`Logistic AUROC 0.5475–0.5544`,
`HGB AUROC 0.4668–0.4775`) and probability error degraded **worse than a
constant training-prevalence baseline** (`Brier 0.1305–0.1314`, negative Brier
Skill Score on every seed and model).

Recomputing equal-width (`10` bins), quantile (`10` bins), ECE, MCE, and
Murphy Brier score decompositions (`Brier_binned = Reliability - Resolution + Uncertainty`)
across both internal splits and the external holdout makes the mechanism concrete:

| Setting | Model | AUROC (mean) | Brier (mean) | ECE EW (mean) | MCE EW (mean) | ECE Quantile (mean) | Murphy Reliability | Murphy Resolution | Uncertainty | BSS (mean) | Inactive w/ p >= 0.80 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Internal Scaffold (frozen) | LogisticRegression | 0.9735 | 0.0486 | 0.0673 | 0.4538 | 0.0476 | 0.0173 | 0.1051 | 0.1358 | 0.6681 | 11.6% |
| Internal Scaffold (frozen) | HistGradientBoosting | 0.9434 | 0.0820 | 0.0948 | 0.6267 | 0.0644 | 0.0245 | 0.0768 | 0.1358 | 0.4426 | 26.9% |
| Internal Random (frozen) | LogisticRegression | 0.8912 | 0.0923 | 0.1023 | 0.5510 | 0.0764 | 0.0260 | 0.0669 | 0.1330 | 0.3061 | 25.9% |
| Internal Random (frozen) | HistGradientBoosting | 0.8766 | 0.1159 | 0.1261 | 0.7176 | 0.1110 | 0.0410 | 0.0574 | 0.1330 | 0.1281 | 40.7% |
| External Holdout 2026-10-04 | LogisticRegression | 0.5508 | 0.1643 | 0.1473 | 0.5245 | 0.1478 | 0.0377 | 0.0047 | 0.1305 | -0.2589 | 60.0% |
| External Holdout 2026-10-04 | HistGradientBoosting | 0.4736 | 0.1787 | 0.1837 | 0.5772 | 0.1840 | 0.0510 | 0.0046 | 0.1305 | -0.3696 | 71.0% |

Key contrast takeaways:

1. **Resolution collapses to near zero externally while reliability error rises:**
   Internal scaffold splits achieve high Murphy resolution (`0.1051`
   baseline / `0.0768` contender) relative to base-rate
   uncertainty (`0.1358`), whereas external holdout resolution drops
   to `0.0047` (Logistic) and `0.0046` (HGB)
   while reliability error rises to `0.0377` (Logistic) and
   `0.0510` (HGB), yielding strictly negative mean Brier Skill Scores
   (`-0.2589` Logistic, `-0.3696` HGB).
2. **Extreme overconfidence on out-of-distribution negatives:** On the `2026-10-04`
   external holdout (`449` inactive measurements across `170` documents),
   Logistic assigns `p >= 0.80` to `60.0%` of external inactives
   (`45.8%` at `p >= 0.90`) and HGB assigns `p >= 0.80` to
   `71.0%` (`66.2%` at `p >= 0.90`),
   reflecting narrow structural coverage (median nearest-training Tanimoto `~0.26`) and
   training-set assay heterogeneity (only `209/600`
   raw records satisfied the stricter direct-human single-protein contract).
3. **Internal frozen-split parity:** Re-evaluated per-seed AUROC, AUPRC, and exact
   Brier scores match frozen `artifacts/metrics.json` across `12/12`
   `(split_type, model, seed)` cells (`all_brier_scores_match=True`,
   `all_auroc_match=True`, `all_auprc_match=True`).

## High-Score False-Positive Audit (Frozen Scaffold Seed 42 Contender)

Even inside the frozen Bemis-Murcko scaffold split (`seed=42`, contender HGB),
inactive compounds near the `1 µM` (`pChEMBL = 6.0`) activity cliff or carrying
morpholino-pyrimidine / kinase-hinge motifs receive extreme probabilities.
In particular, **`CHEMBL575929`** (`true_pchembl = 5.22`,
`margin_below_cutoff = 0.78`,
`nearest_training_tanimoto = 0.8382`) receives
`predicted_prob = 0.9997` despite `true_label = 0`.

| Rank | Molecule ChEMBL ID | Predicted Prob | True pChEMBL | Margin Below 6.0 | Nearest Train Tanimoto |
| ---: | --- | ---: | ---: | ---: | ---: |
| 1 | `CHEMBL575929` | 0.9997 | 5.22 | 0.78 | 0.8382 |
| 2 | `CHEMBL1091854` | 0.9847 | 5.78 | 0.22 | 0.8955 |
| 3 | `CHEMBL407214` | 0.9752 | 5.63 | 0.37 | 0.8916 |
| 4 | `CHEMBL1088790` | 0.9406 | 5.44 | 0.56 | 0.7419 |
| 5 | `CHEMBL98350` | 0.7421 | 5.50 | 0.50 | 0.3448 |
| 6 | `CHEMBL1088831` | 0.6154 | 5.70 | 0.30 | 0.7385 |
| 7 | `CHEMBL591338` | 0.4351 | 5.77 | 0.23 | 0.7671 |
| 8 | `CHEMBL1088832` | 0.4159 | 5.44 | 0.56 | 0.7059 |
| 9 | `CHEMBL188678` | 0.3861 | 5.77 | 0.23 | 0.3077 |
| 10 | `CHEMBL435507` | 0.1109 | 5.32 | 0.68 | 0.3226 |

## Pinned Inputs & Scope Boundaries

- Dataset: `artifacts/benchmark_dataset.parquet` (`561` molecules: `477` active, `84` inactive, `279` Murcko scaffolds; SHA-256 `e9964539139d10253164713ac7bf2ab55f91668dc53fda548bdeb63ff862c650`)
- Frozen splits: `artifacts/splits.json` (SHA-256 `456629fb74f33c45459548362b0198f5a66668204228e7b89598b2cbb93e3652`)
- Frozen baseline metrics: `artifacts/metrics.json` (SHA-256 `ae77ae60aeeddc9dd82e09b0e3972d899e634797fc7e2b40508a1570ee127116`)
- External holdout predictions: `studies/chembl_external_2026-10-04/predictions.csv` (`2910` rows, `170` documents, `194` assays; SHA-256 `fc1ab80ab3395aa6b451c11fb8d8f595e4e5ceec77adb3b9d96a6d9480800003`)
- **Not changed:** `configs/bench.yaml`, `artifacts/splits.json`, `artifacts/metrics.json`, `data/curated/curated_evidence.csv`, `src/atlas/data/citation_audit.json`, and `studies/` remain untouched.
- **Not claimed:** This audit does not calibrate or qualify the frozen classifiers for compound prioritization, nor does it make any clinical, ingestion, or biological efficacy claim.

## Reproduce

```bash
PYTHONPATH=src:.venv/lib/python3.11/site-packages /home/vscode/.local/bin/python3.11 -B \
  -m bench.calibration --out-dir docs/mtor-calibration-audit-2026-12-02
```

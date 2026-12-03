# ChEMBL mTOR Frozen-Validation Recalibration & Tanimoto Abstention Diagnostic (`2026-12-02`)

> **AI-assisted personal hobby and learning diagnostic (`settlement-007`).**
> Fits three monotone post-hoc probability calibrators — **Platt sigmoid**
> (on clipped logits with Platt 1999 smoothing), **1-parameter temperature
> scaling** (`sigmoid(logit(p) / T)`), and **Pool Adjacent Violators (PAV)
> isotonic regression** — strictly on the untouched **`56`-row `val` partition**
> of frozen `artifacts/splits.json` (`561` compounds, seeds `42`, `123`, `456`),
> without ever reading internal `test` or `2026-10-04` external labels during
> fitting. Zero splits, thresholds (`pChEMBL >= 6.0`), model hyperparameters,
> curated CSV rows, or read-only `studies/` files were modified. This is a
> computational surrogate diagnostic — **not** a formulary, medical guide,
> or evidence of compound efficacy.

## Headline Finding: Monotone Recalibration Cannot Rescue Collapsed External Discrimination

Fitting Platt, Temperature, and PAV Isotonic calibrators on the `56`-row
frozen `val` partition and applying them unchanged to both frozen internal
`test` partitions and the `2,910`-row external holdout (`170` documents,
`194` assays, `2,461` active / `449` inactive) exposes the structural
difference between **calibration error (Murphy reliability)** and
**discrimination (AUROC / Murphy resolution)**:

| Setting | Model | Method | AUROC (mean) | Brier (mean) | Log-Loss (mean) | ECE EW (mean) | Murphy Reliability | Murphy Resolution | BSS (mean) | Inactive `p >= 0.80` |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Internal Scaffold (frozen test) | LogisticRegression | uncalibrated | 0.9735 | 0.0486 | 0.1648 | 0.0673 | 0.0173 | 0.1051 | +0.6681 | 11.6% |
| Internal Scaffold (frozen test) | LogisticRegression | platt | 0.9735 | 0.0552 | 0.1878 | 0.0700 | 0.0143 | 0.0943 | +0.6166 | 5.6% |
| Internal Scaffold (frozen test) | LogisticRegression | temperature | 0.9735 | 0.0498 | 0.1650 | 0.0601 | 0.0163 | 0.1018 | +0.6641 | 8.6% |
| Internal Scaffold (frozen test) | LogisticRegression | isotonic | 0.9391 | 0.0537 | 0.6013 | 0.0490 | 0.0081 | 0.0905 | +0.6221 | 8.3% |
| Internal Scaffold (frozen test) | HistGradientBoosting | uncalibrated | 0.9434 | 0.0820 | 0.3285 | 0.0948 | 0.0245 | 0.0768 | +0.4426 | 26.9% |
| Internal Scaffold (frozen test) | HistGradientBoosting | platt | 0.9434 | 0.0719 | 0.2307 | 0.0629 | 0.0175 | 0.0814 | +0.4952 | 15.5% |
| Internal Scaffold (frozen test) | HistGradientBoosting | temperature | 0.9434 | 0.0721 | 0.2461 | 0.0716 | 0.0263 | 0.0894 | +0.5048 | 23.8% |
| Internal Scaffold (frozen test) | HistGradientBoosting | isotonic | 0.8982 | 0.0772 | 0.8155 | 0.0733 | 0.0196 | 0.0776 | +0.4617 | 27.1% |
| Internal Random (frozen test) | LogisticRegression | uncalibrated | 0.8912 | 0.0923 | 0.3414 | 0.1023 | 0.0260 | 0.0669 | +0.3061 | 25.9% |
| Internal Random (frozen test) | LogisticRegression | platt | 0.8912 | 0.0926 | 0.3021 | 0.0867 | 0.0261 | 0.0637 | +0.3037 | 25.9% |
| Internal Random (frozen test) | LogisticRegression | temperature | 0.8912 | 0.0895 | 0.3046 | 0.0898 | 0.0273 | 0.0697 | +0.3266 | 22.2% |
| Internal Random (frozen test) | LogisticRegression | isotonic | 0.8461 | 0.0984 | 1.1522 | 0.0646 | 0.0120 | 0.0452 | +0.2603 | 25.9% |
| Internal Random (frozen test) | HistGradientBoosting | uncalibrated | 0.8765 | 0.1159 | 0.5741 | 0.1261 | 0.0410 | 0.0574 | +0.1281 | 40.7% |
| Internal Random (frozen test) | HistGradientBoosting | platt | 0.8765 | 0.0961 | 0.3122 | 0.1150 | 0.0347 | 0.0709 | +0.2774 | 33.3% |
| Internal Random (frozen test) | HistGradientBoosting | temperature | 0.8765 | 0.0981 | 0.3224 | 0.1064 | 0.0328 | 0.0676 | +0.2621 | 33.3% |
| Internal Random (frozen test) | HistGradientBoosting | isotonic | 0.8295 | 0.1102 | 1.3243 | 0.1045 | 0.0347 | 0.0580 | +0.1710 | 22.2% |
| External Holdout 2026-10-04 | LogisticRegression | uncalibrated | 0.5508 | 0.1643 | 0.6072 | 0.1473 | 0.0377 | 0.0047 | -0.2589 | 60.0% |
| External Holdout 2026-10-04 | LogisticRegression | platt | 0.5508 | 0.1523 | 0.5064 | 0.1257 | 0.0260 | 0.0046 | -0.1674 | 51.2% |
| External Holdout 2026-10-04 | LogisticRegression | temperature | 0.5508 | 0.1638 | 0.6097 | 0.1485 | 0.0372 | 0.0049 | -0.2555 | 55.9% |
| External Holdout 2026-10-04 | LogisticRegression | isotonic | 0.5595 | 0.2024 | 3.2031 | 0.2225 | 0.0755 | 0.0034 | -0.5508 | 60.0% |
| External Holdout 2026-10-04 | HistGradientBoosting | uncalibrated | 0.4736 | 0.1787 | 0.9041 | 0.1837 | 0.0510 | 0.0046 | -0.3696 | 71.0% |
| External Holdout 2026-10-04 | HistGradientBoosting | platt | 0.4736 | 0.1701 | 0.5668 | 0.1763 | 0.0459 | 0.0072 | -0.3038 | 60.1% |
| External Holdout 2026-10-04 | HistGradientBoosting | temperature | 0.4736 | 0.1732 | 0.7429 | 0.1819 | 0.0469 | 0.0058 | -0.3275 | 65.6% |
| External Holdout 2026-10-04 | HistGradientBoosting | isotonic | 0.5090 | 0.1834 | 2.8184 | 0.1737 | 0.0574 | 0.0049 | -0.4054 | 73.3% |

Key quantitative takeaways:

1. **Exact rank-order invariance under strictly monotone maps:** Platt (`a > 0`) and
   Temperature (`T > 0`) leave external AUROC identically unchanged at
   `0.5508` (Logistic) and `0.4736` (HGB).
   Weakly monotone PAV Isotonic creates tied plateaus on the 56-row `val` split and
   cannot lift discrimination (`0.5595` Logistic,
   `0.5090` HGB).
2. **Murphy resolution stays near zero externally (`~0.0046–0.0047` uncalibrated):**
   Across uncalibrated / Platt / Temperature / Isotonic, external resolution remains
   `0.0047` / `0.0046` / `0.0049` / `0.0034` (Logistic) and `0.0046` / `0.0072` / `0.0058` / `0.0049` (HGB),
   against irreducible external uncertainty `0.1305`.
3. **Reliability adjustment vs. positive skill:** Post-hoc probability compression
   moves external reliability error from `0.0377` to `0.0260` (Platt) / `0.0372` (Temperature) / `0.0755` (Isotonic) on Logistic, and from `0.0510` to `0.0459` / `0.0469` / `0.0574` on HGB. Yet because external resolution
   is collapsed, Brier Skill Score remains negative (or near zero at best, never beating
   a trivial prevalence predictor meaningfully): Logistic BSS `-0.2589` -> `-0.1674` (Platt) / `-0.2555` (Temp) / `-0.5508` (Isotonic); HGB BSS `-0.3696` -> `-0.3038` (Platt) / `-0.3275` (Temp) / `-0.4054` (Isotonic).

## Tanimoto Applicability-Domain Abstention Sweep (External Holdout, Uncalibrated)

Sweeping nearest-training Morgan Tanimoto similarity (`similarity_seed_{42,123,456}`)
across `tau in [0.0, 0.25, 0.30, 0.35, 0.40, 0.50, 0.60]` partitions the `2,910`
external holdout rows into a **retained** in-domain slice (`sim >= tau`) and an
**abstained** out-of-domain slice (`sim < tau`). Values below are 3-seed means:

### Logistic Regression (`logistic_seed_{42,123,456}`)

| `tau` | Retained Frac | Abstention Rate | Ret Prev | Ret AUROC | Ret Brier | Ret ECE | Ret BSS | Abst Prev | Abst AUROC | Abst Brier | Abst ECE | Abst BSS |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `0.00` | 100.0% | 0.0% | 0.8457 | 0.5508 | 0.1643 | 0.1473 | -0.2589 | n/a | n/a | n/a | n/a | n/a |
| `0.25` | 56.4% | 43.6% | 0.8430 | 0.5368 | 0.1468 | 0.1205 | -0.1092 | 0.8492 | 0.5784 | 0.1866 | 0.1820 | -0.4575 |
| `0.30` | 37.9% | 62.1% | 0.8488 | 0.5642 | 0.1386 | 0.1034 | -0.0797 | 0.8436 | 0.5470 | 0.1803 | 0.1755 | -0.3659 |
| `0.35` | 27.7% | 72.3% | 0.8820 | 0.5179 | 0.1199 | 0.1007 | -0.1541 | 0.8290 | 0.5357 | 0.1843 | 0.1696 | -0.2996 |
| `0.40` | 19.2% | 80.8% | 0.8891 | 0.4916 | 0.1135 | 0.0993 | -0.1561 | 0.8338 | 0.5382 | 0.1780 | 0.1612 | -0.2837 |
| `0.50` | 11.5% | 88.5% | 0.9172 | 0.3741 | 0.0861 | 0.0869 | -0.1474 | 0.8355 | 0.5433 | 0.1752 | 0.1566 | -0.2747 |
| `0.60` | 4.0% | 96.0% | 0.8995 | 0.3032 | 0.1104 | 0.1090 | -0.2313 | 0.8433 | 0.5520 | 0.1667 | 0.1491 | -0.2609 |

### HistGradientBoosting (`hgb_seed_{42,123,456}`)

| `tau` | Retained Frac | Abstention Rate | Ret Prev | Ret AUROC | Ret Brier | Ret ECE | Ret BSS | Abst Prev | Abst AUROC | Abst Brier | Abst ECE | Abst BSS |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `0.00` | 100.0% | 0.0% | 0.8457 | 0.4736 | 0.1787 | 0.1837 | -0.3696 | n/a | n/a | n/a | n/a | n/a |
| `0.25` | 56.4% | 43.6% | 0.8430 | 0.4797 | 0.1705 | 0.1688 | -0.2885 | 0.8492 | 0.4905 | 0.1893 | 0.2033 | -0.4784 |
| `0.30` | 37.9% | 62.1% | 0.8488 | 0.5284 | 0.1611 | 0.1521 | -0.2574 | 0.8436 | 0.4543 | 0.1890 | 0.2025 | -0.4353 |
| `0.35` | 27.7% | 72.3% | 0.8820 | 0.5309 | 0.1382 | 0.1330 | -0.3471 | 0.8290 | 0.4441 | 0.1949 | 0.2027 | -0.3821 |
| `0.40` | 19.2% | 80.8% | 0.8891 | 0.5532 | 0.1262 | 0.1231 | -0.3069 | 0.8338 | 0.4464 | 0.1912 | 0.1975 | -0.3835 |
| `0.50` | 11.5% | 88.5% | 0.9172 | 0.4699 | 0.0909 | 0.1020 | -0.2162 | 0.8355 | 0.4617 | 0.1903 | 0.1946 | -0.3873 |
| `0.60` | 4.0% | 96.0% | 0.8995 | 0.5035 | 0.1140 | 0.1237 | -0.2751 | 0.8433 | 0.4711 | 0.1814 | 0.1862 | -0.3729 |

## Pinned Frozen Inputs & Scope Boundaries

- Dataset: `artifacts/benchmark_dataset.parquet` (`561` molecules, `477` active / `84` inactive, `279` Murcko scaffolds; SHA-256 `e9964539139d10253164713ac7bf2ab55f91668dc53fda548bdeb63ff862c650`)
- Frozen splits: `artifacts/splits.json` (`56`-row `val` partition used strictly for calibrator fitting; SHA-256 `456629fb74f33c45459548362b0198f5a66668204228e7b89598b2cbb93e3652`)
- Frozen metrics parity: `artifacts/metrics.json` (`12/12` cells match; SHA-256 `ae77ae60aeeddc9dd82e09b0e3972d899e634797fc7e2b40508a1570ee127116`)
- External holdout predictions: `studies/chembl_external_2026-10-04/predictions.csv` (`2910` rows, `170` documents, `194` assays; SHA-256 `fc1ab80ab3395aa6b451c11fb8d8f595e4e5ceec77adb3b9d96a6d9480800003`)
- **Not changed:** `configs/bench.yaml`, `artifacts/splits.json`, `artifacts/metrics.json`, `data/curated/curated_evidence.csv`, `src/atlas/data/citation_audit.json`, `docs/mtor-calibration-audit-2026-12-02/*`, and read-only `studies/` remain completely untouched.
- **Not claimed:** Neither post-hoc recalibration nor Tanimoto abstention qualifies the frozen ChEMBL mTOR classifiers for compound prioritization, wet-lab selection, or biological/clinical claims. A prospective benchmark requires assay qualification, source-aware splits, and an untouched external evaluation cohort.

## Portable Reproduction

From the repository root using the project Python 3.11 virtual environment:

```bash
PYTHONPATH=src .venv/bin/python -B -m bench.recalibration_diagnostic \
  --out-dir docs/mtor-recalibration-abstention-2026-12-02
```

Pure-stdlib unit checks of the recalibration math and CSV abstention sweep
run on bare Python 3.12 with zero third-party packages:

```bash
PYTHONPATH=src python3 -B -m unittest -v tests/test_settlement_007.py
```

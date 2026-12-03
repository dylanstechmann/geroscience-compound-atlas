# Settlement-007 Frozen-Validation mTOR Recalibration, Tanimoto Abstention & Virtual-Cell Intake

> **AI-assisted personal hobby and learning project.** This repository is a public
> evidence atlas plus a frozen ChEMBL mTOR fingerprint benchmark, probability
> calibration and frozen-val recalibration/abstention diagnostics, and constrained
> molecular generator — **not** a formulary, medical recommender, or source of
> cycles, vendors, stacks, or ingestion guidance. All weekly task hours,
> virtual-cell intake fixtures, and `settlement-007` operational mappings are
> synthetic and illustrative. `BG-001..015` remain **UNRESOLVED**, `sustainability`
> remains **`not_assessed`**, `physical_flight_ready` remains **`false`**, and
> `habitability_assessed` remains **`false`**. No clinical, wet-lab protocol,
> therapeutic, habitation, or flight readiness is claimed.

---

## Pinned Artifacts

| File | Schema / Role | Bytes | SHA-256 |
| --- | --- | ---: | --- |
| [`examples/settlement-007/scenario.json`](../examples/settlement-007/scenario.json) | Vendored `settlement-operations-scenario/5` (`14` active repos, `6` retired, stationary-first tie-break, `virtual_cell_tool_hooks`) | `16908` | `c116fd948ed6bd31aa4b4f4145330ab20ae06b77cb656273a021050c145ab475` |
| [`src/atlas/settlement_007_contract.py`](../src/atlas/settlement_007_contract.py) | Vendored pure-stdlib hub contract & validator | `107744` | `90c3245a41067833281c309ffb885be0e30c7be7a5256885f92b5f444c2f511e` |
| [`docs/mtor-recalibration-abstention-2026-12-02/recalibration_abstention_audit.json`](mtor-recalibration-abstention-2026-12-02/recalibration_abstention_audit.json) | `mtor-recalibration-abstention-audit/1` (frozen `56`-row `val` Platt / Temperature / PAV Isotonic + `7`-threshold Tanimoto abstention) | `506996` | `c23b5fef83bed2b5f93e258dfd58f13196184bac65e609ebffa0f0a0f281c8d7` |
| [`docs/mtor-recalibration-abstention-2026-12-02/README.md`](mtor-recalibration-abstention-2026-12-02/README.md) | Human-readable frozen-val recalibration & Tanimoto abstention report | `10816` | `facec5f764d33521847cf64b5a6b173988cb1ba7af46a5a273bb6fb8d811b271` |
| [`examples/settlement-007/virtual-cell-fixtures/tahoe-x1-geroscience-intake.json`](../examples/settlement-007/virtual-cell-fixtures/tahoe-x1-geroscience-intake.json) | `tahoe-x1-request/1` (`Tx1-1B`, `5` curated targets + `CHEMBL575929` FP control + DMSO) | `3379` | `2f8e74cc1009a351c6b9a662304e1a701c2dfa738e65418fe8b259dd795abf15` |
| [`examples/settlement-007/virtual-cell-fixtures/cellgemma-geroscience-intake.json`](../examples/settlement-007/virtual-cell-fixtures/cellgemma-geroscience-intake.json) | `cellgemma-perturbation-request/1` (`google/cellgemma-e4b`, `18`-gene panel) | `1802` | `ebeedf9a66e6246f8ecc38038607552a6ff62db8e824d135ac84372af4b3a6d8` |
| [`examples/settlement-007/virtual-cell-fixtures/omtx-mtor-lula-intake.json`](../examples/settlement-007/virtual-cell-fixtures/omtx-mtor-lula-intake.json) | `omtx-screen-request/1` (`lula-2`, human mTOR FRB fragment `CHEMBL2842`) | `2484` | `34271a238234c378295a3704e825c79d1386096562c3f83bbec5f187843313c6` |
| [`examples/settlement-007/virtual-cell-fixtures/c2s-scale-geroscience-intake.json`](../examples/settlement-007/virtual-cell-fixtures/c2s-scale-geroscience-intake.json) | `c2s-scale-request/1` (`C2S-Scale-Gemma-2-2B`, `16`-gene cell sentence) | `1822` | `ac8cfc1ef68f122420fa1aec7815c088674e60e571bf3530e0d5b9195491d413` |
| [`examples/settlement-007/operations-contribution.json`](../examples/settlement-007/operations-contribution.json) | Canonical `operations-contribution/5` (`medical-research`, `11` pending links, `4` virtual-cell hooks) | `31530` | `90788cfd39e80d395ed5f136f08b704defa166ded2bd43da1dbb47e1daf132ee` |

Protected inputs (`data/curated/curated_evidence.csv`, `src/atlas/data/citation_audit.json`, `configs/*`, `artifacts/*`, `docs/mtor-calibration-audit-2026-12-02/*`, read-only `studies/`, and all `settlement-004..006` artifacts) remain completely untouched.

---

## Frozen-Validation mTOR Recalibration & Tanimoto Abstention (`src/bench/recalibration_diagnostic.py`)

`src/bench/recalibration_diagnostic.py` fits Platt sigmoid (clipped logits with Platt 1999 smoothing), 1-parameter temperature scaling (`sigmoid(logit(p) / T)`), and Pool Adjacent Violators (PAV) isotonic regression **strictly on the untouched `56`-row `val` partition** of frozen `artifacts/splits.json` (`test_or_external_labels_used_in_fit: false`, `12/12` `artifacts/metrics.json` parity preserved). Evaluating on both frozen internal `test` splits and the `2,910`-row `2026-10-04` external holdout confirms two structural boundaries:

| External Holdout (`2,910` rows, 3-seed mean) | AUROC | Brier | Log-Loss | ECE EW | Reliability | Resolution | BSS |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Logistic — uncalibrated | `0.5508` | `0.1643` | `0.6072` | `0.1473` | `0.0377` | `0.0047` | `-0.2589` |
| Logistic — Platt (`val`-fit) | `0.5508` | `0.1523` | `0.5064` | `0.1257` | `0.0260` | `0.0046` | `-0.1674` |
| Logistic — Temperature (`val`-fit) | `0.5508` | `0.1638` | `0.6097` | `0.1485` | `0.0372` | `0.0049` | `-0.2555` |
| Logistic — PAV Isotonic (`val`-fit) | `0.5595` | `0.2024` | `3.2031` | `0.2225` | `0.0755` | `0.0034` | `-0.5508` |
| HGB — uncalibrated | `0.4736` | `0.1787` | `0.9041` | `0.1837` | `0.0510` | `0.0046` | `-0.3696` |
| HGB — Platt (`val`-fit) | `0.4736` | `0.1701` | `0.5668` | `0.1763` | `0.0459` | `0.0072` | `-0.3038` |
| HGB — Temperature (`val`-fit) | `0.4736` | `0.1732` | `0.7429` | `0.1819` | `0.0469` | `0.0058` | `-0.3275` |
| HGB — PAV Isotonic (`val`-fit) | `0.5090` | `0.1834` | `2.8184` | `0.1737` | `0.0574` | `0.0049` | `-0.4054` |

1. **Monotone recalibration adjusts reliability error but cannot recover lost discrimination:** Strictly monotone Platt and Temperature leave external AUROC identically unchanged (`0.5508` Logistic / `0.4736` HGB) while external Murphy resolution remains collapsed near `~0.0046` against uncertainty `0.1305`. Even where Platt compresses probability sharpness and lowers external Brier (`0.1643 -> 0.1523` Logistic, `0.1787 -> 0.1701` HGB), external Brier Skill Score remains strictly negative across every seed, model, and calibrator. On the `56`-row `val` split (`4–16` negatives), PAV isotonic overfits flat steps and degrades external Brier and log-loss.
2. **Tanimoto abstention shrinks coverage without creating positive skill:** Sweeping `similarity_seed_{42,123,456}` across `tau in [0.0, 0.25, 0.30, 0.35, 0.40, 0.50, 0.60]` drops retained coverage from `100.0%` (`tau=0.00`) to `37.9%` (`tau=0.30`), `19.2%` (`tau=0.40`), `11.5%` (`tau=0.50`), and `4.0%` (`tau=0.60`). Although retained raw Brier declines at `tau=0.50` (`0.1643 -> 0.0861` Logistic; `0.1787 -> 0.0909` HGB), that drop reflects rising active prevalence (`0.8457 -> 0.9172`, shrinking base-rate uncertainty) rather than genuine skill: retained BSS stays strictly negative at every threshold (`-0.2589` to `-0.0797` to `-0.2313` Logistic; `-0.3696` to `-0.2162` to `-0.2751` HGB), and retained Logistic AUROC falls to `0.3741` at `tau=0.50` and `0.3032` at `tau=0.60`.

See [`docs/mtor-recalibration-abstention-2026-12-02/README.md`](mtor-recalibration-abstention-2026-12-02/README.md) for the complete `24`-row recalibration matrix and full `7`-threshold retained-vs-abstained Tanimoto tables.

---

## Virtual-Cell Dry-Run Intake Fixtures & `virtual_cell_tool_hooks`

`src/atlas/virtual_cell_intake.py` reads unmodified `data/curated/curated_evidence.csv`, `data/interim/pubchem_cache.json`, `data/interim/chembl_cache.json`, and `docs/mtor-calibration-audit-2026-12-02/calibration_audit.json` read-only to emit four strictly `in_silico_or_synthetic_only` dry-run request fixtures under `examples/settlement-007/virtual-cell-fixtures/`, anchored to real curated atlas targets (`MTOR`/`CHEMBL2842` Rapamycin, `SRC` Dasatinib, `BCL2` Navitoclax, `PRKAA1` Metformin, `EP300` Spermidine) plus the canonical `CHEMBL575929` high-confidence false-positive negative control (`predicted_prob = 0.9997`, `true_pchembl = 5.22`):

| Hook ID | `model_family` | Fixture Schema | `adapter_status` | `evidence_depth_cap` |
| --- | --- | --- | --- | --- |
| `geroscience-compound-atlas:tahoe-x1-intake` | `tahoe-x1` | `tahoe-x1-request/1` | `offline_dry_run_fixture` | `in_silico_or_synthetic_only` |
| `geroscience-compound-atlas:cellgemma-intake` | `cellgemma` | `cellgemma-perturbation-request/1` | `offline_dry_run_fixture` | `in_silico_or_synthetic_only` |
| `geroscience-compound-atlas:omtx-lula-intake` | `omtx` | `omtx-screen-request/1` | `offline_dry_run_fixture` | `in_silico_or_synthetic_only` |
| `geroscience-compound-atlas:c2s-scale-intake` | `c2s-scale` | `c2s-scale-request/1` | `offline_dry_run_fixture` | `in_silico_or_synthetic_only` |

All four hooks enforce `wet_lab_validation_required: true`, `clinical_or_therapeutic_authorized: false`, and `evidence_depth_cap: "in_silico_or_synthetic_only"`. They never write back to `data/curated/curated_evidence.csv` and never elevate or count toward the `11` pending empirical `longevity_links` (`10` at `E3_in_vivo_model`, `epigenetic_alterations` locked at `E1_in_vitro_or_correlative`, `0` `E4_human_or_lifespan`). Live dependencies remain scoped to the `5` active counterparties (`base-editing-evidence`, `bioprinting-workbench`, `habitat-resource-sandbox`, `regen-workbench`, `uniStemCourseSimulators`) with zero `anagen` coupling and zero retired repos.

---

## Portable Verification Commands

From the repository root:

```bash
# Pure-stdlib virtual-cell intake & settlement-007 contribution emission and checks (Python 3.11 / 3.12)
PYTHONPATH=src python3 -B -m atlas.virtual_cell_intake emit
PYTHONPATH=src python3 -B -m atlas.virtual_cell_intake check
PYTHONPATH=src python3 -B -m atlas.settlement_007 emit-settlement-007 \
  --out examples/settlement-007/operations-contribution.json
PYTHONPATH=src python3 -B -m atlas.settlement_007 check

# Vendored contract CLI verification
python3 -B src/atlas/settlement_007_contract.py validate-contribution \
  examples/settlement-007/operations-contribution.json \
  --scenario examples/settlement-007/scenario.json --repo-root .

# Frozen-val recalibration & Tanimoto abstention regeneration (project Python 3.11 venv)
PYTHONPATH=src .venv/bin/python -B -m bench.recalibration_diagnostic \
  --out-dir docs/mtor-recalibration-abstention-2026-12-02

# Pure-stdlib unittest suite (bare Python 3.12) and full pytest suite (Python 3.11 venv)
PYTHONPATH=src python3 -B -m unittest -v tests/test_settlement_006.py tests/test_settlement_007.py
PYTHONPATH=src .venv/bin/python -B -m pytest -q
```

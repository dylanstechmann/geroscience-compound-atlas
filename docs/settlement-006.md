# Settlement-006 Operations, Calibration Audit & Owner-S3 Worksheet

> **AI-assisted personal hobby and learning project.** This repository is a public
> evidence atlas plus a frozen ChEMBL mTOR fingerprint benchmark, probability
> calibration diagnostic, and constrained molecular generator — **not** a formulary,
> medical recommender, or source of cycles, vendors, stacks, or ingestion guidance.
> All weekly task hours and `settlement-006` operational mappings are synthetic and
> illustrative. `BG-001..015` remain **UNRESOLVED**, `sustainability` remains
> **`not_assessed`**, `physical_flight_ready` remains **`false`**, and
> `habitability_assessed` remains **`false`**. The Owner-S3 worksheet carries
> `authorizing: false`, `human_adjudication_required: true`, and
> `agent_self_sign_forbidden: true`. No clinical, wet-lab protocol, therapeutic,
> habitation, or flight readiness is claimed.

---

## Pinned Artifacts

| File | Schema / Role | Bytes | SHA-256 |
| --- | --- | ---: | --- |
| [`examples/settlement-006/scenario.json`](../examples/settlement-006/scenario.json) | Vendored `settlement-operations-scenario/4` (`14` active repos, `6` retired, stationary-first tie-break) | `16069` | `ede4fbba0218b1fc2a05c4cf329e0730f952c81094161a45395d13ed16e92ff8` |
| [`src/atlas/settlement_006_contract.py`](../src/atlas/settlement_006_contract.py) | Vendored pure-stdlib hub contract & worksheet validator | `96957` | `334ecabac318a5b1de02e80c9c0de48862f680bea3ca8269428d02e5cadc6aca` |
| [`docs/mtor-calibration-audit-2026-12-02/calibration_audit.json`](mtor-calibration-audit-2026-12-02/calibration_audit.json) | `mtor-calibration-audit/1` (`10`-bin EW + quantile curves, ECE/MCE, Murphy Brier decomposition, FP audit, external holdout contrast) | `323485` | `056b5d1703550e3d14a2c9e76de2b00ee160270697ca3ad8c0cac902fbbb0ed7` |
| [`docs/mtor-calibration-audit-2026-12-02/README.md`](mtor-calibration-audit-2026-12-02/README.md) | Human-readable mTOR probability calibration report | `6639` | `0e0fe7e62422ebc902308af80500e6564f5f323780394295e31a0bc36cacf1a7` |
| [`docs/hallmark-evidence-dossiers-2026-12-02/FETCH_RECEIPTS.json`](hallmark-evidence-dossiers-2026-12-02/FETCH_RECEIPTS.json) | Live NCBI PubMed E-utilities XML receipts (`42` unique PMIDs + `PMC4076149`) | `54440` | `d2621b9854b400d57ba55255b618766867e6048afed89128eaafe4b87dd8b0ee` |
| [`docs/hallmark-evidence-dossiers-2026-12-02/DOSSIERS.json`](hallmark-evidence-dossiers-2026-12-02/DOSSIERS.json) | `45` primary-source replacement & negative-control entries + `4/4` `needs_reading` verdicts | `69673` | `176ec89ebe16a2190119eabb835c6e8f490ffcb0cb2bf0156f07f966050385b2` |
| [`examples/settlement-006/operations-contribution.json`](../examples/settlement-006/operations-contribution.json) | Canonical `operations-contribution/4` (`medical-research`) | `27843` | `f71622ac5a5efe48501ffdfdb92c71f312e189899b93ce4289101640ba2c5a8d` |
| [`examples/settlement-006/owner-s3-worksheet.json`](../examples/settlement-006/owner-s3-worksheet.json) | Non-authorizing `owner-s3-adjudication-worksheet/1` (`11` pending links) | `93098` | `b108d2d8f0e3f2cb08eb6bea75eebfcaa51245b53ee5b523a00cc8b8603cc525` |

Protected inputs (`data/curated/curated_evidence.csv`, `src/atlas/data/citation_audit.json`, `configs/*`, `artifacts/splits.json`, `artifacts/metrics.json`, read-only `studies/`, and all `settlement-004`/`settlement-005` files) remain completely untouched.

---

## Frozen mTOR Probability Calibration Audit (`AGENTS.md` item #3)

`src/bench/calibration.py` evaluates probability calibration on the exact frozen ChEMBL mTOR (`CHEMBL2842`, `561` molecules) scaffold and random splits (`artifacts/splits.json`, seeds `42`, `123`, `456`) without altering any split, threshold (`pChEMBL >= 6.0`), model hyperparameter, or target family, and without fitting a post-hoc calibrator (`fit_calibrator: false`). Re-evaluated per-seed AUROC, AUPRC, and exact Brier scores match frozen `artifacts/metrics.json` across `12/12` `(split, model, seed)` cells.

Contrasting internal splits against the `2026-10-04` external source-document and structure holdout (`studies/chembl_external_2026-10-04/predictions.csv`: `2,910` rows across `170` documents and `194` assays; `2,461` active / `449` inactive; median nearest-training Tanimoto `~0.26`) shows why apparent in-distribution discrimination does not establish calibrated out-of-distribution generalization:

| Setting | Model | AUROC (mean) | Brier (mean) | ECE EW (mean) | MCE EW (mean) | ECE Quantile (mean) | Murphy Reliability | Murphy Resolution | Uncertainty | BSS (mean) | Inactive w/ `p >= 0.80` |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Internal Scaffold (frozen) | LogisticRegression | `0.9735` | `0.0486` | `0.0673` | `0.4538` | `0.0476` | `0.0173` | `0.1051` | `0.1358` | `+0.6681` | `11.6%` |
| Internal Scaffold (frozen) | HistGradientBoosting | `0.9434` | `0.0820` | `0.0948` | `0.6267` | `0.0644` | `0.0245` | `0.0768` | `0.1358` | `+0.4426` | `26.9%` |
| Internal Random (frozen) | LogisticRegression | `0.8912` | `0.0923` | `0.1023` | `0.5510` | `0.0764` | `0.0260` | `0.0669` | `0.1330` | `+0.3061` | `25.9%` |
| Internal Random (frozen) | HistGradientBoosting | `0.8766` | `0.1159` | `0.1261` | `0.7176` | `0.1110` | `0.0410` | `0.0574` | `0.1330` | `+0.1281` | `40.7%` |
| External Holdout `2026-10-04` | LogisticRegression | `0.5508` | `0.1643` | `0.1473` | `0.5245` | `0.1478` | `0.0377` | `0.0047` | `0.1305` | `-0.2589` | `60.0%` |
| External Holdout `2026-10-04` | HistGradientBoosting | `0.4736` | `0.1787` | `0.1837` | `0.5772` | `0.1840` | `0.0510` | `0.0046` | `0.1305` | `-0.3696` | `71.0%` |

- **External collapse:** Murphy resolution drops ~20-fold (`0.1051 / 0.0768` internally -> `0.0047 / 0.0046` externally) while reliability error climbs to `0.0377 / 0.0510`, yielding strictly worse pooled Brier error than a constant training-prevalence predictor (`0.1305–0.1314`, negative Brier Skill Score on every seed and model).
- **High-score false-positive audit:** Even on the frozen scaffold split (`seed=42`, contender HGB), inactive **`CHEMBL575929`** (`true_pchembl = 5.22`, `0.78` below the `6.0` cliff, nearest training Tanimoto `0.8382`) receives `predicted_prob = 0.9997`, followed by `CHEMBL1091854` (`0.9847`, `pChEMBL = 5.78`), `CHEMBL407214` (`0.9752`, `pChEMBL = 5.63`), and `CHEMBL1088790` (`0.9406`, `pChEMBL = 5.44`). Externally, `60.0%` (Logistic) and `71.0%` (HGB) of all `449` inactive rows receive `p >= 0.80`.
- **Operational takeaway:** The frozen classifiers remain unqualified for compound prioritization, and generated cards remain surrogate computational artifacts. See [`docs/mtor-calibration-audit-2026-12-02/README.md`](mtor-calibration-audit-2026-12-02/README.md) for full tables.

---

## Owner-S3 Adjudication Worksheet (`owner-s3-adjudication-worksheet/1`)

[`examples/settlement-006/owner-s3-worksheet.json`](../examples/settlement-006/owner-s3-worksheet.json) packages all `11` pending empirical hallmark links (`10` at `E3_in_vivo_model` and `epigenetic_alterations` hard-capped at `E1_in_vitro_or_correlative`; `0` `E4_human_or_lifespan` claims; `genomic_instability` has `0` curated rows and is not claimed) for independent human review:

- **Fail-closed anti-rubber-stamp headers:** `authorizing: false`, `human_adjudication_required: true`, `agent_self_sign_forbidden: true`.
- **Blank human-authority fields on every link:** `proposed_owner_decision: null`, `reviewer_identity: null`, `review_date_utc: null`, `full_text_checked: false`.
- **Cryptographic bindings (`receipt_pins`):** Pins `DOSSIERS.json` (`45` entries), `FETCH_RECEIPTS.json` (`42` live PubMed XML receipts + `PMC4076149`), `docs/hallmark-evidence-dossiers-2026-12-02/README.md`, unmodified `data/curated/curated_evidence.csv`, unmodified `src/atlas/data/citation_audit.json`, and (on the two mTOR-linked hallmarks `deregulated_nutrient_sensing` and `disabled_macroautophagy`) `docs/mtor-calibration-audit-2026-12-02/calibration_audit.json` and `README.md` by exact repo-relative path, SHA-256, and byte size.
- **`4/4` `needs_reading` verdicts carried into the worksheet:** line `37` (`PMID:24360282` / `PMC4076149`, `partially_substantiated_biochemical_only` — biochemical OXPHOS restored without muscle-strength gain), line `46` (`PMID:15545992`, `does_not_substantiate`), line `49` (`PMID:19149749`, `does_not_substantiate`), and line `57` (`PMID:14501183`, `does_not_substantiate`; Epitalon rows `57–58` stay at `E0`).

Live dependencies stay strictly scoped to the `5` active counterparties (`base-editing-evidence`, `bioprinting-workbench`, `habitat-resource-sandbox`, `regen-workbench`, `uniStemCourseSimulators`) with zero coupling to `anagen` and zero retired repos.

---

## Virtual-Cell Foundation Models (`regen-workbench` Alignment — Strictly `in_silico_or_synthetic_only`)

The sibling `regen-workbench` workspace tracks emerging virtual-cell and perturbation foundation models — specifically **`CellGemma`**, **`Tahoe-x1`**, **`Arc State` (`ST`/`SE`)**, **`Arc Stack`**, and **`C2S-Scale`**. In the context of `geroscience-compound-atlas`, these models are documented strictly as future **`in_silico_or_synthetic_only`** hypothesis-generation and perturbation-triage tools that remain permanently subordinate to curated wet-lab/clinical evidence and out-of-distribution probability calibration:

| Model Family | Prospective In-Silico Role | Strict Boundary in `geroscience-compound-atlas` |
| --- | --- | --- |
| **`CellGemma`** | Single-cell / perturbation representation and natural-language biological question framing | `in_silico_or_synthetic_only`; text or embedding outputs never substitute for primary PubMed full-text verification or curated evidence grades |
| **`Tahoe-x1`** | Large-scale small-molecule single-cell perturbation response modeling across cell lines | `in_silico_or_synthetic_only`; cell-line transcriptional perturbation profiles do not establish target engagement (`E2`), in-vivo physiology (`E3`), or human lifespan outcomes (`E4`) |
| **`Arc State` (`ST`/`SE`)** | State-transition (`ST`) and state-embedding (`SE`) prediction under chemical or genetic perturbations | `in_silico_or_synthetic_only`; predicted state shifts must undergo prospective external-document/cell-context calibration checks before any ranking use, mirroring the `2026-10-04` mTOR holdout lesson |
| **`Arc Stack`** | Composable multi-context virtual-cell perturbation stack | `in_silico_or_synthetic_only`; synthetic counterfactual trajectories remain hypothesis artifacts, never evidence of rejuvenation or safety |
| **`C2S-Scale`** | Cell-to-sentence language-model scaling for single-cell expression and perturbation generation | `in_silico_or_synthetic_only`; generated cell-state narratives require wet-lab replication and calibrated uncertainty checks and cannot elevate any atlas hallmark grade |

**Governance rule:** None of these foundation models may promote a compound or hallmark above `in_silico_or_synthetic_only` in `operations-contribution/4` or `owner-s3-adjudication-worksheet/1`. As demonstrated by the `2026-10-04` mTOR external holdout failure and the `2026-12-02` calibration audit above, strong internal fit never guarantees out-of-distribution calibration or biological efficacy.

---

## Verification Commands

```bash
# Pure-stdlib emission & byte-exact check (Python 3.11 and bare Python 3.12)
PYTHONPATH=src python3 -B -m atlas.settlement_006 emit-settlement-006 \
  --out examples/settlement-006/operations-contribution.json
PYTHONPATH=src python3 -B -m atlas.settlement_006 export-s3-worksheet \
  --out examples/settlement-006/owner-s3-worksheet.json
PYTHONPATH=src python3 -B -m atlas.settlement_006 check

# Vendored contract CLI verification
python3 -B src/atlas/settlement_006_contract.py validate-contribution \
  examples/settlement-006/operations-contribution.json \
  --scenario examples/settlement-006/scenario.json --repo-root .
python3 -B src/atlas/settlement_006_contract.py validate-worksheet \
  examples/settlement-006/owner-s3-worksheet.json --repo-root .

# Pure-stdlib unit tests (Python 3.12) and full pytest suite (Python 3.11)
python3 -B -m unittest -v tests/test_settlement_005.py tests/test_settlement_006.py
PYTHONPATH=src:.venv/lib/python3.11/site-packages /home/vscode/.local/bin/python3.11 -B -m pytest -q
```

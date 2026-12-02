# Settlement-005 Operations & Longevity Contribution

> **AI-assisted personal hobby and learning project.** This repository is a public
> evidence atlas plus a frozen ChEMBL mTOR fingerprint benchmark and constrained
> molecular generator — **not** a formulary, medical recommender, or source of
> doses, cycles, vendors, stacks, or ingestion guidance. All weekly task hours and
> `settlement-005` operational mappings are synthetic and illustrative.
> `BG-001..015` remain **UNRESOLVED**, `sustainability` remains **`not_assessed`**,
> `physical_flight_ready` remains **`false`**, and `habitability_assessed` remains
> **`false`**. No clinical, wet-lab protocol, therapeutic, habitation, or flight
> readiness is claimed.

---

## Pinned Artifacts

| File | Schema / Role | Bytes | SHA-256 |
| --- | --- | ---: | --- |
| [`examples/settlement-005/scenario.json`](../examples/settlement-005/scenario.json) | Vendored `settlement-operations-scenario/3` (`14` active repos, `6` retired) | `15581` | `0be359efe13d7fd471f9e825d8a384507638dda0080895e984ff94ad61611217` |
| [`src/atlas/settlement_005_contract.py`](../src/atlas/settlement_005_contract.py) | Vendored pure-stdlib hub contract & validator | `66976` | `e7835fac2ac0c7d4af753f0c92c229546ca0ee2c5e6a015a1b4ac8db3dfd5607` |
| [`docs/hallmark-evidence-dossiers-2026-12-02/FETCH_RECEIPTS.json`](hallmark-evidence-dossiers-2026-12-02/FETCH_RECEIPTS.json) | Live NCBI PubMed E-utilities XML receipts (`42` unique PMIDs + `PMC4076149`) | `54440` | `d2621b9854b400d57ba55255b618766867e6048afed89128eaafe4b87dd8b0ee` |
| [`docs/hallmark-evidence-dossiers-2026-12-02/DOSSIERS.json`](hallmark-evidence-dossiers-2026-12-02/DOSSIERS.json) | `45` primary-source replacement & negative-control entries + `4` `needs_reading` verdicts | `69673` | `176ec89ebe16a2190119eabb835c6e8f490ffcb0cb2bf0156f07f966050385b2` |
| [`examples/settlement-005/operations-contribution.json`](../examples/settlement-005/operations-contribution.json) | Canonical `operations-contribution/3` (`medical-research`) | `25895` | `ff7fffdbfee95eba49ccc9780173da92cbd2832d1285e01253d53954ad5d48e8` |

The emitter (`src/atlas/settlement_005.py`) uses only the Python standard library
(verified on Python 3.11 and bare system Python 3.12). On every emit and check it
cross-verifies unmodified `data/curated/curated_evidence.csv` (LF SHA-256
`1dbdc80c47d138bbc41b89872346dbdb7961ecc4f41fb54d7352e0118c6fecad`), unmodified
`src/atlas/data/citation_audit.json` (SHA-256
`75ce0e1d440a2b099425e81aa603f52f37747296a2ad79394912dfd5c6b1c5b3`),
`FETCH_RECEIPTS.json`, and `DOSSIERS.json`.

---

## Operations Tasks & Live Dependencies (`zone_id: "medical-research"`, `capabilities: []`)

All three tasks apply across the **7 crewed research sites** (`deep-space-ship`,
`earth-subsurface`, `earth-underwater`, `mars-subsurface`, `moon-subsurface`,
`orbital-station`, `sky-island`), totaling **6.5 h/wk per site** (`4.5` h/wk
`S0_software_only` + `2` h/wk `S3_crew_judgement_only`), all `declared_assumption`:

| Task ID | Skill | Safety Class | h/wk | Source Ref | Hallmarks |
| --- | --- | --- | ---: | --- | --- |
| `geroscience-compound-atlas:evidence-edge-citation-audit-verification` | `data_review_evidence` | `S0_software_only` | `2.5` | `src/atlas/data/citation_audit.json` | All 11 curated scenario hallmarks |
| `geroscience-compound-atlas:frozen-mtor-benchmark-regression-audit` | `data_review_evidence` | `S0_software_only` | `2` | `REPORT.md` | `deregulated_nutrient_sensing`, `disabled_macroautophagy` |
| `geroscience-compound-atlas:human-evidence-grade-claim-adjudication` | `data_review_evidence` | `S3_crew_judgement_only` | `2` | `docs/hallmark-evidence-dossiers-2026-12-02/DOSSIERS.json` | All 11 curated scenario hallmarks |

**Live dependency cleanup (`settlement-004` -> `settlement-005`):**
- **Removed (retired in `scenario.retired_repos`):** `regen-benchmark-kit`, `senescence-module-score`, `senolytic-likeness-screen`.
- **Active dependencies only:** `base-editing-evidence`, `bioprinting-workbench`, `habitat-resource-sandbox`, `regen-workbench`, `uniStemCourseSimulators` (no coupling to `anagen`).

---

## Honest Hallmark -> `evidence_depth` Mapping (`owner_review_status: "pending"`)

For each of the 11 atlas hallmarks, `evidence_depth` is derived deterministically
from the union of title-screened `data/curated/curated_evidence.csv` rows and
verified `docs/hallmark-evidence-dossiers-2026-12-02/DOSSIERS.json` entries:
- **Global cap:** strictly `<= E3_in_vivo_model` (`0` `E4_human_or_lifespan` claims while active display withholds E4 and no human clinical longevity outcome exists).
- **Epigenetic cap:** `epigenetic_alterations` is strictly hard-capped at `E1_in_vitro_or_correlative` (DNA methylation clocks are correlative molecular estimators and do not establish functional rejuvenation).
- **Display disclosure:** `data/curated/curated_evidence.csv` is untouched; all 57 active displayed atlas grades remain withheld at `E0` pending human full-text source-to-claim review, and every `longevity_link` carries `owner_review_status: "pending"`.

| Scenario Hallmark | `settlement-004` Depth | `settlement-005` Depth | `owner_review_status` | Verified Dossier PMIDs | Key Boundary / Change |
| --- | --- | --- | --- | --- | --- |
| `altered_intercellular_communication` | `E0_hypothesis_or_slogan` | `E3_in_vivo_model` | `pending` | `18183025`, `26147250`, `31474573` | Replaces broken L10/L25; flags dasatinib kinome promiscuity; keeps BPC-157 L56 at `E0` |
| `cellular_senescence` | `E3_in_vivo_model` | `E3_in_vivo_model` | `pending` | `18451170`, `25754370`, `26147250`, `26657143`, `29988130` | Replaces 6 broken rows (D+Q, rapamycin SASP, navitoclax) with thrombocytopenia/toxicity limits |
| `chronic_inflammation` | `E3_in_vivo_model` | `E3_in_vivo_model` | `pending` | `10477620`, `23521863`, `26809497`, `29988130`, `32402267` | Resolves L49 (`PMID:19149749` general review -> `PMID:10477620` in vitro + PAINS limit); replaces L8/L21/L28 |
| `deregulated_nutrient_sensing` | `E3_in_vivo_model` | `E3_in_vivo_model` | `pending` | `16873688`, `25526088`, `26119340`, `28068222` | Resolves L46 (`PMID:15545992` comment -> `PMID:16873688`); replaces L26/L36/L52; 4 historical ITP E4 rows remain withheld & capped at `E3` |
| `disabled_macroautophagy` | `E3_in_vivo_model` | `E3_in_vivo_model` | `pending` | `15146184`, `21258367`, `21980451`, `32402267`, `33634751` | Replaces L3/L20; adds Majumder 2011 late-stage failure boundary + Klionsky 2021 flux-assay guidelines (bafilomycin A1) |
| `dysbiosis` | `E3_in_vivo_model` | `E3_in_vivo_model` | `pending` | `28826469`, `31332389`, `33619379` | Diversifies single-edge acarbose row 42 with killifish FMT, progeria mouse FMT, and human cohort (`E1`) plus diet/cohousing caveats |
| `epigenetic_alterations` | `E0_hypothesis_or_slogan` | `E1_in_vitro_or_correlative` | `pending` | `24025773`, `31496122`, `31767039`, `37034474`, `38243142` | **Strictly capped at `E1_in_vitro_or_correlative`**: clock confounding, DamAge/AdaptAge, TRIIM n=9 non-identifiability, OSKM teratomas |
| `loss_of_proteostasis` | `E0_hypothesis_or_slogan` | `E3_in_vivo_model` | `pending` | `15146184`, `20376313`, `31474573`, `33317695` | **Priority 1 gap closed**: spermidine eIF5A/TFEB + rapamycin proteinopathy clearance; `curated_evidence.csv` L5/L24 stay `E0` |
| `mitochondrial_dysfunction` | `E3_in_vivo_model` | `E3_in_vivo_model` | `pending` | `18285556`, `24360282`, `32694802` | Resolves L37 (`PMC4076149`: biochemical OXPHOS restored, **no muscle-strength gain**); replaces L45 (urolithin A `E2` biomarker trial) & L47 |
| `stem_cell_exhaustion` | `E3_in_vivo_model` | `E3_in_vivo_model` | `pending` | `19934433`, `26657143` | Replaces broken L6 (rapamycin HSCs) and L32 (ABT263 HSCs with thrombocytopenia limit) |
| `telomere_attrition` | `E0_hypothesis_or_slogan` | `E3_in_vivo_model` | `pending` | `11387197`, `12034875`, `12937682`, `22585399`, `25409313`, `29335378` | **Priority 1 gap closed** via murine AAV9-mTERT (`22585399`) + oncogenesis negative controls + TRF/Flow-FISH/qPCR assay limits; L57 (`14501183`) rejected as SHR mouse study; Epitalon rows 57-58 stay `E0` |

`genomic_instability` has **0** curated rows in this repository and is not claimed.

---

## Verification Commands

```bash
# Pure-stdlib emission & byte-exact check (works on Python 3.11 and bare Python 3.12)
python3 -B src/atlas/settlement_005.py emit-settlement-005 \
  --out examples/settlement-005/operations-contribution.json
PYTHONPATH=src python3 -B -m atlas.settlement_005 check

# Vendored contract validation with repo_root source_ref check
python3 -B src/atlas/settlement_005_contract.py validate-contribution \
  examples/settlement-005/operations-contribution.json \
  --scenario examples/settlement-005/scenario.json \
  --repo-root .

# Pure-stdlib unit tests (settlement-004 + settlement-005)
python3 -B -m unittest -v tests/test_settlement_004.py tests/test_settlement_005.py

# Full repository test suite (Python 3.11 environment)
PYTHONPATH=src:.venv/lib/python3.11/site-packages /home/vscode/.local/bin/python3.11 -B -m pytest -q
```

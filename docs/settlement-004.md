# Settlement-004 Operations & Longevity Contribution

> **AI-assisted personal hobby and learning project.** This repository is a public
> evidence atlas plus a frozen ChEMBL mTOR fingerprint benchmark and constrained
> molecular generator — **not** a formulary, supplement/peptide/SARM/hormone
> recommender, or dosing, cycle, vendor, or stacking guide. All weekly task hours
> and `settlement-004` operational mappings are synthetic and illustrative.
> `BG-001..015` remain **UNRESOLVED**, `sustainability` remains **`not_assessed`**,
> `physical_flight_ready` remains **`false`**, and `habitability_assessed` remains
> **`false`**. No clinical, wet-lab protocol, therapeutic, aging-reversal,
> habitation, or flight readiness is claimed.

---

## Pinned Artifacts

| File | Schema / Role | Bytes | SHA-256 |
| --- | --- | ---: | --- |
| [`examples/settlement-004/scenario.json`](../examples/settlement-004/scenario.json) | Vendored `settlement-operations-scenario/2` | `12094` | `a6294aebab8d506ac3039c3cfb3256060952581cf8ce54d9908264246b12846b` |
| [`src/atlas/settlement_004_contract.py`](../src/atlas/settlement_004_contract.py) | Vendored pure-stdlib hub contract & validator | `47100` | `79caca0e4e5c874382bf08ba822a8ce6b73cd934e2cd99ef1244705afa416a47` |
| [`examples/settlement-004/operations-contribution.json`](../examples/settlement-004/operations-contribution.json) | Canonical `operations-contribution/2` (`medical-research`) | `19162` | `e2b79f75d7e30cc2957db683ac577539276295a9bb07de46c369611e49e7b2d7` |

The emitter (`src/atlas/settlement_004.py`) uses only the Python standard library
(tested on both Python 3.11 and system Python 3.12) and cross-verifies
`data/curated/curated_evidence.csv` against the pinned SHA-256 and 57-row record
manifest in `src/atlas/data/citation_audit.json` on every emit and check.

---

## Operations Tasks (`zone_id: "medical-research"`, `capabilities: []`)

All three tasks apply across the **7 crewed research sites** (`deep-space-ship`,
`earth-subsurface`, `earth-underwater`, `mars-subsurface`, `moon-subsurface`,
`orbital-station`, `sky-island`), totaling **6.5 h/wk per site** (`4.5` h/wk
`S0_software_only` + `2` h/wk `S3_crew_judgement_only`), all `declared_assumption`:

| Task ID | Skill | Safety Class | h/wk | Source Ref | Hallmarks |
| --- | --- | --- | ---: | --- | --- |
| `geroscience-compound-atlas:evidence-edge-citation-audit-verification` | `data_review_evidence` | `S0_software_only` | `2.5` | `src/atlas/data/citation_audit.json` | All 11 curated scenario hallmarks |
| `geroscience-compound-atlas:frozen-mtor-benchmark-regression-audit` | `data_review_evidence` | `S0_software_only` | `2` | `REPORT.md` | `deregulated_nutrient_sensing`, `disabled_macroautophagy` |
| `geroscience-compound-atlas:human-evidence-grade-claim-adjudication` | `data_review_evidence` | `S3_crew_judgement_only` | `2` | `REPORT.md` | All 11 curated scenario hallmarks |

---

## Honest Hallmark → `evidence_depth` Mapping (`approach: "pharmacological"`, `evidence_level: "literature_evidence_only"`)

### Accounting Reconciliation (`REPORT.md` → Quarantine → 2026-10-07 Citation Audit)

1. **Archived table vs. active CSV:** The initial Phase 0–4 `REPORT.md` table
   summarized the pre-quarantine atlas (62 pre-repair CSV rows). On 2026-10-03,
   5 invalid rows were quarantined, leaving **57 active rows** in
   `data/curated/curated_evidence.csv`: **55 rows** across 11 of the 12
   López-Otín et al. (2023) hallmarks in `scenario.json` (`0` rows for
   `genomic_instability`) plus **2 rows** in the atlas-specific `ecm_fibrosis`
   slug outside the 12-hallmark scenario vocabulary.
2. **Citation identifier audit & E0 display withholding (2026-10-07 / 2026-10-09):**
   Across all 57 active rows in `src/atlas/data/citation_audit.json`, **18 rows**
   resolved at title level (`15 on_topic`, `3 on_topic_label_differs`), **37 rows**
   failed or require paper reading (`28 title_unrelated`, `3 not_found`,
   `2 chembl_not_found`, `4 needs_reading`), and **2 rows** had `no_identifier`
   (gray-market vendor copy). Under `src/atlas/evidence_review.py`, **all 57
   currently displayed atlas grades are withheld at E0** pending human full-text
   source-to-claim review, and the 4 historical mouse ITP `E4` rows do not pass
   the active dashboard E4 filter.
3. **Deterministic `evidence_depth` rule:**
   - **0 title-screened (`on_topic` / `on_topic_label_differs`) rows →
     `E0_hypothesis_or_slogan`.** A hallmark whose citations are absent, HTTP 404,
     unrelated to the subject, unread, or gray-market copy is never promoted above
     `E0_hypothesis_or_slogan`.
   - **≥ 1 title-screened row → highest `curator_grade` among title-screened rows,
     capped at `E3_in_vivo_model`.** No hallmark is promoted to
     `E4_human_or_lifespan` while active E4 display is withheld pending human
     full-text review and no human clinical longevity outcome is established.

| Scenario Hallmark | Atlas Slug | Active Rows (Archived Table) | Historical Curator Grades | 2026-10-07 Citation Audit | `evidence_depth` | Key Caveat |
| --- | --- | --- | --- | --- | --- | --- |
| `deregulated_nutrient_sensing` | `nutrient_sensing` | `12` (`16`) | `4x E4, 5x E3, 1x E2, 2x E1` | `4 on_topic, 3 on_topic_label_differs, 1 needs_reading, 4 title_unrelated` | `E3_in_vivo_model` | 4 historical mouse ITP E4 rows withheld from active E4 preset; frozen mTOR classifiers failed 2026-10-04 external validation |
| `mitochondrial_dysfunction` | `mitochondrial_dysfunction` | `9` (`9`) | `4x E3, 4x E2, 1x E1` | `4 on_topic, 1 needs_reading, 2 title_unrelated, 1 not_found, 1 chembl_not_found` | `E3_in_vivo_model` | 3 title-screened curator-E3 rows + 2026-10-09 primary-source SS-31/MOTS-c/SLU-PP-915 audits; no oral efficacy claimed |
| `disabled_macroautophagy` | `autophagy` | `7` (`8`) | `4x E3, 2x E2, 1x E1` | `2 on_topic, 4 title_unrelated, 1 not_found` | `E3_in_vivo_model` | 2/7 title-screened curator-E3 (spermidine, urolithin A); 5/7 fail identifier audit |
| `cellular_senescence` | `cellular_senescence` | `9` (`10`) | `4x E3, 5x E2` | `1 on_topic, 8 title_unrelated` | `E3_in_vivo_model` | Only 1/9 title-screened (`on_topic`: fisetin); 8/9 (including D+Q) have unrelated titles |
| `chronic_inflammation` | `chronic_inflammation` | `6` (`8`) | `4x E3, 2x E2` | `1 on_topic, 1 needs_reading, 4 title_unrelated` | `E3_in_vivo_model` | 2 earlier rows quarantined; only 1/6 title-screened (`on_topic`: fisetin; SASP detail not in title) |
| `stem_cell_exhaustion` | `stem_cell_exhaustion` | `3` (`4`) | `3x E3` | `1 on_topic, 2 title_unrelated` | `E3_in_vivo_model` | 1 earlier row quarantined; only 1/3 title-screened (`on_topic`: nicotinamide riboside) |
| `dysbiosis` | `dysbiosis` | `1` (`1`) | `1x E3` | `1 on_topic` | `E3_in_vivo_model` | **Single-edge thin coverage**: 1 acarbose mouse diet-specific row only |
| `altered_intercellular_communication` | `intercellular_communication` | `3` (`3`) | `1x E2, 1x E1, 1x E0` | `1 title_unrelated, 1 chembl_not_found, 1 no_identifier` | `E0_hypothesis_or_slogan` | **0/3 title-screened**: unrelated PMID, HTTP 404 ChEMBL ID, and BPC-157 vendor copy |
| `loss_of_proteostasis` | `proteostasis` | `2` (`2`) | `1x E3, 1x E2` | `1 title_unrelated, 1 not_found` | `E0_hypothesis_or_slogan` | **0/2 title-screened**: 1 PMID not found, 1 unrelated (*C. elegans* RNA-seq) |
| `telomere_attrition` | `telomere_attrition` | `2` (`2`) | `1x E1, 1x E0` | `1 needs_reading, 1 no_identifier` | `E0_hypothesis_or_slogan` | **Slogan-dominated (0/2 `on_topic`)**: Epitalon mouse study (`needs_reading`) + gray-market copy |
| `epigenetic_alterations` | `epigenetic_alteration` | `1` (`1`) | `1x E1` | `1 title_unrelated` | `E0_hypothesis_or_slogan` | **0/1 title-screened**: single correlative PBMC clock row with unrelated PMID; clocks are not rejuvenation |

`genomic_instability` has **0** curated rows in this repository and is not claimed.

---

## Verification Commands

```bash
# Pure-stdlib emission & byte-exact check (works on Python 3.11 and system Python 3.12)
python3 -B src/atlas/settlement_004.py emit-settlement-004 \
  --out examples/settlement-004/operations-contribution.json
python3 -B src/atlas/settlement_004.py check

# Vendored contract validation with repo_root source_ref check
python3 -B src/atlas/settlement_004_contract.py validate-contribution \
  examples/settlement-004/operations-contribution.json \
  --scenario examples/settlement-004/scenario.json \
  --repo-root .

# Pure-stdlib unit tests (system python3)
python3 -B -m unittest -v tests/test_settlement_004.py

# Full repository test suite (Python 3.11 environment)
PYTHONPATH=src:.venv/lib/python3.11/site-packages /home/vscode/.local/bin/python3.11 -B -m pytest -q
```

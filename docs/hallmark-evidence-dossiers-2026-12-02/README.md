# Hallmark Primary-Source Evidence Dossiers (2026-12-02)

> **Personal hobby and learning project, developed with substantial assistance from AI coding tools.**
> This study is an additive primary-source citation and negative-control dossier for `geroscience-compound-atlas` (`settlement-005`). It is **not** a formulary, medical recommender, or source of doses, cycles, vendors, stacks, or ingestion guidance. All `DOSSIERS.json` entries carry `owner_review_status: "pending"` and `e4_claim_allowed: false`. Neither `data/curated/curated_evidence.csv` nor `src/atlas/data/citation_audit.json` was modified, and all 57 currently displayed atlas grades remain withheld at `E0` pending human full-text review.

---

## Scope and Pinned Receipts

| File | Role | Bytes | SHA-256 |
| --- | --- | ---: | --- |
| [`FETCH_RECEIPTS.json`](FETCH_RECEIPTS.json) | Live NCBI PubMed E-utilities XML receipts (`42` unique PMIDs, HTTP `200`, rate-limited `<= 2 req/s`) + `PMC4076149` full-text check | `54440` | `d2621b9854b400d57ba55255b618766867e6048afed89128eaafe4b87dd8b0ee` |
| [`DOSSIERS.json`](DOSSIERS.json) | `45` structured primary-source replacement, methodology, and negative-control entries across all `11` atlas hallmarks + `4` `needs_reading` resolutions | `69673` | `176ec89ebe16a2190119eabb835c6e8f490ffcb0cb2bf0156f07f966050385b2` |

Pinned unchanged inputs cross-verified by `src/atlas/settlement_005.py`:
- `data/curated/curated_evidence.csv` (`57` active rows, LF SHA-256 `1dbdc80c47d138bbc41b89872346dbdb7961ecc4f41fb54d7352e0118c6fecad`)
- `src/atlas/data/citation_audit.json` (`2026-10-07` title-level screen, SHA-256 `75ce0e1d440a2b099425e81aa603f52f37747296a2ad79394912dfd5c6b1c5b3`, `claim_support_status: "unreviewed"`)

---

## Resolution of All 4 `needs_reading` Rows (`citation_audit.json`)

Every `needs_reading` row from the 2026-10-07 title screen was fetched live from PubMed (`efetch.fcgi`, plus `PMC4076149` for row 37). All 4 rows remain untouched and withheld at `E0` in `curated_evidence.csv` pending owner review.

| CSV Line | Compound | Hallmark | Cited PMID | Retrieved Source | Verdict | Key Finding & Replacement |
| ---: | --- | --- | --- | --- | --- | --- |
| 37 | Nicotinamide mononucleotide | `mitochondrial_dysfunction` | `PMID:24360282` | Gomes et al. (2013 *Cell*, `doi:10.1016/j.cell.2013.11.037`, `PMC4076149`) | `partially_substantiated_biochemical_only` | Abstract reports NAD+ decline causing pseudohypoxia/OXPHOS loss restored in old mice via SIRT1; `PMC4076149` confirms 1-week intraperitoneal NMN restored gastrocnemius OXPHOS/ATP markers in 22-month-old mice, **while explicitly observing no improvement in muscle strength (data not shown)** and running no lifespan test. |
| 46 | Berberine | `deregulated_nutrient_sensing` (`nutrient_sensing`) | `PMID:15545992` | Shuldiner & McLenithan (2004 *J Clin Invest*, `doi:10.1172/JCI23586`, Comment) | `does_not_substantiate` | General commentary on PGC-1alpha/beta and the Randle cycle in type 2 diabetes; **zero mention of berberine or db/db mice**. Replaced in `DOSSIERS.json` by Lee et al. (2006 *Diabetes*, `PMID:16873688`). |
| 49 | Curcumin | `chronic_inflammation` | `PMID:19149749` | Khansari et al. (2009 *Recent Pat Inflamm Allergy Drug Discov*, `doi:10.2174/187221309787158371`, Review) | `does_not_substantiate` | General review of chronic inflammation, free radicals, and antioxidant patents; **zero mention of curcumin, IKK, or NF-kB p65**. Replaced in `DOSSIERS.json` by Jobin et al. (1999 *J Immunol*, `PMID:10477620`, in vitro cell-line assay with PAINS and poor-bioavailability caveats). |
| 57 | Epitalon | `telomere_attrition` | `PMID:14501183` | Anisimov et al. (2003 *Biogerontology*, `doi:10.1023/a:1025114230714`) | `does_not_substantiate` | Female SHR mouse injection study (no change in mean lifespan; reported shifts in last-10%/maximum survival and leukemia incidence) with **zero mention of telomerase, telomere elongation, or cultured human fibroblasts**. Does not substantiate row 57's human-fibroblast claim; intended single-group in vitro paper (`PMID:12937682`) is logged strictly at `E0` pending independent replication. |

---

## Primary-Source Dossiers and Negative Controls Across All 11 Atlas Hallmarks

No entry is graded `E4_human_or_lifespan` (`e4_claim_allowed: false` everywhere). `epigenetic_alterations` is strictly capped at `E1_in_vitro_or_correlative` because **epigenetic clocks are correlative estimators and do not establish functional rejuvenation**. `genomic_instability` has `0` curated rows in this repository and is not claimed.

| Scenario Hallmark | Dossier PMIDs (Role & Candidate Depth) | Priority Gap / Boundary Addressed |
| --- | --- | --- |
| `telomere_attrition` | `22585399` (`E3`, Bernardes de Jesus 2012 AAV9-mTERT mouse gene therapy); `12034875` & `11387197` (`E0`, Artandi 2002 & Gonzalez-Suarez 2001 constitutive-mTERT oncogenesis negative controls); `25409313` & `29335378` (`E1`, Gutierrez-Rodrigues 2014 & Lai 2018 TRF/Flow-FISH/qPCR assay-denominator limits); `12937682` (`E0`, Khavinson 2003 provenance cross-ref) | Closes Priority 1 `E0` gap via murine AAV9-mTERT gene therapy while explicitly keeping `curated_evidence.csv` Epitalon rows 57–58 at `E0` and surfacing constitutive-TERT oncogenesis and qPCR-vs-TRF variance limits. |
| `loss_of_proteostasis` | `31474573` (`E3`, Zhang 2019 spermidine eIF5A/TFEB in aged mice); `33317695` (`E2`, Alsaleh 2020 aged human T-cell eIF5A/TFEB); `15146184` (`E3`, Ravikumar 2004 rapamycin/CCI-779 polyglutamine clearance); `20376313` (`E3`, Spilman 2010 rapamycin PDAPP Abeta42 reduction) | Closes Priority 1 `E0` gap replacing broken rows 5 (`not_found`) and 24 (`title_unrelated`); `curated_evidence.csv` stays unmodified at `E0` pending owner review. |
| `epigenetic_alterations` | `31767039` (`E1`, Bell 2019 clock challenges); `37034474` (`E1`, Kabacik 2022 decoupling from senescence/telomeres/genomic instability); `38243142` (`E1`, Ying 2024 DamAge/AdaptAge causality limits); `31496122` (`E1`, Fahy 2019 uncontrolled n=9 multi-drug confounding case study); `24025773` (`E0`, Abad 2013 in vivo OSKM teratoma limit) | Priority 2: **strictly capped at `E1_in_vitro_or_correlative`**; documents cell-composition confounding, multi-drug non-identifiability, and in vivo reprogramming tumorigenesis (epigenetic clocks do not establish functional rejuvenation). |
| `disabled_macroautophagy` | `33634751` (`E1`, Klionsky 2021 4th-edition autophagy assay guidelines); `21980451` (`E3`, Majumder 2011 rapamycin timing limit: fails after plaques/tangles form); `15146184` (`E3`, Ravikumar 2004); `21258367` (`E2`, Kim 2011 AMPK/mTOR-ULK1); `32402267` (`E2`, Bharath 2020 metformin T-cell autophagy) | Replaces broken rapamycin (L3) and metformin (L20) citations and adds Klionsky 2021 methodological guardrails distinguishing static LC3-II buildup from true lysosomal flux (bafilomycin A1 controls). |
| `dysbiosis` | `28826469` (`E3`, Smith 2017 killifish young microbiota transfer); `31332389` (`E3`, Barcena 2019 progeria mouse FMT / *Akkermansia*); `33619379` (`E1`, Wilmanski 2021 human uniqueness observational cohort) | Diversifies beyond single-edge acarbose mouse row 42 with explicit species, progeria-vs-normal-aging, diet, cohousing, and observational-confounding caveats. |
| `altered_intercellular_communication` | `31474573` (`E3`, Zhang 2019 aged B-cell rescue); `18183025` (`E2`, Karaman 2008 kinome selectivity of dasatinib across 317 kinases); `26147250` (`E3`, Laberge 2015 rapamycin paracrine SASP inhibition) | Replaces broken row 10 (`chembl_not_found`) and row 25 (`title_unrelated`); flags dasatinib multi-kinase promiscuity and keeps BPC-157 row 56 strictly at `E0`. |
| `cellular_senescence` | `29988130` (`E3`, Xu 2018 D+Q aged mice & adipose explants); `25754370` (`E3`, Zhu 2015 D+Q selectivity); `26147250` (`E3`, Laberge 2015 rapamycin SASP); `26657143` (`E3`, Chang 2016 ABT263 senolysis); `18451170` (`E2`, Tse 2008 ABT-263 BCL-2/BCL-xL Ki < 1 nM) | Replaces 6 broken `title_unrelated` rows (L4, L7, L9, L11, L30, L31) with explicit hematologic/thrombocytopenia and oncology-drug toxicity caveats. |
| `chronic_inflammation` | `29988130` (`E3`, Xu 2018 D+Q SASP cytokines); `26809497` (`E3`, Stout 2017 male-only 17alpha-estradiol); `23521863` (`E2`, Moiseeva 2013 metformin NF-kB, AMPK-independent); `32402267` (`E2`, Bharath 2020 metformin Th17); `10477620` (`E1`, Jobin 1999 curcumin IKK in vitro, PAINS limit) | Replaces broken rows L8, L21, L28, and `needs_reading` row L49 with explicit combination-attribution, sex-specificity, AMPK-independence, and PAINS caveats. |
| `deregulated_nutrient_sensing` | `28068222` (`E3`, Mills 2016 12-month mouse NMN healthspan, no lifespan); `26119340` (`E3`, Slack 2015 Drosophila trametinib); `25526088` (`E2`, Pietrocola 2015 spermidine EP300); `16873688` (`E3`, Lee 2006 berberine db/db mice) | Replaces broken rows L26, L36, L52, and `needs_reading` row L46; keeps all claims strictly capped `<= E3_in_vivo_model` (zero E4 promotion while active display withholds E4). |
| `stem_cell_exhaustion` | `19934433` (`E3`, Chen 2009 rapamycin aged mouse HSCs); `26657143` (`E3`, Chang 2016 ABT263 senescent HSC clearance) | Replaces broken rows L6 and L32 with explicit murine-model, rapamycin-trade-off, and navitoclax-thrombocytopenia boundaries. |
| `mitochondrial_dysfunction` | `24360282` (`E3`, Gomes 2013 NMN biochemical OXPHOS rescue, no strength gain); `32694802` (`E2`, Andreux 2019 4-week human urolithin A biomarker trial); `18285556` (`E3`, Turner 2008 berberine/dhBBR complex I) | Resolves `needs_reading` row L37 (`PMC4076149` negative muscle-strength finding) and replaces broken rows L45 and L47. |

---

## Verification

Cross-verification of `FETCH_RECEIPTS.json`, `DOSSIERS.json`, `data/curated/curated_evidence.csv`, and `src/atlas/data/citation_audit.json` runs offline on every emit and check via:

```bash
PYTHONPATH=src python3 -B -m atlas.settlement_005 check
python3 -B -m unittest -v tests/test_settlement_005.py
```

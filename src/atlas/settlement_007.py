"""Pure-stdlib settlement-007 Operations, Longevity & Virtual-Cell Hooks module.

AI-assisted personal hobby and learning prototype for ``geroscience-compound-atlas``.
This repository is a public evidence atlas plus a frozen ChEMBL mTOR fingerprint
bake-off, probability calibration and frozen-val recalibration/abstention
diagnostics, and constrained molecular generator — not a formulary, medical
recommender, or guide for ingestion, cycles, vendors, or stacks.

Emits and verifies:
- ``examples/settlement-007/operations-contribution.json`` (``operations-contribution/5``)
  preserving all 11 pending empirical hallmark links (0 ``E4_human_or_lifespan``,
  ``epigenetic_alterations`` hard-capped at ``E1_in_vitro_or_correlative``), zero
  coupling to ``anagen``, zero retired dependencies, direct references to
  ``docs/mtor-recalibration-abstention-2026-12-02/recalibration_abstention_audit.json``
  and ``docs/mtor-calibration-audit-2026-12-02/calibration_audit.json``, plus four
  fail-closed ``virtual_cell_tool_hooks`` (``tahoe-x1``, ``cellgemma``, ``omtx``,
  ``c2s-scale``) strictly capped at ``in_silico_or_synthetic_only`` and anchored
  to committed dry-run request fixtures under
  ``examples/settlement-007/virtual-cell-fixtures/``.

Works on Python 3.11 and bare system Python 3.12 using only the Python standard
library, with zero ``/workspace/`` or ``/home/vscode/`` host paths in any emitted
artifact.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import re
import sys
from collections import Counter
from pathlib import Path
from typing import Any

if __package__:
    from . import settlement_007_contract as contract
    from . import virtual_cell_intake
else:
    _THIS_DIR = Path(__file__).resolve().parent
    if str(_THIS_DIR) not in sys.path:
        sys.path.insert(0, str(_THIS_DIR))
    import settlement_007_contract as contract  # type: ignore[no-redef]
    import virtual_cell_intake  # type: ignore[no-redef]

REPO_ID = "geroscience-compound-atlas"
ZONE_ID = "medical-research"

EXPECTED_SCENARIO_BYTES = 16908
EXPECTED_SCENARIO_SHA256 = "c116fd948ed6bd31aa4b4f4145330ab20ae06b77cb656273a021050c145ab475"
EXPECTED_CONTRACT_BYTES = 107744
EXPECTED_CONTRACT_SHA256 = "90c3245a41067833281c309ffb885be0e30c7be7a5256885f92b5f444c2f511e"
EXPECTED_CURATED_CSV_SHA256_LF = "1dbdc80c47d138bbc41b89872346dbdb7961ecc4f41fb54d7352e0118c6fecad"
EXPECTED_CITATION_AUDIT_SHA256 = "75ce0e1d440a2b099425e81aa603f52f37747296a2ad79394912dfd5c6b1c5b3"
EXPECTED_FETCH_RECEIPTS_SHA256 = "d2621b9854b400d57ba55255b618766867e6048afed89128eaafe4b87dd8b0ee"
EXPECTED_DOSSIERS_SHA256 = "176ec89ebe16a2190119eabb835c6e8f490ffcb0cb2bf0156f07f966050385b2"
EXPECTED_S06_CAL_AUDIT_SHA256 = "056b5d1703550e3d14a2c9e76de2b00ee160270697ca3ad8c0cac902fbbb0ed7"

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_SCENARIO_REL = "/".join(("examples", "settlement-007", "scenario.json"))
DEFAULT_CONTRIBUTION_REL = "/".join(("examples", "settlement-007", "operations-contribution.json"))
DEFAULT_FIXTURES_DIR_REL = "/".join(("examples", "settlement-007", "virtual-cell-fixtures"))
DEFAULT_CURATED_CSV_REL = "/".join(("data", "curated", "curated_evidence.csv"))
DEFAULT_CITATION_AUDIT_REL = "/".join(("src", "atlas", "data", "citation_audit.json"))
DEFAULT_DOSSIERS_REL = "/".join(("docs", "hallmark-evidence-dossiers-2026-12-02", "DOSSIERS.json"))
DEFAULT_FETCH_RECEIPTS_REL = "/".join(("docs", "hallmark-evidence-dossiers-2026-12-02", "FETCH_RECEIPTS.json"))
DEFAULT_CALIBRATION_AUDIT_REL = "/".join(("docs", "mtor-calibration-audit-2026-12-02", "calibration_audit.json"))
DEFAULT_RECALIBRATION_AUDIT_REL = "/".join(
    ("docs", "mtor-recalibration-abstention-2026-12-02", "recalibration_abstention_audit.json")
)
DEFAULT_S06_WORKSHEET_REL = "/".join(("examples", "settlement-006", "owner-s3-worksheet.json"))

DEFAULT_SCENARIO_PATH = REPO_ROOT / DEFAULT_SCENARIO_REL
DEFAULT_OUT_PATH = REPO_ROOT / DEFAULT_CONTRIBUTION_REL
DEFAULT_CURATED_CSV_PATH = REPO_ROOT / DEFAULT_CURATED_CSV_REL
DEFAULT_CITATION_AUDIT_PATH = REPO_ROOT / DEFAULT_CITATION_AUDIT_REL
DEFAULT_DOSSIERS_PATH = REPO_ROOT / DEFAULT_DOSSIERS_REL
DEFAULT_FETCH_RECEIPTS_PATH = REPO_ROOT / DEFAULT_FETCH_RECEIPTS_REL
DEFAULT_CALIBRATION_AUDIT_PATH = REPO_ROOT / DEFAULT_CALIBRATION_AUDIT_REL
DEFAULT_RECALIBRATION_AUDIT_PATH = REPO_ROOT / DEFAULT_RECALIBRATION_AUDIT_REL
CONTRACT_PATH = Path(__file__).resolve().with_name("settlement_007_contract.py")

GENERATED_BY = (
    "PYTHONPATH=src python3 -B -m atlas.settlement_007 emit-settlement-007 "
    "--out examples/settlement-007/operations-contribution.json"
)

CREWED_RESEARCH_SITES: tuple[str, ...] = (
    "deep-space-ship",
    "earth-subsurface",
    "earth-underwater",
    "mars-subsurface",
    "moon-subsurface",
    "orbital-station",
    "sky-island",
)

ATLAS_TO_SCENARIO_HALLMARK: dict[str, str] = {
    "autophagy": "disabled_macroautophagy",
    "cellular_senescence": "cellular_senescence",
    "chronic_inflammation": "chronic_inflammation",
    "dysbiosis": "dysbiosis",
    "epigenetic_alteration": "epigenetic_alterations",
    "intercellular_communication": "altered_intercellular_communication",
    "mitochondrial_dysfunction": "mitochondrial_dysfunction",
    "nutrient_sensing": "deregulated_nutrient_sensing",
    "proteostasis": "loss_of_proteostasis",
    "stem_cell_exhaustion": "stem_cell_exhaustion",
    "telomere_attrition": "telomere_attrition",
}

ATLAS_ONLY_HALLMARKS: frozenset[str] = frozenset({"ecm_fibrosis"})
TITLE_SCREENED_CATEGORIES: frozenset[str] = frozenset({"on_topic", "on_topic_label_differs"})
CURATOR_GRADE_ORDER: dict[str, int] = {"E0": 0, "E1": 1, "E2": 2, "E3": 3, "E4": 4}

# Empirical depth ordering strictly capped at E3_in_vivo_model (0 E4 claims allowed).
DEPTH_ORDER: dict[str, int] = {
    "E0_hypothesis_or_slogan": 0,
    "E1_in_vitro_or_correlative": 1,
    "E2_target_engagement": 2,
    "E3_in_vivo_model": 3,
}

CAPPED_DEPTH_BY_CURATOR_GRADE: dict[str, str] = {
    "E0": "E0_hypothesis_or_slogan",
    "E1": "E1_in_vitro_or_correlative",
    "E2": "E2_target_engagement",
    "E3": "E3_in_vivo_model",
    "E4": "E3_in_vivo_model",
}

HALLMARK_DEPTH_CAPS: dict[str, str] = {
    "epigenetic_alterations": "E1_in_vitro_or_correlative",
}

ALLOWED_DOSSIER_CANDIDATE_DEPTHS: frozenset[str] = frozenset(DEPTH_ORDER.keys())

REQUIRED_DOSSIER_ENTRY_KEYS: frozenset[str] = frozenset({
    "curated_row_lines",
    "doi",
    "dossier_id",
    "e4_claim_allowed",
    "entry_role",
    "evidence_depth_candidate",
    "hallmark",
    "journal",
    "negative_controls_and_limits",
    "owner_review_status",
    "pmid",
    "receipt_sha256",
    "summary_from_abstract",
    "title",
    "year",
})

ARCHIVED_REPORT_COUNTS: dict[str, int] = {
    "autophagy": 8,
    "cellular_senescence": 10,
    "chronic_inflammation": 8,
    "dysbiosis": 1,
    "epigenetic_alteration": 1,
    "intercellular_communication": 3,
    "mitochondrial_dysfunction": 9,
    "nutrient_sensing": 16,
    "proteostasis": 2,
    "stem_cell_exhaustion": 4,
    "telomere_attrition": 2,
}

_HOST_WS = "/" + "workspace" + "/"
_HOST_HOME = "/" + "home" + "/" + "vscode" + "/"

PROHIBITED_CLAIM_PATTERNS: tuple[re.Pattern[str], ...] = (
    re.compile(r"\btake this\b", re.IGNORECASE),
    re.compile(r"\breverses aging\b", re.IGNORECASE),
    re.compile(r"\breversing aging\b", re.IGNORECASE),
    re.compile(r"\bmg/day\b", re.IGNORECASE),
    re.compile(r"\bmcg/day\b", re.IGNORECASE),
    re.compile(r"\bml/day\b", re.IGNORECASE),
    re.compile(r"\brecommended stack\b", re.IGNORECASE),
    re.compile(r"\bregimen\b", re.IGNORECASE),
    re.compile(re.escape(_HOST_WS), re.IGNORECASE),
    re.compile(re.escape(_HOST_HOME), re.IGNORECASE),
)

HALLMARK_LINK_SPECS: dict[str, dict[str, str]] = {
    "deregulated_nutrient_sensing": {
        "atlas_slug": "nutrient_sensing",
        "link_slug": "deregulated-nutrient-sensing-literature",
        "source_ref": DEFAULT_DOSSIERS_REL,
        "context": (
            "mTOR (rapamycin), AMPK (metformin, berberine), SGLT2 (canagliflozin), "
            "alpha-glucosidase (acarbose), 17alpha-estradiol, and NAD+-precursor literature "
            "(4 historical catalog_grade=E4 mouse ITP lifespan rows remain capped at "
            "E3_in_vivo_model because active display withholds E4 pending human full-text "
            "review and no human clinical longevity outcome exists). Primary-source dossiers "
            "verify replacements for broken rows (Mills 2016 NMN PMID:28068222 without "
            "lifespan claim, Slack 2015 Drosophila trametinib PMID:26119340, Pietrocola 2015 "
            "spermidine EP300 PMID:25526088) and resolve needs_reading row 46 (PMID:15545992 "
            "replaced by Lee 2006 berberine db/db mice PMID:16873688). Frozen 561-compound "
            "ChEMBL mTOR classifiers — audited for calibration in "
            "docs/mtor-calibration-audit-2026-12-02/calibration_audit.json and tested under "
            "frozen-val Platt/Temperature/PAV-Isotonic recalibration plus Tanimoto abstention "
            "in docs/mtor-recalibration-abstention-2026-12-02/recalibration_abstention_audit.json "
            "— remain unqualified for compound prioritization."
        ),
    },
    "cellular_senescence": {
        "atlas_slug": "cellular_senescence",
        "link_slug": "cellular-senescence-literature",
        "source_ref": DEFAULT_DOSSIERS_REL,
        "context": (
            "Senolytic and SASP-modulator literature (fisetin, dasatinib, quercetin, navitoclax, "
            "rapamycin, curcumin, trametinib). Alongside title-screened fisetin (PMID:30279143), "
            "primary-source dossiers verify replacements for 6 broken rows: Xu 2018 D+Q aged mice "
            "and human adipose explants (PMID:29988130), Zhu 2015 D+Q preadipocyte selectivity "
            "(PMID:25754370), Laberge 2015 rapamycin IL1A/NF-kB SASP suppression (PMID:26147250), "
            "Chang 2016 ABT263 senolysis (PMID:26657143), and Tse 2008 ABT-263 BCL-2/BCL-xL "
            "target binding (PMID:18451170), with explicit hematologic thrombocytopenia and "
            "oncology multi-kinase toxicity boundaries. No clinical or ingestion guidance."
        ),
    },
    "mitochondrial_dysfunction": {
        "atlas_slug": "mitochondrial_dysfunction",
        "link_slug": "mitochondrial-dysfunction-literature",
        "source_ref": DEFAULT_DOSSIERS_REL,
        "context": (
            "Mitophagy, complex I, and bioenergetic literature (urolithin A, metformin, "
            "resveratrol, nicotinamide riboside, NMN, 17alpha-estradiol, berberine, quercetin). "
            "Resolves needs_reading row 37 via Gomes 2013 (PMID:24360282; PMC4076149 reports "
            "1-week IP NMN restored gastrocnemius biochemical OXPHOS markers in 22-month-old mice "
            "while explicitly reporting no improvement in muscle strength), replaces broken row "
            "45 with Andreux 2019 (PMID:32694802, 4-week human urolithin A safety/biomarker "
            "signature only, E2_target_engagement), and replaces broken row 47 with Turner 2008 "
            "berberine complex I inhibition (PMID:18285556). Complements 2026-10-09 primary-source "
            "SS-31, MOTS-c, and SLU-PP-915 audits (no clinical efficacy claimed)."
        ),
    },
    "disabled_macroautophagy": {
        "atlas_slug": "autophagy",
        "link_slug": "disabled-macroautophagy-literature",
        "source_ref": DEFAULT_DOSSIERS_REL,
        "context": (
            "Autophagic and mitophagic flux literature (spermidine, urolithin A, rapamycin, "
            "metformin, resveratrol, berberine, fisetin). Alongside title-screened spermidine "
            "(PMID:27841876) and urolithin A (PMID:27400265), primary-source dossiers replace "
            "broken rapamycin and metformin citations via Majumder 2011 (PMID:21980451, with "
            "negative timing boundary showing failure once plaques and tangles are established), "
            "Ravikumar 2004 (PMID:15146184), Kim 2011 AMPK/mTOR-ULK1 signaling (PMID:21258367), "
            "and Bharath 2020 metformin aged T-cell autophagy (PMID:32402267), anchored by "
            "Klionsky 2021 autophagy assay guidelines (PMID:33634751) requiring lysosomal-turnover "
            "flux controls (e.g., bafilomycin A1) rather than static LC3-II buildup."
        ),
    },
    "chronic_inflammation": {
        "atlas_slug": "chronic_inflammation",
        "link_slug": "chronic-inflammation-literature",
        "source_ref": DEFAULT_DOSSIERS_REL,
        "context": (
            "SASP and inflammaging cytokine literature (fisetin, dasatinib, quercetin, metformin, "
            "17alpha-estradiol, curcumin). Alongside title-screened fisetin (PMID:30279143), "
            "primary-source dossiers replace broken rows via Xu 2018 D+Q combination explants "
            "(PMID:29988130), Stout 2017 male-only 17alpha-estradiol adipose/circulating "
            "inflammation (PMID:26809497), Moiseeva 2013 AMPK-independent metformin IKK/NF-kB "
            "suppression (PMID:23521863), and Bharath 2020 human T-cell Th17 profiling "
            "(PMID:32402267), and resolve needs_reading row 49 (PMID:19149749 is a general "
            "review with zero curcumin mention; replaced by Jobin 1999 in vitro PMID:10477620 "
            "with PAINS and poor-bioavailability caveats)."
        ),
    },
    "stem_cell_exhaustion": {
        "atlas_slug": "stem_cell_exhaustion",
        "link_slug": "stem-cell-exhaustion-literature",
        "source_ref": DEFAULT_DOSSIERS_REL,
        "context": (
            "Aged stem-cell pool preservation literature (nicotinamide riboside, rapamycin, "
            "navitoclax). Alongside title-screened nicotinamide riboside (PMID:27127236), "
            "primary-source dossiers replace both broken rows via Chen 2009 rapamycin aged "
            "murine HSC self-renewal and vaccination rescue (PMID:19934433) and Chang 2016 "
            "ABT263 senescent HSC/MuSC clearance in mice (PMID:26657143), with explicit "
            "murine-model, rapamycin trade-off, and BCL-xL thrombocytopenia safety limits."
        ),
    },
    "dysbiosis": {
        "atlas_slug": "dysbiosis",
        "link_slug": "dysbiosis-literature",
        "source_ref": DEFAULT_DOSSIERS_REL,
        "context": (
            "Diversified beyond single-edge acarbose mouse row 42 (PMID:31195972 and "
            "PMID:30728281) via three independent non-acarbose aging microbiome primary studies: "
            "Smith 2017 killifish young-donor gut microbiota transfer (PMID:28826469, teleost "
            "model with aquatic housing and antibiotic caveats), Barcena 2019 wild-type FMT in "
            "progeroid mice (PMID:31332389, progeria rather than wild-type aging, diet/cohousing "
            "caveats), and Wilmanski 2021 human microbiome uniqueness cohort (PMID:33619379, "
            "E1 observational association confounded by diet, medication, and reverse causation). "
            "Does not establish causal human longevity intervention."
        ),
    },
    "loss_of_proteostasis": {
        "atlas_slug": "proteostasis",
        "link_slug": "loss-of-proteostasis-literature",
        "source_ref": DEFAULT_DOSSIERS_REL,
        "context": (
            "Closes Priority 1 settlement-004 E0 gap via verified primary-source replacements "
            "for broken rows 5 (not_found) and 24 (title_unrelated): Zhang 2019 spermidine "
            "eIF5A hypusination and TFEB translation in aged mice and old human B cells "
            "(PMID:31474573, E3_in_vivo_model), Alsaleh 2020 aged human T-cell eIF5A/TFEB "
            "autophagy (PMID:33317695, E2_target_engagement), Ravikumar 2004 rapamycin/CCI-779 "
            "polyglutamine aggregate clearance in fly and mouse models (PMID:15146184, "
            "E3_in_vivo_model), and Spilman 2010 rapamycin PDAPP Abeta42 reduction "
            "(PMID:20376313, E3_in_vivo_model, bounded by Majumder 2011 timing failure). "
            "data/curated/curated_evidence.csv rows 5 and 24 remain unmodified and withheld at "
            "E0 pending owner review."
        ),
    },
    "altered_intercellular_communication": {
        "atlas_slug": "intercellular_communication",
        "link_slug": "altered-intercellular-communication-literature",
        "source_ref": DEFAULT_DOSSIERS_REL,
        "context": (
            "Upgraded from settlement-004 E0 gap via verified primary-source replacements for "
            "broken rows 10 (CHEMBL768913 HTTP 404) and 25 (PMID:30472097 title_unrelated): "
            "Zhang 2019 aged murine and human B-cell adaptive immune rescue via spermidine "
            "(PMID:31474573, E3_in_vivo_model), Karaman 2008 quantitative 317-kinase selectivity "
            "profiling of dasatinib highlighting broad off-target promiscuity (PMID:18183025, "
            "E2_target_engagement), and Laberge 2015 rapamycin paracrine SASP inhibition in mice "
            "(PMID:26147250, E3_in_vivo_model). Row 56 (BPC-157 unverified vendor copy) remains "
            "strictly E0 with zero longevity evidence; curated_evidence.csv remains unmodified."
        ),
    },
    "telomere_attrition": {
        "atlas_slug": "telomere_attrition",
        "link_slug": "telomere-attrition-literature",
        "source_ref": DEFAULT_DOSSIERS_REL,
        "context": (
            "Closes Priority 1 settlement-004 E0 gap via verified primary-source telomerase "
            "biology: Bernardes de Jesus 2012 murine AAV9-mTERT gene therapy (PMID:22585399, "
            "E3_in_vivo_model, viral gene therapy requiring catalytically active TERT — NOT "
            "Epitalon and NOT an oral compound), paired with primary constitutive-mTERT "
            "oncogenesis negative controls (Artandi 2002 mammary carcinomas PMID:12034875 and "
            "Gonzalez-Suarez 2001 epidermal tumorigenesis PMID:11387197, both E0 safety limits) "
            "and telomere assay-denominator limits (Gutierrez-Rodrigues 2014 qPCR-vs-TRF "
            "discordance PMID:25409313 and Lai 2018 shortest-telomere limits PMID:29335378). "
            "Resolves needs_reading row 57 (PMID:14501183 is a female SHR mouse study with "
            "zero human-fibroblast telomerase evidence); curated_evidence.csv Epitalon rows "
            "57-58 remain unmodified and withheld at E0 pending owner review."
        ),
    },
    "epigenetic_alterations": {
        "atlas_slug": "epigenetic_alteration",
        "link_slug": "epigenetic-alterations-literature",
        "source_ref": DEFAULT_DOSSIERS_REL,
        "context": (
            "Priority 2 biomarker-boundary dossier strictly capped at E1_in_vitro_or_correlative "
            "(epigenetic clocks do not establish functional tissue recovery): Bell 2019 methylation-"
            "clock challenges and cell-type confounding (PMID:31767039), Kabacik 2022 primary "
            "human-cell decoupling from senescence/telomeres/genomic instability (PMID:37034474), "
            "Ying 2024 causality-enriched DamAge/AdaptAge showing existing clocks are not "
            "enriched for causal CpGs (PMID:38243142), Fahy 2019 uncontrolled n=9 multi-drug "
            "TRIIM confounding case study (PMID:31496122, cannot isolate metformin), and Abad "
            "2013 in vivo OSKM reprogramming teratoma safety limit (PMID:24025773, E0 limit). "
            "data/curated/curated_evidence.csv row 22 (broken PMID:32130836) remains unmodified "
            "and withheld at E0 pending owner review."
        ),
    },
}


def _sha256_lf(path: Path) -> str:
    normalized = path.read_bytes().replace(b"\r\n", b"\n")
    return hashlib.sha256(normalized).hexdigest()


def _format_counter(counts: Counter[str], order: tuple[str, ...] | None = None) -> str:
    keys = [k for k in order if counts.get(k)] if order else sorted(counts)
    return ", ".join(f"{counts[k]}x {k}" for k in keys if counts[k])


def load_curated_hallmark_stats(
    curated_csv_path: Path = DEFAULT_CURATED_CSV_PATH,
    citation_audit_path: Path = DEFAULT_CITATION_AUDIT_PATH,
) -> dict[str, Any]:
    """Load and cross-verify unmodified curated evidence rows against citation_audit.json."""
    audit_obj, audit_raw = contract.load_strict_json(citation_audit_path)
    if not isinstance(audit_obj, dict) or audit_obj.get("schema_version") != 1:
        raise contract.ContractError(f"unsupported citation audit schema: {citation_audit_path}")
    if audit_obj.get("scope") != "identifier_titles_only":
        raise contract.ContractError(f"unexpected citation audit scope: {citation_audit_path}")

    table_meta = audit_obj.get("inputs", {}).get("table", {})
    expected_csv_sha = table_meta.get("sha256_lf")
    actual_csv_sha = _sha256_lf(curated_csv_path)
    if expected_csv_sha != actual_csv_sha:
        raise contract.ContractError(
            f"curated_evidence.csv sha256_lf mismatch against citation_audit.json: "
            f"expected {expected_csv_sha}, got {actual_csv_sha}"
        )

    with curated_csv_path.open("r", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))

    if len(rows) != table_meta.get("rows"):
        raise contract.ContractError(
            f"curated_evidence.csv row count {len(rows)} != audit manifest {table_meta.get('rows')}"
        )

    records = audit_obj.get("records", [])
    if len(records) != len(rows):
        raise contract.ContractError(
            f"citation_audit.json record count {len(records)} != curated rows {len(rows)}"
        )

    audit_by_line: dict[int, dict[str, Any]] = {}
    needs_reading_lines: list[int] = []
    for rec in records:
        if rec.get("claim_support_status") != "unreviewed":
            raise contract.ContractError("citation_audit.json must keep all claims unreviewed")
        line_no = rec["source_row_line"]
        if line_no in audit_by_line:
            raise contract.ContractError(f"duplicate source_row_line {line_no} in citation audit")
        audit_by_line[line_no] = rec
        if rec.get("category") == "needs_reading":
            needs_reading_lines.append(line_no)

    per_atlas: dict[str, dict[str, Any]] = {}
    overall_categories: Counter[str] = Counter()

    for line_no, row in enumerate(rows, start=2):
        rec = audit_by_line.get(line_no)
        if rec is None:
            raise contract.ContractError(f"missing citation audit entry for CSV line {line_no}")
        slug = row["hallmark"].strip()
        if slug not in ATLAS_TO_SCENARIO_HALLMARK and slug not in ATLAS_ONLY_HALLMARKS:
            raise contract.ContractError(f"unmapped hallmark slug in curated CSV: {slug!r}")

        bucket = per_atlas.setdefault(
            slug,
            {
                "active_rows": 0,
                "curator_grades": Counter(),
                "catalog_grades": Counter(),
                "audit_categories": Counter(),
                "title_screened_curator_grades": Counter(),
            },
        )
        c_grade = row["curator_grade"].strip()
        cat_grade = row["grade"].strip()
        category = rec["category"]
        if c_grade not in CURATOR_GRADE_ORDER:
            raise contract.ContractError(f"invalid curator_grade {c_grade!r} at line {line_no}")

        bucket["active_rows"] += 1
        bucket["curator_grades"][c_grade] += 1
        bucket["catalog_grades"][cat_grade] += 1
        bucket["audit_categories"][category] += 1
        overall_categories[category] += 1
        if category in TITLE_SCREENED_CATEGORIES:
            bucket["title_screened_curator_grades"][c_grade] += 1

    return {
        "audit_date": audit_obj["audit_date"],
        "audit_sha256": contract.sha256_bytes(audit_raw),
        "csv_sha256_lf": actual_csv_sha,
        "total_active_rows": len(rows),
        "overall_categories": overall_categories,
        "needs_reading_lines": sorted(needs_reading_lines),
        "per_atlas_hallmark": per_atlas,
    }


def load_verified_dossiers(
    dossiers_path: Path = DEFAULT_DOSSIERS_PATH,
    fetch_receipts_path: Path = DEFAULT_FETCH_RECEIPTS_PATH,
    curated_stats: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Load and cross-verify DOSSIERS.json against FETCH_RECEIPTS.json and curated stats."""
    receipts_obj, receipts_raw = contract.load_strict_json(fetch_receipts_path)
    if (
        not isinstance(receipts_obj, dict)
        or receipts_obj.get("schema") != "hallmark-evidence-fetch-receipts/1"
    ):
        raise contract.ContractError(f"unsupported fetch receipts schema: {fetch_receipts_path}")
    receipts_sha = contract.sha256_bytes(receipts_raw)

    receipt_list = receipts_obj.get("receipts")
    if not isinstance(receipt_list, list) or len(receipt_list) != receipts_obj.get("receipt_count"):
        raise contract.ContractError(f"invalid receipt_count in {fetch_receipts_path}")

    receipt_by_pmid: dict[str, dict[str, Any]] = {}
    for idx, rec in enumerate(receipt_list):
        if not isinstance(rec, dict):
            raise contract.ContractError(f"receipts[{idx}] must be an object")
        pmid = rec.get("pmid")
        rsha = rec.get("receipt_sha256")
        if not isinstance(pmid, str) or not pmid.isdigit():
            raise contract.ContractError(f"receipts[{idx}].pmid invalid: {pmid!r}")
        if pmid in receipt_by_pmid:
            raise contract.ContractError(f"duplicate pmid {pmid!r} in {fetch_receipts_path}")
        if rec.get("http_status") != 200:
            raise contract.ContractError(f"receipts[{idx}] http_status must be 200")
        if not isinstance(rsha, str) or not contract.SHA256_RE.match(rsha):
            raise contract.ContractError(f"receipts[{idx}].receipt_sha256 invalid")
        receipt_by_pmid[pmid] = rec

    dossiers_obj, dossiers_raw = contract.load_strict_json(dossiers_path)
    if (
        not isinstance(dossiers_obj, dict)
        or dossiers_obj.get("schema") != "hallmark-evidence-dossiers/1"
    ):
        raise contract.ContractError(f"unsupported dossiers schema: {dossiers_path}")
    dossiers_sha = contract.sha256_bytes(dossiers_raw)

    inputs = dossiers_obj.get("inputs", {})
    if inputs.get("fetch_receipts_json", {}).get("sha256") != receipts_sha:
        raise contract.ContractError(
            "DOSSIERS.json inputs.fetch_receipts_json.sha256 mismatch against FETCH_RECEIPTS.json"
        )
    if curated_stats is not None:
        if inputs.get("curated_evidence_csv", {}).get("sha256_lf") != curated_stats["csv_sha256_lf"]:
            raise contract.ContractError(
                "DOSSIERS.json inputs.curated_evidence_csv.sha256_lf mismatch"
            )
        if inputs.get("citation_audit_json", {}).get("sha256") != curated_stats["audit_sha256"]:
            raise contract.ContractError(
                "DOSSIERS.json inputs.citation_audit_json.sha256 mismatch"
            )

    entries = dossiers_obj.get("dossiers")
    if not isinstance(entries, list) or len(entries) != dossiers_obj.get("dossier_count"):
        raise contract.ContractError(f"invalid dossier_count in {dossiers_path}")

    per_hallmark: dict[str, list[dict[str, Any]]] = {}
    seen_ids: set[str] = set()
    for idx, entry in enumerate(entries):
        if not isinstance(entry, dict):
            raise contract.ContractError(f"dossiers[{idx}] must be an object")
        missing = sorted(REQUIRED_DOSSIER_ENTRY_KEYS - set(entry.keys()))
        if missing:
            raise contract.ContractError(f"dossiers[{idx}] missing keys: {', '.join(missing)}")
        did = entry["dossier_id"]
        if did in seen_ids:
            raise contract.ContractError(f"duplicate dossier_id: {did!r}")
        seen_ids.add(did)

        hallmark = entry["hallmark"]
        if hallmark not in HALLMARK_LINK_SPECS:
            raise contract.ContractError(f"dossiers[{idx}] unexpected hallmark: {hallmark!r}")
        if entry["e4_claim_allowed"] is not False:
            raise contract.ContractError(f"dossiers[{idx}] e4_claim_allowed must be false")
        if entry["owner_review_status"] != "pending":
            raise contract.ContractError(f"dossiers[{idx}] owner_review_status must be 'pending'")

        depth = entry["evidence_depth_candidate"]
        if depth not in ALLOWED_DOSSIER_CANDIDATE_DEPTHS:
            raise contract.ContractError(
                f"dossiers[{idx}] invalid or disallowed evidence_depth_candidate: {depth!r}"
            )
        if hallmark in HALLMARK_DEPTH_CAPS:
            cap = HALLMARK_DEPTH_CAPS[hallmark]
            if DEPTH_ORDER[depth] > DEPTH_ORDER[cap]:
                raise contract.ContractError(
                    f"dossiers[{idx}] ({hallmark}) exceeds hallmark depth cap {cap!r}: {depth!r}"
                )

        pmid = entry["pmid"]
        rec = receipt_by_pmid.get(pmid)
        if rec is None:
            raise contract.ContractError(
                f"dossiers[{idx}] pmid {pmid!r} missing from FETCH_RECEIPTS.json"
            )
        for field in ("receipt_sha256", "title", "doi", "year", "journal"):
            if entry[field] != rec[field]:
                raise contract.ContractError(
                    f"dossiers[{idx}] ({pmid}) {field} mismatch against FETCH_RECEIPTS.json"
                )
        per_hallmark.setdefault(hallmark, []).append(entry)

    if set(per_hallmark.keys()) != set(HALLMARK_LINK_SPECS.keys()):
        raise contract.ContractError("DOSSIERS.json must cover all 11 atlas scenario hallmarks")

    return {
        "dossiers_sha256": dossiers_sha,
        "dossiers_bytes": len(dossiers_raw),
        "fetch_receipts_sha256": receipts_sha,
        "fetch_receipts_bytes": len(receipts_raw),
        "receipt_count": len(receipt_by_pmid),
        "dossier_count": len(entries),
        "per_hallmark": per_hallmark,
    }


def load_recalibration_audit(
    recalibration_audit_path: Path = DEFAULT_RECALIBRATION_AUDIT_PATH,
) -> dict[str, Any]:
    """Load and validate the frozen-val mTOR recalibration & Tanimoto abstention audit JSON."""
    obj, raw = contract.load_strict_json(recalibration_audit_path)
    if not isinstance(obj, dict) or obj.get("schema") != "mtor-recalibration-abstention-audit/1":
        raise contract.ContractError(
            f"unsupported recalibration audit schema: {recalibration_audit_path}"
        )
    if (
        obj.get("test_or_external_labels_used_in_fit") is not False
        or obj.get("split_file_unchanged") is not True
        or obj.get("decision_threshold_changed") is not False
    ):
        raise contract.ContractError(
            "recalibration_abstention_audit.json violates frozen-val-only non-leakage flags"
        )
    parity = obj.get("metrics_json_parity_check", {})
    if not (
        parity.get("all_brier_scores_match")
        and parity.get("all_auroc_match")
        and parity.get("all_auprc_match")
    ):
        raise contract.ContractError(
            f"recalibration_abstention_audit.json failed artifacts/metrics.json parity: {parity}"
        )
    return {
        "obj": obj,
        "sha256": contract.sha256_bytes(raw),
        "bytes": len(raw),
    }


def _derive_evidence_depth(
    scenario_hallmark: str,
    csv_bucket: dict[str, Any],
    dossier_entries: list[dict[str, Any]],
) -> str:
    candidates: list[str] = ["E0_hypothesis_or_slogan"]
    screened: Counter[str] = csv_bucket["title_screened_curator_grades"]
    for c_grade in screened:
        candidates.append(CAPPED_DEPTH_BY_CURATOR_GRADE[c_grade])
    for entry in dossier_entries:
        candidates.append(entry["evidence_depth_candidate"])

    highest = max(candidates, key=lambda d: DEPTH_ORDER[d])
    if scenario_hallmark in HALLMARK_DEPTH_CAPS:
        cap = HALLMARK_DEPTH_CAPS[scenario_hallmark]
        if DEPTH_ORDER[highest] > DEPTH_ORDER[cap]:
            highest = cap
    return highest


def check_prohibited_claims(text: str) -> list[str]:
    """Return any prohibited non-formulary, overclaiming, or host-path regex hits."""
    hits: list[str] = []
    for pattern in PROHIBITED_CLAIM_PATTERNS:
        if match := pattern.search(text):
            hits.append(f"prohibited pattern {pattern.pattern!r} matched {match.group(0)!r}")
    return hits


def build_virtual_cell_tool_hooks() -> list[dict[str, Any]]:
    """Build the four fail-closed settlement-007 virtual_cell_tool_hooks entries."""
    return [
        {
            "hook_id": f"{REPO_ID}:c2s-scale-intake",
            "model_family": "c2s-scale",
            "modality": "cell_sentence_transcriptomic_llm",
            "adapter_status": "offline_dry_run_fixture",
            "evidence_depth_cap": contract.VIRTUAL_CELL_EVIDENCE_DEPTH_CAP,
            "wet_lab_validation_required": True,
            "clinical_or_therapeutic_authorized": False,
            "source_ref": f"{DEFAULT_FIXTURES_DIR_REL}/c2s-scale-geroscience-intake.json",
            "notes": (
                "Offline c2s-scale-request/1 dry-run intake fixture anchored read-only to "
                "curated MTOR/SRC/BCL2/PRKAA1/EP300 pathways and senescence-vs-inflammation "
                "boundary controls (CDKN1A/CDKN2A vs IL1A/IL6) plus CHEMBL575929 guard. "
                "Strictly in_silico_or_synthetic_only; never elevates hallmark grades."
            ),
        },
        {
            "hook_id": f"{REPO_ID}:cellgemma-intake",
            "model_family": "cellgemma",
            "modality": "single_cell_perturbation_and_residual_deg_lm",
            "adapter_status": "offline_dry_run_fixture",
            "evidence_depth_cap": contract.VIRTUAL_CELL_EVIDENCE_DEPTH_CAP,
            "wet_lab_validation_required": True,
            "clinical_or_therapeutic_authorized": False,
            "source_ref": f"{DEFAULT_FIXTURES_DIR_REL}/cellgemma-geroscience-intake.json",
            "notes": (
                "Offline cellgemma-perturbation-request/1 dry-run intake fixture anchored "
                "read-only to curated Rapamycin/MTOR (CHEMBL2842) and companion SRC/BCL2/"
                "PRKAA1/EP300 markers with CHEMBL575929 false-positive and inflammatory "
                "specificity controls. Strictly in_silico_or_synthetic_only."
            ),
        },
        {
            "hook_id": f"{REPO_ID}:omtx-lula-intake",
            "model_family": "omtx",
            "modality": "hosted_biomolecular_structure_and_affinity_surrogate",
            "adapter_status": "offline_dry_run_fixture",
            "evidence_depth_cap": contract.VIRTUAL_CELL_EVIDENCE_DEPTH_CAP,
            "wet_lab_validation_required": True,
            "clinical_or_therapeutic_authorized": False,
            "source_ref": f"{DEFAULT_FIXTURES_DIR_REL}/omtx-mtor-lula-intake.json",
            "notes": (
                "Offline omtx-screen-request/1 (lula-2) dry-run intake fixture anchored to "
                "human mTOR FRB fragment (CHEMBL2842/P42345), curated Rapamycin, canonical "
                "CHEMBL575929 high-confidence FP negative control (p=0.9997, pChEMBL=5.22), "
                "and Metformin/Spermidine non-mTOR comparators. Opt-in HTTPS only via regen omtx."
            ),
        },
        {
            "hook_id": f"{REPO_ID}:tahoe-x1-intake",
            "model_family": "tahoe-x1",
            "modality": "small_molecule_single_cell_perturbation_foundation",
            "adapter_status": "offline_dry_run_fixture",
            "evidence_depth_cap": contract.VIRTUAL_CELL_EVIDENCE_DEPTH_CAP,
            "wet_lab_validation_required": True,
            "clinical_or_therapeutic_authorized": False,
            "source_ref": f"{DEFAULT_FIXTURES_DIR_REL}/tahoe-x1-geroscience-intake.json",
            "notes": (
                "Offline tahoe-x1-request/1 (Tx1-1B) dry-run intake fixture anchored read-only "
                "to curated Rapamycin (MTOR), Dasatinib (SRC), Navitoclax (BCL2), Metformin "
                "(PRKAA1), Spermidine (EP300), canonical CHEMBL575929 FP control, and DMSO "
                "vehicle. Strictly in_silico_or_synthetic_only; wet-lab validation required."
            ),
        },
    ]


def build_contribution(
    scenario_path: Path = DEFAULT_SCENARIO_PATH,
    curated_csv_path: Path = DEFAULT_CURATED_CSV_PATH,
    citation_audit_path: Path = DEFAULT_CITATION_AUDIT_PATH,
    dossiers_path: Path = DEFAULT_DOSSIERS_PATH,
    fetch_receipts_path: Path = DEFAULT_FETCH_RECEIPTS_PATH,
    recalibration_audit_path: Path = DEFAULT_RECALIBRATION_AUDIT_PATH,
    repo_root: Path | None = REPO_ROOT,
) -> dict[str, Any]:
    """Build geroscience-compound-atlas's canonical operations-contribution/5 object."""
    scenario, scenario_sha = contract.load_scenario(scenario_path)
    stats = load_curated_hallmark_stats(curated_csv_path, citation_audit_path)
    dossier_stats = load_verified_dossiers(dossiers_path, fetch_receipts_path, curated_stats=stats)
    recal_stats = load_recalibration_audit(recalibration_audit_path)
    recal_obj = recal_stats["obj"]

    per_atlas = stats["per_atlas_hallmark"]
    audit_date = stats["audit_date"]
    total_rows = stats["total_active_rows"]
    overall_cats: Counter[str] = stats["overall_categories"]

    curated_scenario_hallmarks = sorted(HALLMARK_LINK_SPECS.keys())
    crewed_sites = sorted(CREWED_RESEARCH_SITES)

    ext_models = recal_obj["external_holdout_2026_10_04"]["models"]
    ext_log_u = ext_models["logistic"]["methods"]["uncalibrated"]["summary_across_seeds"]
    ext_log_p = ext_models["logistic"]["methods"]["platt"]["summary_across_seeds"]
    ext_hgb_u = ext_models["hgb"]["methods"]["uncalibrated"]["summary_across_seeds"]
    ext_hgb_p = ext_models["hgb"]["methods"]["platt"]["summary_across_seeds"]
    ext_log_tau40 = next(
        row
        for row in ext_models["logistic"]["tanimoto_abstention"]["summary_across_seeds"]
        if abs(row["tau"] - 0.40) < 1e-6
    )

    tasks: list[dict[str, Any]] = [
        {
            "task_id": f"{REPO_ID}:evidence-edge-citation-audit-verification",
            "title": "Automated evidence-edge, citation-audit, and PubMed-receipt provenance verification",
            "zone_id": ZONE_ID,
            "site_ids": list(crewed_sites),
            "required_skills": ["data_review_evidence"],
            "safety_class": "S0_software_only",
            "hours_per_week": "2.5",
            "status": "declared_assumption",
            "source_ref": DEFAULT_CITATION_AUDIT_REL,
            "longevity_hallmarks": list(curated_scenario_hallmarks),
        },
        {
            "task_id": f"{REPO_ID}:frozen-mtor-benchmark-regression-audit",
            "title": "Frozen ChEMBL mTOR val-recalibration, Tanimoto abstention, and intake-fixture audit",
            "zone_id": ZONE_ID,
            "site_ids": list(crewed_sites),
            "required_skills": ["data_review_evidence"],
            "safety_class": "S0_software_only",
            "hours_per_week": "2",
            "status": "declared_assumption",
            "source_ref": DEFAULT_RECALIBRATION_AUDIT_REL,
            "longevity_hallmarks": ["deregulated_nutrient_sensing", "disabled_macroautophagy"],
        },
        {
            "task_id": f"{REPO_ID}:human-evidence-grade-claim-adjudication",
            "title": "Human S3 evidence-grade, primary-source dossier, and claim-boundary adjudication",
            "zone_id": ZONE_ID,
            "site_ids": list(crewed_sites),
            "required_skills": ["data_review_evidence"],
            "safety_class": "S3_crew_judgement_only",
            "hours_per_week": "2",
            "status": "declared_assumption",
            "source_ref": DEFAULT_DOSSIERS_REL,
            "longevity_hallmarks": list(curated_scenario_hallmarks),
        },
    ]

    grade_order = ("E4", "E3", "E2", "E1", "E0")
    cat_order = (
        "on_topic",
        "on_topic_label_differs",
        "needs_reading",
        "title_unrelated",
        "not_found",
        "chembl_not_found",
        "no_identifier",
    )

    longevity_links: list[dict[str, Any]] = []
    depth_summary: Counter[str] = Counter()
    for scenario_hallmark in curated_scenario_hallmarks:
        spec = HALLMARK_LINK_SPECS[scenario_hallmark]
        atlas_slug = spec["atlas_slug"]
        bucket = per_atlas.get(atlas_slug)
        if bucket is None or bucket["active_rows"] <= 0:
            raise contract.ContractError(
                f"expected active curated rows for atlas slug {atlas_slug!r}"
            )
        hallmark_dossiers = dossier_stats["per_hallmark"][scenario_hallmark]
        depth = _derive_evidence_depth(scenario_hallmark, bucket, hallmark_dossiers)
        depth_summary[depth] += 1

        active_n = bucket["active_rows"]
        archived_n = ARCHIVED_REPORT_COUNTS[atlas_slug]
        row_noun = "row" if active_n == 1 else "rows"
        count_clause = (
            f"{active_n} active curated {row_noun} in {DEFAULT_CURATED_CSV_REL}"
            if active_n == archived_n
            else (
                f"{active_n} active curated {row_noun} in {DEFAULT_CURATED_CSV_REL} "
                f"(archived Phase 0-4 REPORT.md table listed {archived_n})"
            )
        )
        curator_str = _format_counter(bucket["curator_grades"], grade_order)
        audit_str = _format_counter(bucket["audit_categories"], cat_order)
        dossier_pmids = ", ".join(f"PMID:{d['pmid']}" for d in hallmark_dossiers)
        description = (
            f"{count_clause}; historical curator grades: {curator_str}; "
            f"{audit_date} title-screen audit: {audit_str} (all active displayed "
            f"curated_evidence.csv grades remain withheld at E0 pending owner review). "
            f"2026-12-02 live PubMed dossier ({len(hallmark_dossiers)} entries: {dossier_pmids}; "
            f"owner_review_status=pending, e4_claim_allowed=false; bound in "
            f"{DEFAULT_S06_WORKSHEET_REL}): {spec['context']}"
        )
        longevity_links.append(
            {
                "link_id": f"{REPO_ID}:{spec['link_slug']}",
                "hallmarks": [scenario_hallmark],
                "approach": "pharmacological",
                "evidence_level": "literature_evidence_only",
                "evidence_depth": depth,
                "owner_review_status": "pending",
                "description": description,
                "source_ref": spec["source_ref"],
            }
        )

    title_screened_total = overall_cats["on_topic"] + overall_cats["on_topic_label_differs"]
    failed_or_unread_total = (
        overall_cats["title_unrelated"]
        + overall_cats["not_found"]
        + overall_cats["chembl_not_found"]
        + overall_cats["needs_reading"]
    )
    no_id_total = overall_cats["no_identifier"]
    ecm_rows = per_atlas["ecm_fibrosis"]["active_rows"]

    contribution = contract.canonicalize_contribution(
        {
            "schema": contract.CONTRIBUTION_SCHEMA,
            "scenario_id": scenario["scenario_id"],
            "scenario_sha256": scenario_sha,
            "repo": REPO_ID,
            "zone_id": ZONE_ID,
            "generated_by": GENERATED_BY,
            "disclaimer": (
                "AI-assisted personal hobby and learning operations contribution for "
                "geroscience-compound-atlas (settlement-007, 14-repo active portfolio, "
                "primary tie-break policy prefer_non_humanoid_stationary_first, and "
                "strictly capped virtual_cell_tool_hooks). This repository is a public "
                "evidence atlas plus a frozen ChEMBL mTOR fingerprint benchmark, "
                "calibration and frozen-val recalibration/abstention diagnostics, and "
                "constrained molecular generator — not a formulary, medical recommender, "
                "or guide for ingestion, cycles, vendors, or stacks. All weekly task "
                "hours, virtual-cell intake fixtures, and longevity links are synthetic "
                "and illustrative. All 57 active rows in unmodified "
                f"{DEFAULT_CURATED_CSV_REL} retain displayed grades withheld at E0 pending "
                "human full-text source-to-claim review, and all 45 additive dossier "
                f"entries in {DEFAULT_DOSSIERS_REL} carry owner_review_status='pending' "
                "and e4_claim_allowed=false. Frozen ChEMBL mTOR classifiers remain "
                "unqualified for compound prioritization even after frozen-val Platt, "
                "Temperature, or PAV-Isotonic recalibration or Tanimoto abstention "
                f"({DEFAULT_RECALIBRATION_AUDIT_REL}). Virtual-cell tool hooks "
                "(tahoe-x1, cellgemma, omtx, c2s-scale) are strictly capped at "
                "in_silico_or_synthetic_only and never elevate empirical E1-E4 links. "
                "No clinical, wet-lab, therapeutic, habitation, or flight readiness is "
                "claimed; BG-001..015 remain UNRESOLVED, sustainability remains "
                "not_assessed, physical_flight_ready remains false, and "
                "habitability_assessed remains false."
            ),
            "tasks": tasks,
            "capabilities": [],
            "longevity_links": longevity_links,
            "longevity_note": (
                f"Cross-verified bookkeeping combining unmodified {DEFAULT_CURATED_CSV_REL} "
                f"({total_rows} active rows: {total_rows - ecm_rows} across 11 of 12 scenario.json "
                f"hallmarks, 0 for genomic_instability, {ecm_rows} atlas-only ecm_fibrosis) x "
                f"{DEFAULT_CITATION_AUDIT_REL} ({audit_date} screen: {title_screened_total} "
                f"title-screened, {failed_or_unread_total} failed/needs_reading, {no_id_total} "
                f"no_identifier; all 57 displayed grades withheld at E0) with the additive "
                f"2026-12-02 live PubMed dossier study ({dossier_stats['dossier_count']} entries "
                f"backed by {dossier_stats['receipt_count']} HTTP-200 XML receipts + PMC4076149 "
                f"in {DEFAULT_FETCH_RECEIPTS_REL}), the frozen mTOR calibration audit "
                f"({DEFAULT_CALIBRATION_AUDIT_REL}), and the settlement-007 frozen-val "
                f"recalibration and Tanimoto abstention diagnostic ({DEFAULT_RECALIBRATION_AUDIT_REL}). "
                f"Evidence depths remain strictly capped at E3_in_vivo_model (0 E4_human_or_lifespan "
                f"claims) with epigenetic_alterations hard-capped at E1_in_vitro_or_correlative: "
                f"{depth_summary['E3_in_vivo_model']} hallmarks at E3_in_vivo_model and "
                f"{depth_summary['E1_in_vitro_or_correlative']} hallmark at "
                f"E1_in_vitro_or_correlative, all with owner_review_status='pending'. "
                "The 4 virtual_cell_tool_hooks (tahoe-x1, cellgemma, omtx, c2s-scale) are strictly "
                "capped at in_silico_or_synthetic_only and never count toward empirical E1-E4 links."
            ),
            "virtual_cell_tool_hooks": build_virtual_cell_tool_hooks(),
            "gates": [
                (
                    f"All {total_rows} active curated evidence rows in unmodified {DEFAULT_CURATED_CSV_REL} "
                    "remain withheld at displayed grade E0 pending human full-text source-to-claim "
                    f"review ({audit_date} audit in {DEFAULT_CITATION_AUDIT_REL})."
                ),
                (
                    f"All {dossier_stats['dossier_count']} additive primary-source dossier entries "
                    f"in {DEFAULT_DOSSIERS_REL} (backed by {dossier_stats['receipt_count']} live "
                    f"NCBI PubMed XML SHA-256 receipts + PMC4076149 in {DEFAULT_FETCH_RECEIPTS_REL}) "
                    "carry owner_review_status='pending' and e4_claim_allowed=false (bound in "
                    f"non-authorizing {DEFAULT_S06_WORKSHEET_REL})."
                ),
                (
                    "Zero hallmarks claim E4_human_or_lifespan: the 4 historical mouse ITP E4 rows "
                    "in deregulated_nutrient_sensing remain withheld from active E4 display and "
                    "epigenetic_alterations is strictly locked at E1_in_vitro_or_correlative "
                    "(methylation clocks never establish functional tissue recovery)."
                ),
                (
                    f"Frozen-val mTOR recalibration & Tanimoto abstention audit "
                    f"({DEFAULT_RECALIBRATION_AUDIT_REL}, sha256={recal_stats['sha256'][:12]}): "
                    "fitting Platt, 1-parameter Temperature, and PAV Isotonic strictly on the "
                    "untouched 56-row val partition confirms monotone recalibration preserves near-chance "
                    f"external AUROC ({ext_log_u['auroc']['mean']:.4f} Logistic / "
                    f"{ext_hgb_u['auroc']['mean']:.4f} HGB) and collapsed Murphy resolution "
                    f"({ext_log_u['resolution_equal_width']['mean']:.4f} / "
                    f"{ext_hgb_u['resolution_equal_width']['mean']:.4f}), leaving external BSS "
                    f"strictly negative even after Platt reliability reduction "
                    f"({ext_log_u['brier_skill_score']['mean']:+.4f} -> "
                    f"{ext_log_p['brier_skill_score']['mean']:+.4f} Logistic; "
                    f"{ext_hgb_u['brier_skill_score']['mean']:+.4f} -> "
                    f"{ext_hgb_p['brier_skill_score']['mean']:+.4f} HGB). Tanimoto abstention "
                    f"at tau=0.40 abstains {ext_log_tau40['abstention_rate']['mean'] * 100:.1f}% "
                    "of external rows while retained BSS stays negative."
                ),
                (
                    "Four offline_dry_run_fixture virtual_cell_tool_hooks (tahoe-x1, cellgemma, "
                    "omtx, c2s-scale) under examples/settlement-007/virtual-cell-fixtures/ are "
                    "strictly capped at in_silico_or_synthetic_only with "
                    "wet_lab_validation_required=true and clinical_or_therapeutic_authorized=false; "
                    "they never write back to curated_evidence.csv or elevate E1-E4 links."
                ),
                (
                    "Strict non-formulary boundaries remain active: zero cycles, vendors, stacks, "
                    "or ingestion guidance; zero coupling to anagen; retired settlement-004 repos "
                    "stay out of live dependencies; BG-001..015 remain UNRESOLVED, sustainability "
                    "remains not_assessed, physical_flight_ready=false, habitability_assessed=false."
                ),
            ],
            "dependencies": [
                {
                    "on_repo": "habitat-resource-sandbox",
                    "reason": (
                        "Canonical settlement-007 scenario contract, primary stationary-first "
                        "tie-break policy, virtual_cell_tool_hooks schema cap, crewed research "
                        "site profiles, retired-repo lineage, and cross-repository allocation."
                    ),
                },
                {
                    "on_repo": "regen-workbench",
                    "reason": (
                        "Shared active medical-research orchestration and live pure-stdlib "
                        "request validators (regen vc validate / cellgemma validate / omtx "
                        "validate) for offline tahoe-x1, cellgemma, omtx, and c2s-scale "
                        "intake fixtures strictly capped at in_silico_or_synthetic_only."
                    ),
                },
                {
                    "on_repo": "base-editing-evidence",
                    "reason": (
                        "Complementary primary-source evidence-grading, Owner-S3 worksheet, "
                        "and virtual-cell boundary alignment covering genomic_instability "
                        "(0 curated rows in geroscience-compound-atlas)."
                    ),
                },
                {
                    "on_repo": "bioprinting-workbench",
                    "reason": (
                        "Complementary active bio-lab tissue-engineering context for structural "
                        "and extracellular-matrix literature boundaries without clinical claims."
                    ),
                },
                {
                    "on_repo": "uniStemCourseSimulators",
                    "reason": (
                        "Educational STEM curriculum and critical-reading simulator alignment for "
                        "distinguishing correlative biomarkers and surrogate probability scores "
                        "from causal aging interventions."
                    ),
                },
            ],
        }
    )

    errors = contract.validate_contribution(
        contribution, scenario, scenario_sha, repo_root=repo_root, raise_on_error=False
    )
    if errors:
        raise contract.ContractError(
            "built invalid geroscience-compound-atlas settlement-007 contribution: "
            + "; ".join(errors)
        )

    payload_text = contract.canonical_dumps(contribution)
    if claim_hits := check_prohibited_claims(payload_text):
        raise contract.ContractError(
            "built contribution failed prohibited-claims scan: " + "; ".join(claim_hits)
        )
    return contribution


def _cmd_emit(args: argparse.Namespace) -> int:
    try:
        obj = build_contribution(
            scenario_path=Path(args.scenario),
            curated_csv_path=Path(args.curated_csv),
            citation_audit_path=Path(args.citation_audit),
            dossiers_path=Path(args.dossiers),
            fetch_receipts_path=Path(args.fetch_receipts),
            recalibration_audit_path=Path(args.recalibration_audit),
            repo_root=Path(args.repo_root) if args.repo_root else None,
        )
        out_path = Path(args.out)
        contract._check_safe_output_path(out_path)
        payload = contract.canonical_json_bytes(obj)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_bytes(payload)
    except (OSError, contract.ContractError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    print(f"Wrote {out_path} ({len(payload)} bytes, sha256={contract.sha256_bytes(payload)})")
    return 0


def _cmd_check(args: argparse.Namespace) -> int:
    scenario_path = Path(args.scenario)
    out_path = Path(args.out)
    repo_root = Path(args.repo_root)
    curated_csv = Path(args.curated_csv)
    citation_audit = Path(args.citation_audit)
    dossiers = Path(args.dossiers)
    fetch_receipts = Path(args.fetch_receipts)
    recalibration_audit = Path(args.recalibration_audit)
    s06_cal_audit = repo_root / DEFAULT_CALIBRATION_AUDIT_REL
    try:
        contract_raw = CONTRACT_PATH.read_bytes()
        contract_sha = contract.sha256_bytes(contract_raw)
        if len(contract_raw) != EXPECTED_CONTRACT_BYTES or contract_sha != EXPECTED_CONTRACT_SHA256:
            print(
                f"DRIFT: vendored settlement_007_contract.py mismatch "
                f"(bytes={len(contract_raw)}, sha256={contract_sha})",
                file=sys.stderr,
            )
            return 2

        scenario, scenario_sha = contract.load_scenario(scenario_path)
        scenario_raw = scenario_path.read_bytes()
        if len(scenario_raw) != EXPECTED_SCENARIO_BYTES or scenario_sha != EXPECTED_SCENARIO_SHA256:
            print(
                f"DRIFT: vendored scenario.json mismatch "
                f"(bytes={len(scenario_raw)}, sha256={scenario_sha})",
                file=sys.stderr,
            )
            return 2

        if _sha256_lf(curated_csv) != EXPECTED_CURATED_CSV_SHA256_LF:
            print("DRIFT: curated_evidence.csv sha256_lf differs from unmodified pin", file=sys.stderr)
            return 2
        if contract.sha256_file(citation_audit) != EXPECTED_CITATION_AUDIT_SHA256:
            print("DRIFT: citation_audit.json sha256 differs from unmodified pin", file=sys.stderr)
            return 2
        if contract.sha256_file(fetch_receipts) != EXPECTED_FETCH_RECEIPTS_SHA256:
            print("DRIFT: FETCH_RECEIPTS.json sha256 differs from pinned digest", file=sys.stderr)
            return 2
        if contract.sha256_file(dossiers) != EXPECTED_DOSSIERS_SHA256:
            print("DRIFT: DOSSIERS.json sha256 differs from pinned digest", file=sys.stderr)
            return 2
        if contract.sha256_file(s06_cal_audit) != EXPECTED_S06_CAL_AUDIT_SHA256:
            print("DRIFT: settlement-006 calibration_audit.json differs from untouched pin", file=sys.stderr)
            return 2

        fixture_summary = virtual_cell_intake.check_fixtures(repo_root=repo_root)

        rebuilt = build_contribution(
            scenario_path=scenario_path,
            curated_csv_path=curated_csv,
            citation_audit_path=citation_audit,
            dossiers_path=dossiers,
            fetch_receipts_path=fetch_receipts,
            recalibration_audit_path=recalibration_audit,
            repo_root=repo_root,
        )
        rebuilt_bytes = contract.canonical_json_bytes(rebuilt)
        committed_obj, committed_bytes = contract.load_strict_json(out_path)
        if rebuilt_bytes != committed_bytes:
            print(
                f"DRIFT: {out_path} differs from re-emitted bytes "
                f"(committed={contract.sha256_bytes(committed_bytes)}, "
                f"rebuilt={contract.sha256_bytes(rebuilt_bytes)})",
                file=sys.stderr,
            )
            return 2
        if errors := contract.validate_contribution(
            committed_obj, scenario, scenario_sha, repo_root=repo_root, raise_on_error=False
        ):
            print(f"INVALID: {out_path}", file=sys.stderr)
            for err in errors:
                print(f"- {err}", file=sys.stderr)
            return 2
        if claim_hits := check_prohibited_claims(committed_bytes.decode("utf-8")):
            print(f"PROHIBITED CLAIMS: {out_path}", file=sys.stderr)
            for hit in claim_hits:
                print(f"- {hit}", file=sys.stderr)
            return 2
    except (OSError, ValueError, contract.ContractError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2

    print(
        f"OK: contribution={contract.sha256_bytes(committed_bytes)[:12]} "
        f"({len(committed_bytes)} B, tasks={len(committed_obj['tasks'])}, "
        f"links={len(committed_obj['longevity_links'])}, "
        f"hooks={len(committed_obj.get('virtual_cell_tool_hooks', []))}, "
        f"fixtures={len(fixture_summary)})"
    )
    return 0


def build_parser() -> argparse.ArgumentParser:
    """Build the pure-stdlib settlement-007 CLI parser."""
    parser = argparse.ArgumentParser(
        description=(
            "Emit and verify settlement-007 operations-contribution/5 and "
            "virtual-cell intake fixtures for geroscience-compound-atlas."
        )
    )
    sub = parser.add_subparsers(dest="command", required=True)

    def _add_common(p: argparse.ArgumentParser) -> None:
        p.add_argument("--scenario", default=str(DEFAULT_SCENARIO_PATH))
        p.add_argument("--curated-csv", default=str(DEFAULT_CURATED_CSV_PATH))
        p.add_argument("--citation-audit", default=str(DEFAULT_CITATION_AUDIT_PATH))
        p.add_argument("--dossiers", default=str(DEFAULT_DOSSIERS_PATH))
        p.add_argument("--fetch-receipts", default=str(DEFAULT_FETCH_RECEIPTS_PATH))
        p.add_argument("--recalibration-audit", default=str(DEFAULT_RECALIBRATION_AUDIT_PATH))
        p.add_argument("--repo-root", default=str(REPO_ROOT))

    p_emit = sub.add_parser(
        "emit-settlement-007",
        help="Emit canonical examples/settlement-007/operations-contribution.json.",
    )
    p_emit.add_argument("--out", default=str(DEFAULT_OUT_PATH))
    _add_common(p_emit)
    p_emit.set_defaults(func=_cmd_emit)

    p_check = sub.add_parser(
        "check",
        help="Verify pinned contract/scenario/dossiers/recalibration, fixtures, and contribution v5.",
    )
    p_check.add_argument("--out", default=str(DEFAULT_OUT_PATH))
    _add_common(p_check)
    p_check.set_defaults(func=_cmd_check)

    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())

"""Pure-stdlib settlement-004 Operations & Longevity contribution emitter and verifier.

AI-assisted personal hobby and learning prototype for ``geroscience-compound-atlas``.
This repository is a public evidence atlas plus a frozen ChEMBL mTOR fingerprint
bake-off and constrained molecular generator — not a formulary, dosing/cycle/stacking
guide, or medical recommender.

All weekly task hours and settlement-004 operational mappings are synthetic and
illustrative. Curated hallmark counts and citation-audit summaries are computed
directly from ``data/curated/curated_evidence.csv`` (57 active rows after the
2026-10-03 quarantine of 5 invalid rows) and ``src/atlas/data/citation_audit.json``
(2026-10-07 title-level identifier screen integrated on 2026-10-09, under which all
57 currently displayed atlas grades are withheld at E0 pending human full-text
source-to-claim review).
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import sys
from collections import Counter
from pathlib import Path
from typing import Any

if __package__:
    from . import settlement_004_contract as contract
else:
    _THIS_DIR = Path(__file__).resolve().parent
    if str(_THIS_DIR) not in sys.path:
        sys.path.insert(0, str(_THIS_DIR))
    import settlement_004_contract as contract  # type: ignore[no-redef]

REPO_ID = "geroscience-compound-atlas"
ZONE_ID = "medical-research"
EXPECTED_SCENARIO_SHA256 = "a6294aebab8d506ac3039c3cfb3256060952581cf8ce54d9908264246b12846b"
EXPECTED_CONTRACT_SHA256 = "79caca0e4e5c874382bf08ba822a8ce6b73cd934e2cd99ef1244705afa416a47"

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_SCENARIO_PATH = REPO_ROOT / "examples" / "settlement-004" / "scenario.json"
DEFAULT_OUT_PATH = REPO_ROOT / "examples" / "settlement-004" / "operations-contribution.json"
DEFAULT_CURATED_CSV_PATH = REPO_ROOT / "data" / "curated" / "curated_evidence.csv"
DEFAULT_CITATION_AUDIT_PATH = REPO_ROOT / "src" / "atlas" / "data" / "citation_audit.json"

GENERATED_BY = (
    "python3 -B src/atlas/settlement_004.py emit-settlement-004 "
    "--out examples/settlement-004/operations-contribution.json"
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

# Mapping from atlas curated CSV hallmark slugs to scenario.json López-Otín (2023) slugs.
# Note: ``ecm_fibrosis`` (2 active rows) is an atlas-specific slug outside the 12-hallmark
# scenario vocabulary; ``genomic_instability`` has 0 curated rows in this repository.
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

# Historical E4 rows (mouse ITP lifespan) are intentionally capped at E3_in_vivo_model
# because the 2026-10-09 atlas overlay withholds all active displayed grades at E0
# pending full-text source-to-claim review and no human clinical longevity outcome exists.
CAPPED_DEPTH_BY_CURATOR_GRADE: dict[str, str] = {
    "E0": "E0_hypothesis_or_slogan",
    "E1": "E1_in_vitro_or_correlative",
    "E2": "E2_target_engagement",
    "E3": "E3_in_vivo_model",
    "E4": "E3_in_vivo_model",
}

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

HALLMARK_LINK_SPECS: dict[str, dict[str, str]] = {
    "deregulated_nutrient_sensing": {
        "atlas_slug": "nutrient_sensing",
        "link_slug": "deregulated-nutrient-sensing-literature",
        "source_ref": "REPORT.md",
        "context": (
            "mTOR (rapamycin), AMPK (metformin, berberine), SGLT2 (canagliflozin), "
            "alpha-glucosidase (acarbose), 17alpha-estradiol, and NAD+-precursor literature "
            "(4 historical catalog_grade=E4 mouse ITP lifespan rows, capped at E3_in_vivo_model "
            "because the 2026-10-09 display overlay withholds E4 pending full-text source-to-claim "
            "review and no human clinical longevity outcome is established; 2 earlier rows were "
            "quarantined on 2026-10-03). Also tracks the 2026-10-09 primary-source rapamycin "
            "selectivity review and the frozen 561-compound ChEMBL mTOR (CHEMBL2842) benchmark, "
            "whose fixed classifiers failed 2026-10-04 external validation (HGB AUROC 0.467-0.478) "
            "and remain unqualified for compound prioritization."
        ),
    },
    "cellular_senescence": {
        "atlas_slug": "cellular_senescence",
        "link_slug": "cellular-senescence-literature",
        "source_ref": "src/atlas/data/citation_audit.json",
        "context": (
            "Senolytic and SASP-modulator literature (fisetin, dasatinib, quercetin, navitoclax, "
            "rapamycin, curcumin, trametinib). Only 1/9 active rows (fisetin, PMID:30279143, "
            "curator_grade=E3) passed the 2026-10-07 title screen as on_topic; 8/9 rows (including "
            "D+Q PMID:28826136) resolved to unrelated titles and require citation replacement and "
            "human full-text verification. No dosing, protocol, or clinical efficacy claims."
        ),
    },
    "mitochondrial_dysfunction": {
        "atlas_slug": "mitochondrial_dysfunction",
        "link_slug": "mitochondrial-dysfunction-literature",
        "source_ref": "REPORT.md",
        "context": (
            "Mitophagy, complex I, and bioenergetic literature (urolithin A, metformin, "
            "resveratrol, nicotinamide riboside, NMN, 17alpha-estradiol, berberine, quercetin), "
            "with 4/9 active rows resolving on_topic at title level (3 curator-E3 in vivo, 1 "
            "curator-E2 human biomarker pilot) and 5/9 failing or needing reading, plus 2026-10-09 "
            "primary-source SS-31, MOTS-c, and SLU-PP-915 feasibility/comparator audits (no "
            "validated oral delivery or human longevity benefit claimed)."
        ),
    },
    "disabled_macroautophagy": {
        "atlas_slug": "autophagy",
        "link_slug": "disabled-macroautophagy-literature",
        "source_ref": "src/atlas/data/citation_audit.json",
        "context": (
            "Autophagic and mitophagic flux literature (spermidine, urolithin A, rapamycin, "
            "metformin, resveratrol, berberine, fisetin). 2/7 active rows (spermidine "
            "PMID:27841876 and urolithin A PMID:27400265, both curator_grade=E3) resolved "
            "on_topic at title level; 5/7 failed the 2026-10-07 screen (4 title_unrelated, "
            "1 not_found). No clinical or protocol claims."
        ),
    },
    "chronic_inflammation": {
        "atlas_slug": "chronic_inflammation",
        "link_slug": "chronic-inflammation-literature",
        "source_ref": "src/atlas/data/citation_audit.json",
        "context": (
            "SASP and inflammaging cytokine literature (fisetin, dasatinib, quercetin, metformin, "
            "17alpha-estradiol, curcumin; 2 earlier acarbose/canagliflozin rows were quarantined "
            "on 2026-10-03). Only 1/6 active rows (fisetin PMID:30279143, curator_grade=E3) "
            "resolved on_topic at title level (SASP detail not in title); 4/6 are title_unrelated "
            "and 1/6 needs_reading."
        ),
    },
    "stem_cell_exhaustion": {
        "atlas_slug": "stem_cell_exhaustion",
        "link_slug": "stem-cell-exhaustion-literature",
        "source_ref": "src/atlas/data/citation_audit.json",
        "context": (
            "Aged stem-cell pool preservation literature (nicotinamide riboside, rapamycin, "
            "navitoclax; 1 earlier NMN neural stem-cell row was quarantined on 2026-10-03). Only "
            "1/3 active rows (nicotinamide riboside PMID:27127236, curator_grade=E3) resolved "
            "on_topic at title level; 2/3 are title_unrelated."
        ),
    },
    "dysbiosis": {
        "atlas_slug": "dysbiosis",
        "link_slug": "dysbiosis-literature",
        "source_ref": "src/atlas/data/citation_audit.json",
        "context": (
            "Single-edge thin coverage (1 active row only): acarbose murine gut-microbiome and "
            "fecal short-chain-fatty-acid remodeling under study-specific mouse diet conditions "
            "(PMID:31195972 and PMID:30728281; historical catalog_grade=E3, title-screened "
            "on_topic, withheld at E0 pending full-text review). Does not establish a general "
            "mechanism or human longevity effect."
        ),
    },
    "loss_of_proteostasis": {
        "atlas_slug": "proteostasis",
        "link_slug": "loss-of-proteostasis-literature",
        "source_ref": "src/atlas/data/citation_audit.json",
        "context": (
            "Thin 2-row coverage (spermidine eIF5A translation and rapamycin chaperone/UPR rows, "
            "historical curator grades E2-E3) downgraded to E0_hypothesis_or_slogan because 0/2 "
            "citations passed the 2026-10-07 identifier audit (1 PMID not_found, 1 "
            "title_unrelated to proteostasis); requires human citation replacement and paper read."
        ),
    },
    "altered_intercellular_communication": {
        "atlas_slug": "intercellular_communication",
        "link_slug": "altered-intercellular-communication-literature",
        "source_ref": "src/atlas/data/citation_audit.json",
        "context": (
            "Sparse 3-row coverage (spermidine immune synapse, dasatinib EPHA2 binding, and "
            "BPC-157 gray-market copy; historical curator grades E0-E2) downgraded to "
            "E0_hypothesis_or_slogan because 0/3 rows passed the 2026-10-07 audit (1 "
            "title_unrelated, 1 chembl_not_found HTTP 404, 1 no_identifier vendor claim)."
        ),
    },
    "telomere_attrition": {
        "atlas_slug": "telomere_attrition",
        "link_slug": "telomere-attrition-literature",
        "source_ref": "src/atlas/data/citation_audit.json",
        "context": (
            "Low-evidence, slogan-dominated 2-row coverage (Epitalon only; historical curator "
            "grades E0-E1) downgraded to E0_hypothesis_or_slogan because 0/2 rows passed as "
            "on_topic in the 2026-10-07 audit (1 needs_reading mouse study whose title does not "
            "show the recorded human fibroblast telomerase claim; 1 no_identifier gray-market "
            "vendor claim). Lacks replicated mammalian lifespan proof."
        ),
    },
    "epigenetic_alterations": {
        "atlas_slug": "epigenetic_alteration",
        "link_slug": "epigenetic-alterations-literature",
        "source_ref": "src/atlas/data/citation_audit.json",
        "context": (
            "Single-row correlative biomarker entry only (metformin PBMC methylation-clock "
            "acceleration note; historical curator grade E1) downgraded to "
            "E0_hypothesis_or_slogan because its sole citation failed the 2026-10-07 audit as "
            "title_unrelated; methylation-clock shifts are correlative markers and are never "
            "treated as functional proof of rejuvenation."
        ),
    },
}


def _sha256_lf(path: Path) -> str:
    """Return SHA-256 digest of ``path`` after CRLF->LF normalization (matches audit manifest)."""
    normalized = path.read_bytes().replace(b"\r\n", b"\n")
    return hashlib.sha256(normalized).hexdigest()


def _format_counter(counts: Counter[str], order: tuple[str, ...] | None = None) -> str:
    keys = [k for k in order if counts.get(k)] if order else sorted(counts)
    return ", ".join(f"{counts[k]}x {k}" for k in keys if counts[k])


def load_curated_hallmark_stats(
    curated_csv_path: Path = DEFAULT_CURATED_CSV_PATH,
    citation_audit_path: Path = DEFAULT_CITATION_AUDIT_PATH,
) -> dict[str, Any]:
    """Load and cross-verify curated evidence rows against the 2026-10-07 citation audit."""
    audit_obj, _ = contract.load_strict_json(citation_audit_path)
    if not isinstance(audit_obj, dict) or audit_obj.get("schema_version") != 1:
        raise contract.OperationsError(f"unsupported citation audit schema: {citation_audit_path}")
    if audit_obj.get("scope") != "identifier_titles_only":
        raise contract.OperationsError(f"unexpected citation audit scope: {citation_audit_path}")

    table_meta = audit_obj.get("inputs", {}).get("table", {})
    expected_csv_sha = table_meta.get("sha256_lf")
    actual_csv_sha = _sha256_lf(curated_csv_path)
    if expected_csv_sha != actual_csv_sha:
        raise contract.OperationsError(
            f"curated_evidence.csv sha256_lf mismatch against citation_audit.json: "
            f"expected {expected_csv_sha}, got {actual_csv_sha}"
        )

    with curated_csv_path.open("r", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))

    if len(rows) != table_meta.get("rows"):
        raise contract.OperationsError(
            f"curated_evidence.csv row count {len(rows)} != audit manifest {table_meta.get('rows')}"
        )

    records = audit_obj.get("records", [])
    if len(records) != len(rows):
        raise contract.OperationsError(
            f"citation_audit.json record count {len(records)} != curated rows {len(rows)}"
        )

    audit_by_line: dict[int, dict[str, Any]] = {}
    for rec in records:
        if rec.get("claim_support_status") != "unreviewed":
            raise contract.OperationsError("citation_audit.json must keep all claims unreviewed")
        line_no = rec["source_row_line"]
        if line_no in audit_by_line:
            raise contract.OperationsError(f"duplicate source_row_line {line_no} in citation audit")
        audit_by_line[line_no] = rec

    per_atlas: dict[str, dict[str, Any]] = {}
    overall_categories: Counter[str] = Counter()

    for line_no, row in enumerate(rows, start=2):
        rec = audit_by_line.get(line_no)
        if rec is None:
            raise contract.OperationsError(f"missing citation audit entry for CSV line {line_no}")
        slug = row["hallmark"].strip()
        if slug not in ATLAS_TO_SCENARIO_HALLMARK and slug not in ATLAS_ONLY_HALLMARKS:
            raise contract.OperationsError(f"unmapped hallmark slug in curated CSV: {slug!r}")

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
            raise contract.OperationsError(f"invalid curator_grade {c_grade!r} at line {line_no}")

        bucket["active_rows"] += 1
        bucket["curator_grades"][c_grade] += 1
        bucket["catalog_grades"][cat_grade] += 1
        bucket["audit_categories"][category] += 1
        overall_categories[category] += 1
        if category in TITLE_SCREENED_CATEGORIES:
            bucket["title_screened_curator_grades"][c_grade] += 1

    return {
        "audit_date": audit_obj["audit_date"],
        "total_active_rows": len(rows),
        "overall_categories": overall_categories,
        "per_atlas_hallmark": per_atlas,
    }


def _derive_evidence_depth(bucket: dict[str, Any]) -> str:
    """Deterministically assign honest evidence_depth from audit-screened curated rows."""
    screened: Counter[str] = bucket["title_screened_curator_grades"]
    if not screened:
        return "E0_hypothesis_or_slogan"
    highest = max(screened.keys(), key=lambda g: CURATOR_GRADE_ORDER[g])
    return CAPPED_DEPTH_BY_CURATOR_GRADE[highest]


def build_contribution(
    scenario_path: Path = DEFAULT_SCENARIO_PATH,
    curated_csv_path: Path = DEFAULT_CURATED_CSV_PATH,
    citation_audit_path: Path = DEFAULT_CITATION_AUDIT_PATH,
    repo_root: Path | None = REPO_ROOT,
) -> dict[str, Any]:
    """Build geroscience-compound-atlas's canonical operations-contribution/2 object."""
    scenario, scenario_sha = contract.load_scenario(scenario_path)
    stats = load_curated_hallmark_stats(curated_csv_path, citation_audit_path)
    per_atlas = stats["per_atlas_hallmark"]
    audit_date = stats["audit_date"]
    total_rows = stats["total_active_rows"]
    overall_cats: Counter[str] = stats["overall_categories"]

    curated_scenario_hallmarks = sorted(HALLMARK_LINK_SPECS.keys())
    crewed_sites = sorted(CREWED_RESEARCH_SITES)

    tasks: list[dict[str, Any]] = [
        {
            "task_id": f"{REPO_ID}:evidence-edge-citation-audit-verification",
            "title": "Automated evidence-edge and citation-audit provenance verification",
            "zone_id": ZONE_ID,
            "site_ids": list(crewed_sites),
            "required_skills": ["data_review_evidence"],
            "safety_class": "S0_software_only",
            "hours_per_week": "2.5",
            "status": "declared_assumption",
            "source_ref": "src/atlas/data/citation_audit.json",
            "longevity_hallmarks": list(curated_scenario_hallmarks),
        },
        {
            "task_id": f"{REPO_ID}:frozen-mtor-benchmark-regression-audit",
            "title": "Frozen ChEMBL mTOR fingerprint benchmark regression and applicability audit",
            "zone_id": ZONE_ID,
            "site_ids": list(crewed_sites),
            "required_skills": ["data_review_evidence"],
            "safety_class": "S0_software_only",
            "hours_per_week": "2",
            "status": "declared_assumption",
            "source_ref": "REPORT.md",
            "longevity_hallmarks": ["deregulated_nutrient_sensing", "disabled_macroautophagy"],
        },
        {
            "task_id": f"{REPO_ID}:human-evidence-grade-claim-adjudication",
            "title": "Human E0-E4 evidence-grade, citation replacement, and claim-boundary adjudication",
            "zone_id": ZONE_ID,
            "site_ids": list(crewed_sites),
            "required_skills": ["data_review_evidence"],
            "safety_class": "S3_crew_judgement_only",
            "hours_per_week": "2",
            "status": "declared_assumption",
            "source_ref": "REPORT.md",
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
    for scenario_hallmark in curated_scenario_hallmarks:
        spec = HALLMARK_LINK_SPECS[scenario_hallmark]
        atlas_slug = spec["atlas_slug"]
        bucket = per_atlas.get(atlas_slug)
        if bucket is None or bucket["active_rows"] <= 0:
            raise contract.OperationsError(
                f"expected active curated rows for atlas slug {atlas_slug!r}"
            )
        depth = _derive_evidence_depth(bucket)
        active_n = bucket["active_rows"]
        archived_n = ARCHIVED_REPORT_COUNTS[atlas_slug]
        row_noun = "row" if active_n == 1 else "rows"
        count_clause = (
            f"{active_n} active curated {row_noun} in data/curated/curated_evidence.csv"
            if active_n == archived_n
            else (
                f"{active_n} active curated {row_noun} in data/curated/curated_evidence.csv "
                f"(archived Phase 0-4 REPORT.md table listed {archived_n})"
            )
        )
        curator_str = _format_counter(bucket["curator_grades"], grade_order)
        audit_str = _format_counter(bucket["audit_categories"], cat_order)
        description = (
            f"{count_clause}; historical curator grades: {curator_str}; "
            f"{audit_date} title-screen audit: {audit_str} (all active displayed atlas grades "
            f"withheld at E0 pending human full-text source-to-claim review). {spec['context']}"
        )
        longevity_links.append(
            {
                "link_id": f"{REPO_ID}:{spec['link_slug']}",
                "hallmarks": [scenario_hallmark],
                "approach": "pharmacological",
                "evidence_level": "literature_evidence_only",
                "evidence_depth": depth,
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
                "geroscience-compound-atlas (settlement-004). This repository is a public "
                "evidence atlas plus a frozen ChEMBL mTOR fingerprint benchmark and constrained "
                "molecular generator — not a formulary, medical recommender, or dosing/cycle/"
                "stacking/vendor guide. All weekly task hours and longevity links are synthetic "
                "and illustrative. All 57 active curated atlas rows currently have displayed "
                "grades withheld at E0 pending human full-text source-to-claim verification "
                "(2026-10-07/10-09 citation audit), and the frozen mTOR classifiers failed "
                "2026-10-04 public-data external validation and are unqualified for compound "
                "prioritization. No aging-reversal, clinical, wet-lab, habitation, or flight "
                "readiness is claimed; BG-001..015 remain UNRESOLVED, sustainability remains "
                "not_assessed, physical_flight_ready remains false, and habitability_assessed "
                "remains false."
            ),
            "tasks": tasks,
            "capabilities": [],
            "longevity_links": longevity_links,
            "longevity_note": (
                f"Curated evidence bookkeeping across {total_rows} active rows in "
                f"data/curated/curated_evidence.csv (after quarantining 5 invalid rows from the "
                f"original 62-row pre-repair CSV on 2026-10-03): {total_rows - ecm_rows} rows "
                f"map onto 11 of the 12 scenario.json hallmarks (0 rows for genomic_instability) "
                f"and {ecm_rows} rows map onto the atlas-specific ecm_fibrosis slug outside the "
                f"12-hallmark scenario vocabulary. Under the {audit_date} identifier audit "
                f"({title_screened_total} title-screened on_topic/on_topic_label_differs, "
                f"{failed_or_unread_total} title_unrelated/not_found/chembl_not_found/"
                f"needs_reading, {no_id_total} no_identifier vendor claims), all 57 displayed "
                "grades are withheld at E0 pending human full-text paper review. Accordingly, "
                "7 hallmarks with at least one title-screened on_topic curator-E3/E4 row are "
                "capped at E3_in_vivo_model (never E4_human_or_lifespan while E4 is withheld "
                "and no human clinical longevity outcome exists), and 4 hallmarks with 0 "
                "title-screened on_topic rows (altered_intercellular_communication, "
                "epigenetic_alterations, loss_of_proteostasis, telomere_attrition) are honestly "
                "downgraded to E0_hypothesis_or_slogan."
            ),
            "gates": [
                (
                    f"All {total_rows} active curated evidence rows in data/curated/"
                    "curated_evidence.csv currently have displayed grades withheld at E0 pending "
                    f"human full-text source-to-claim review ({audit_date} citation audit in "
                    f"src/atlas/data/citation_audit.json: {failed_or_unread_total} failed or "
                    f"needs_reading, {title_screened_total} title-level only, {no_id_total} "
                    "no_identifier vendor claims)."
                ),
                (
                    "No hallmark in this contribution is promoted to E4_human_or_lifespan: the 4 "
                    "historical mouse ITP E4 rows in deregulated_nutrient_sensing do not pass "
                    "the active dashboard E4 preset and do not establish human longevity outcomes."
                ),
                (
                    "Frozen ChEMBL mTOR classifiers (CHEMBL2842, 561 compounds) failed 2026-10-04 "
                    "public-data external validation (pooled Brier worse than prevalence baseline; "
                    "HGB AUROC 0.467-0.478) and are unqualified for compound prioritization; "
                    "generated structures remain in-silico surrogate artifacts only."
                ),
                (
                    "Strict non-formulary boundaries remain active: no doses, cycles, vendors, "
                    "stacks, ingestion guidance, or claims that methylation clocks, QED scores, "
                    "or surrogate probabilities prove rejuvenation or efficacy."
                ),
                (
                    "BG-001..015 remain UNRESOLVED, sustainability remains not_assessed, "
                    "physical_flight_ready remains false, and habitability_assessed remains "
                    "false; owner review pending (AI-assisted personal hobby and learning project)."
                ),
            ],
            "dependencies": [
                {
                    "on_repo": "habitat-resource-sandbox",
                    "reason": (
                        "Canonical settlement-004 scenario contract, crewed research site "
                        "profiles, and cross-repository operations allocation."
                    ),
                },
                {
                    "on_repo": "regen-benchmark-kit",
                    "reason": (
                        "Shared leak-free benchmark discipline and negative-control standards "
                        "across medical-research repositories."
                    ),
                },
                {
                    "on_repo": "senescence-module-score",
                    "reason": (
                        "Complementary transcriptomic senescence-module scoring context for "
                        "cellular_senescence literature review without treating biomarker scores "
                        "as rejuvenation."
                    ),
                },
                {
                    "on_repo": "senolytic-likeness-screen",
                    "reason": (
                        "Complementary cheminformatics screening context alongside the atlas "
                        "cellular_senescence curated edges and mTOR negative external validation."
                    ),
                },
            ],
        }
    )

    errors = contract.validate_contribution(
        contribution, scenario, scenario_sha, repo_root=repo_root
    )
    if errors:
        raise contract.OperationsError(
            "built invalid geroscience-compound-atlas contribution: " + "; ".join(errors)
        )
    return contribution


def _cmd_emit(args: argparse.Namespace) -> int:
    try:
        obj = build_contribution(
            scenario_path=Path(args.scenario),
            curated_csv_path=Path(args.curated_csv),
            citation_audit_path=Path(args.citation_audit),
            repo_root=Path(args.repo_root) if args.repo_root else None,
        )
        out_path = Path(args.out)
        contract._check_safe_output_path(out_path)
        payload = contract.canonical_json_bytes(obj)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_bytes(payload)
    except (OSError, contract.OperationsError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    print(f"Wrote {out_path} ({len(payload)} bytes, sha256={contract.sha256_bytes(payload)})")
    return 0


def _cmd_check(args: argparse.Namespace) -> int:
    scenario_path = Path(args.scenario)
    out_path = Path(args.out)
    repo_root = Path(args.repo_root)
    try:
        scenario, scenario_sha = contract.load_scenario(scenario_path)
        if scenario_sha != EXPECTED_SCENARIO_SHA256:
            print(
                f"DRIFT: vendored scenario SHA-256 {scenario_sha} != pinned "
                f"{EXPECTED_SCENARIO_SHA256}",
                file=sys.stderr,
            )
            return 2
        rebuilt = build_contribution(
            scenario_path=scenario_path,
            curated_csv_path=Path(args.curated_csv),
            citation_audit_path=Path(args.citation_audit),
            repo_root=repo_root,
        )
        rebuilt_bytes = contract.canonical_json_bytes(rebuilt)
        committed_obj, committed_bytes = contract.load_strict_json(out_path)
    except (OSError, contract.OperationsError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2

    if rebuilt_bytes != committed_bytes:
        print(
            f"DRIFT: {out_path} differs from re-emitted bytes "
            f"(committed={contract.sha256_bytes(committed_bytes)}, "
            f"rebuilt={contract.sha256_bytes(rebuilt_bytes)})",
            file=sys.stderr,
        )
        return 2

    if errors := contract.validate_contribution(
        committed_obj, scenario, scenario_sha, repo_root=repo_root
    ):
        print(f"INVALID: {out_path}", file=sys.stderr)
        for err in errors:
            print(f"- {err}", file=sys.stderr)
        return 2

    print(
        f"OK: {out_path} (repo={committed_obj['repo']}, zone={committed_obj['zone_id']}, "
        f"tasks={len(committed_obj['tasks'])}, capabilities={len(committed_obj['capabilities'])}, "
        f"longevity_links={len(committed_obj['longevity_links'])}, "
        f"bytes={len(committed_bytes)}, sha256={contract.sha256_bytes(committed_bytes)[:12]})"
    )
    return 0


def build_parser() -> argparse.ArgumentParser:
    """Build the pure-stdlib settlement-004 CLI parser."""
    parser = argparse.ArgumentParser(
        description=(
            "Emit and verify the settlement-004 operations-contribution/2 artifact "
            "for geroscience-compound-atlas."
        )
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_emit = sub.add_parser(
        "emit-settlement-004",
        help="Emit canonical examples/settlement-004/operations-contribution.json.",
    )
    p_emit.add_argument("--out", default=str(DEFAULT_OUT_PATH))
    p_emit.add_argument("--scenario", default=str(DEFAULT_SCENARIO_PATH))
    p_emit.add_argument("--curated-csv", default=str(DEFAULT_CURATED_CSV_PATH))
    p_emit.add_argument("--citation-audit", default=str(DEFAULT_CITATION_AUDIT_PATH))
    p_emit.add_argument("--repo-root", default=str(REPO_ROOT))
    p_emit.set_defaults(func=_cmd_emit)

    p_check = sub.add_parser(
        "check",
        help="Verify vendored scenario pin, byte-exact contribution, and repo source_refs.",
    )
    p_check.add_argument("--out", default=str(DEFAULT_OUT_PATH))
    p_check.add_argument("--scenario", default=str(DEFAULT_SCENARIO_PATH))
    p_check.add_argument("--curated-csv", default=str(DEFAULT_CURATED_CSV_PATH))
    p_check.add_argument("--citation-audit", default=str(DEFAULT_CITATION_AUDIT_PATH))
    p_check.add_argument("--repo-root", default=str(REPO_ROOT))
    p_check.set_defaults(func=_cmd_check)

    return parser


def main(argv: list[str] | None = None) -> int:
    """CLI entry point."""
    args = build_parser().parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())

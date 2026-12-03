"""Pure-stdlib virtual-cell dry-run request intake emitter for geroscience-compound-atlas.

AI-assisted personal hobby and learning prototype (``settlement-007``).
Reads unmodified ``data/curated/curated_evidence.csv``,
``data/interim/pubchem_cache.json``, ``data/interim/chembl_cache.json``, and
``docs/mtor-calibration-audit-2026-12-02/calibration_audit.json`` strictly
read-only to emit four deterministic, strictly ``in_silico_or_synthetic_only``
dry-run request fixtures under ``examples/settlement-007/virtual-cell-fixtures/``:

1. ``tahoe-x1-geroscience-intake.json`` (``tahoe-x1-request/1``)
2. ``cellgemma-geroscience-intake.json`` (``cellgemma-perturbation-request/1``)
3. ``omtx-mtor-lula-intake.json`` (``omtx-screen-request/1``)
4. ``c2s-scale-geroscience-intake.json`` (``c2s-scale-request/1``)

All fixtures are anchored to real curated atlas compounds and targets
(``MTOR``/``CHEMBL2842`` Rapamycin, ``SRC`` Dasatinib, ``BCL2`` Navitoclax,
``PRKAA1`` Metformin, ``EP300`` Spermidine) plus the frozen scaffold-split
high-confidence false-positive negative control ``CHEMBL575929``
(``predicted_prob=0.9997``, ``true_pchembl=5.22``).

Epistemic & security boundaries:
- Pure Python standard library only (Python 3.11 + 3.12 compatible).
- Zero network calls, zero credential reads, zero ``/workspace/`` or
  ``/home/vscode/`` host paths in emitted JSON.
- Strictly ``in_silico_or_synthetic_only``: never modifies
  ``data/curated/curated_evidence.csv``, never promotes any hallmark grade,
  and makes no wet-lab protocol, formulary, or clinical claim.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path
from typing import Any

REPO_ID = "geroscience-compound-atlas"
REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT_DIR_REL = "/".join(("examples", "settlement-007", "virtual-cell-fixtures"))
DEFAULT_CURATED_CSV_REL = "/".join(("data", "curated", "curated_evidence.csv"))
DEFAULT_PUBCHEM_CACHE_REL = "/".join(("data", "interim", "pubchem_cache.json"))
DEFAULT_CHEMBL_CACHE_REL = "/".join(("data", "interim", "chembl_cache.json"))
DEFAULT_CAL_AUDIT_REL = "/".join(
    ("docs", "mtor-calibration-audit-2026-12-02", "calibration_audit.json")
)

# Human mTOR FRB reference fragment (CHEMBL2842 / UniProt P42345 residues 2025-2113).
MTOR_FRB_REFERENCE_SEQUENCE = (
    "EMWHEGLEEASRLYFGERNVKGMFEVLEPLHAMMERGPQTLKETSFNQAYGRDLMEAQEWCRKYMKSGNVKDLTQAWDLYYHVFRRISK"
)

ANCHOR_COMPOUND_SPECS: tuple[dict[str, Any], ...] = (
    {
        "compound_name": "Rapamycin",
        "cache_key": "rapamycin",
        "target_symbol": "MTOR",
        "target_id": "CHEMBL2842",
        "expected_chembl_id": "CHEMBL413",
        "synthetic_concentration_uM": 0.1,
        "role": "MTOR_CHEMBL2842_allosteric_reference_comparator",
    },
    {
        "compound_name": "Dasatinib",
        "cache_key": "dasatinib",
        "target_symbol": "SRC",
        "target_id": "CHEMBL2814",
        "expected_chembl_id": "CHEMBL1421",
        "synthetic_concentration_uM": 0.25,
        "role": "SRC_CHEMBL2814_multi_kinase_promiscuity_comparator",
    },
    {
        "compound_name": "Navitoclax",
        "cache_key": "navitoclax",
        "target_symbol": "BCL2",
        "target_id": "CHEMBL444141",
        "expected_chembl_id": "CHEMBL443684",
        "synthetic_concentration_uM": 1.0,
        "role": "BCL2_BCL2L1_senolysis_and_thrombocytopenia_boundary_comparator",
    },
    {
        "compound_name": "Metformin",
        "cache_key": "metformin",
        "target_symbol": "PRKAA1",
        "target_id": "CHEMBL376",
        "expected_chembl_id": "CHEMBL1431",
        "synthetic_concentration_uM": 100.0,
        "role": "PRKAA1_AMPK_complex_I_comparator",
    },
    {
        "compound_name": "Spermidine",
        "cache_key": "spermidine",
        "target_symbol": "EP300",
        "target_id": "CHEMBL1201509",
        "expected_chembl_id": "CHEMBL19612",
        "synthetic_concentration_uM": 50.0,
        "role": "EP300_macroautophagy_eIF5A_comparator",
    },
)

FIXTURE_FILENAMES: tuple[str, ...] = (
    "tahoe-x1-geroscience-intake.json",
    "cellgemma-geroscience-intake.json",
    "omtx-mtor-lula-intake.json",
    "c2s-scale-geroscience-intake.json",
)

_FORBIDDEN_HOST_TOKENS: tuple[str, ...] = (
    "/" + "workspace" + "/",
    "/" + "home" + "/" + "vscode" + "/",
)


def _canonical_json_bytes(obj: Any) -> bytes:
    return (
        json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False) + "\n"
    ).encode("utf-8")


def _sha256_bytes(blob: bytes) -> str:
    return hashlib.sha256(blob).hexdigest()


def _check_no_host_paths(text: str, label: str) -> None:
    for token in _FORBIDDEN_HOST_TOKENS:
        if token in text:
            raise ValueError(f"{label} must not contain host path token {token!r}")


def _check_safe_output_path(path: Path) -> None:
    if path.is_symlink() or any(p.is_symlink() for p in path.parents):
        raise ValueError(f"refusing to write through symlink path: {path}")


def load_curated_anchors(repo_root: Path = REPO_ROOT) -> dict[str, Any]:
    """Load and cross-verify real compound/target anchors and CHEMBL575929 read-only."""
    curated_path = repo_root / DEFAULT_CURATED_CSV_REL
    pubchem_path = repo_root / DEFAULT_PUBCHEM_CACHE_REL
    chembl_path = repo_root / DEFAULT_CHEMBL_CACHE_REL
    cal_path = repo_root / DEFAULT_CAL_AUDIT_REL

    with curated_path.open("r", encoding="utf-8", newline="") as fh:
        curated_rows = list(csv.DictReader(fh))
    pubchem_cache = json.loads(pubchem_path.read_text(encoding="utf-8"))
    chembl_cache = json.loads(chembl_path.read_text(encoding="utf-8"))
    cal_audit = json.loads(cal_path.read_text(encoding="utf-8"))

    molecules_by_inchikey = chembl_cache.get("molecules", {})
    anchors: dict[str, dict[str, Any]] = {}

    for spec in ANCHOR_COMPOUND_SPECS:
        name = spec["compound_name"]
        target_sym = spec["target_symbol"]
        target_id = spec["target_id"]
        matching = [
            r
            for r in curated_rows
            if r.get("compound_name", "").strip() == name
            and r.get("target_symbol", "").strip() == target_sym
            and r.get("target_id", "").strip() == target_id
        ]
        if not matching:
            raise ValueError(
                f"curated_evidence.csv missing expected anchor ({name}, {target_sym}, {target_id})"
            )
        inchikey = matching[0]["inchikey"].strip()
        pub_entry = pubchem_cache.get(spec["cache_key"])
        if not isinstance(pub_entry, dict) or pub_entry.get("inchikey") != inchikey:
            raise ValueError(
                f"pubchem_cache.json entry for {name!r} does not match curated InChIKey {inchikey!r}"
            )
        smiles = str(pub_entry["canonical_smiles"]).strip()
        if not smiles:
            raise ValueError(f"missing canonical_smiles for {name!r} in pubchem_cache.json")

        chembl_entry = molecules_by_inchikey.get(inchikey)
        chembl_id = (
            chembl_entry.get("molecule_chembl_id")
            if isinstance(chembl_entry, dict)
            else chembl_entry
        )
        if chembl_id != spec["expected_chembl_id"]:
            raise ValueError(
                f"chembl_cache.json molecule_chembl_id for {name!r} expected "
                f"{spec['expected_chembl_id']!r}, got {chembl_id!r}"
            )

        anchors[name] = {
            "name": name,
            "inchikey": inchikey,
            "smiles": smiles,
            "chembl_id": chembl_id,
            "target_symbol": target_sym,
            "target_id": target_id,
            "synthetic_concentration_uM": float(spec["synthetic_concentration_uM"]),
            "role": spec["role"],
            "curated_row_count": len(matching),
        }

    spotlight = cal_audit.get("high_score_false_positive_audit", {}).get("chembl575929_spotlight")
    if not isinstance(spotlight, dict) or spotlight.get("molecule_chembl_id") != "CHEMBL575929":
        raise ValueError("calibration_audit.json missing CHEMBL575929 spotlight entry")

    fp_smiles = str(spotlight["canonical_smiles"]).strip()
    if not fp_smiles:
        raise ValueError("calibration_audit.json CHEMBL575929 missing canonical_smiles")

    return {
        "compounds": anchors,
        "chembl575929": {
            "molecule_chembl_id": "CHEMBL575929",
            "inchikey": str(spotlight["inchikey"]),
            "smiles": fp_smiles,
            "predicted_prob": float(spotlight["predicted_prob"]),
            "true_pchembl": float(spotlight["true_pchembl"]),
            "nearest_training_tanimoto": float(spotlight["nearest_training_tanimoto"]),
        },
        "curated_csv_rows": len(curated_rows),
    }


def build_virtual_cell_fixtures(repo_root: Path = REPO_ROOT) -> dict[str, dict[str, Any]]:
    """Build all four canonical dry-run virtual-cell request fixtures read-only."""
    data = load_curated_anchors(repo_root)
    c = data["compounds"]
    fp = data["chembl575929"]

    cell_context = {
        "cell_type": "primary_human_dermal_fibroblast",
        "donor_or_line_id": "geroscience-primary-non-cancer-comparator-panel",
        "species": "Homo sapiens",
        "tissue": "adult_human_dermis_and_adipose_explant_context",
    }

    tahoe_compounds: list[dict[str, Any]] = []
    for spec in ANCHOR_COMPOUND_SPECS:
        item = c[spec["compound_name"]]
        tahoe_compounds.append(
            {
                "chembl_id": item["chembl_id"],
                "dose_uM": item["synthetic_concentration_uM"],
                "name": item["name"],
                "role": item["role"],
                "smiles": item["smiles"],
            }
        )
    tahoe_compounds.append(
        {
            "chembl_id": fp["molecule_chembl_id"],
            "dose_uM": 10.0,
            "name": "CHEMBL575929_scaffold_fp_control",
            "role": "high_confidence_fp_negative_control_pchembl_5_22",
            "smiles": fp["smiles"],
        }
    )
    tahoe_compounds.append(
        {
            "dose_uM": 0.0,
            "name": "DMSO_vehicle_control",
            "role": "vehicle_negative_control",
            "smiles": "CS(=O)C",
        }
    )

    tahoe_fixture: dict[str, Any] = {
        "adata_reference": "geroscience_primary_non_cancer_fibroblast_reference_placeholder.h5ad",
        "cell_context": dict(cell_context),
        "compounds": tahoe_compounds,
        "genes": [
            "BCL2",
            "BCL2L1",
            "CDKN1A",
            "CDKN2A",
            "EIF4EBP1",
            "EP300",
            "IL1A",
            "IL6",
            "MTOR",
            "PRKAA1",
            "RPS6KB1",
            "SRC",
            "TFEB",
            "ULK1",
        ],
        "model": "tahoe-x1",
        "model_variant": "Tx1-1B",
        "negative_control_panel": [
            "CHEMBL575929_scaffold_split_high_confidence_fp_control_pchembl_5_22_prob_0_9997",
            "primary_non_cancer_human_fibroblast_domain_shift_audit_vs_Tahoe100M_cancer_lines",
            "DMSO_vehicle_null_and_general_cytotoxicity_vs_selective_senolysis_comparator",
            "chembl_external_2026_10_04_holdout_recalibration_and_tanimoto_abstention_guard",
        ],
        "notes": (
            "Strictly in_silico_or_synthetic_only Tahoe-x1 dry-run intake fixture anchored "
            "read-only to unmodified data/curated/curated_evidence.csv targets (MTOR/CHEMBL2842 "
            "Rapamycin, SRC Dasatinib, BCL2 Navitoclax, PRKAA1 Metformin, EP300 Spermidine) "
            "plus canonical CHEMBL575929 high-confidence false-positive negative control. "
            "Wet-lab validation required; never writes back to curated_evidence.csv or promotes "
            "any hallmark grade; not a formulary, wet-lab protocol, or clinical guide."
        ),
        "request_id": "geroscience-tahoe-x1-intake-v1",
        "return_gene_embeddings": True,
        "schema_version": "tahoe-x1-request/1",
        "target_repo": REPO_ID,
    }

    cellgemma_fixture: dict[str, Any] = {
        "cell_context": dict(cell_context),
        "decoder_dataset": "geroscience_primary_fibroblast_expression_decoder_placeholder",
        "dose_or_condition": (
            "0.1 uM synthetic in_silico_or_synthetic_only screening comparator vs DMSO vehicle "
            "(24h; no wet-lab protocol)"
        ),
        "genes": [
            "BCL2",
            "BCL2L1",
            "CCL2",
            "CDKN1A",
            "CDKN2A",
            "CXCL8",
            "EIF4EBP1",
            "EP300",
            "IL1A",
            "IL6",
            "LMNB1",
            "MKI67",
            "MTOR",
            "PRKAA1",
            "RPS6KB1",
            "SRC",
            "TFEB",
            "ULK1",
        ],
        "model": "google/cellgemma-e4b",
        "negative_control_panel": [
            "CHEMBL575929_high_confidence_fp_inactive_comparator_pchembl_5_22",
            "DMSO_vehicle_unperturbed_primary_human_fibroblast_baseline",
            "non_senescent_inflammatory_specificity_control_CCL2_CXCL8_IL6_vs_CDKN1A_CDKN2A",
            "chembl_external_2026_10_04_holdout_calibration_failure_boundary",
        ],
        "notes": (
            "Strictly in_silico_or_synthetic_only CellGemma perturbation intake fixture anchored "
            "read-only to unmodified data/curated/curated_evidence.csv pathways (MTOR/CHEMBL2842 "
            "Rapamycin, SRC Dasatinib, BCL2 Navitoclax, PRKAA1 Metformin, EP300 Spermidine) and "
            "paired with CHEMBL575929 false-positive and inflammatory specificity controls. "
            "Wet-lab validation required; never elevates atlas hallmark grades or authorizes "
            "clinical or therapeutic use."
        ),
        "perturbation_label": "rapamycin_mtor_chembl2842_in_silico_intake",
        "perturbation_type": "small_molecule",
        "request_id": "geroscience-cellgemma-intake-v1",
        "schema_version": "cellgemma-perturbation-request/1",
        "target_repo": REPO_ID,
    }

    omtx_fixture: dict[str, Any] = {
        "candidate_ligands": [
            {
                "chembl_id": c["Rapamycin"]["chembl_id"],
                "id": "rapamycin_mtor_reference",
                "name": "Rapamycin",
                "role": "known_active_allosteric_FRB_reference",
                "smiles": c["Rapamycin"]["smiles"],
            },
            {
                "chembl_id": fp["molecule_chembl_id"],
                "id": "chembl575929_fp_negative_control",
                "name": "CHEMBL575929 high-confidence FP negative control",
                "role": "known_inactive_scaffold_split_fp_control_pchembl_5_22",
                "smiles": fp["smiles"],
            },
            {
                "chembl_id": c["Metformin"]["chembl_id"],
                "id": "metformin_prkaa1_non_mtor_control",
                "name": "Metformin",
                "role": "non_mtor_PRKAA1_off_target_negative_comparator",
                "smiles": c["Metformin"]["smiles"],
            },
            {
                "chembl_id": c["Spermidine"]["chembl_id"],
                "id": "spermidine_ep300_non_mtor_control",
                "name": "Spermidine",
                "role": "non_mtor_EP300_polyamine_negative_comparator",
                "smiles": c["Spermidine"]["smiles"],
            },
        ],
        "hub_model": "lula-2",
        "model": "omtx-hosted-bio",
        "negative_control_panel": [
            "CHEMBL575929_high_confidence_fp_known_inactive_scaffold_control_pchembl_5_22",
            "PAINS_and_reactive_aggregator_filter_verification_before_any_ranking",
            "chembl_external_2026_10_04_recalibration_abstention_guard_scores_not_measured_IC50",
            "OMTX_commercial_API_terms_retention_and_cost_review_required_before_live_call",
        ],
        "notes": (
            "Strictly in_silico_or_synthetic_only OMTX /v2/hub/lula-2/start dry-run intake "
            "fixture anchored to CHEMBL2842 human mTOR FRB reference fragment (UniProt P42345) "
            "with curated Rapamycin reference, canonical CHEMBL575929 high-confidence "
            "false-positive negative control (predicted_prob=0.9997, true_pchembl=5.22), and "
            "non-mTOR curated comparators (Metformin/PRKAA1, Spermidine/EP300). Opt-in HTTPS "
            "execution only via regen omtx; scores do not establish binding or efficacy."
        ),
        "poll_timeout_seconds": 120,
        "protein_sequence": MTOR_FRB_REFERENCE_SEQUENCE,
        "request_id": "geroscience-omtx-mtor-lula-intake-v1",
        "schema_version": "omtx-screen-request/1",
        "target_chembl_id": "CHEMBL2842",
        "target_name": "Human mTOR FRB reference fragment (CHEMBL2842 / UniProt P42345)",
        "target_repo": REPO_ID,
    }

    c2s_fixture: dict[str, Any] = {
        "cell_context": dict(cell_context),
        "cell_sentence": [
            "MTOR",
            "RPS6KB1",
            "EIF4EBP1",
            "ULK1",
            "TFEB",
            "PRKAA1",
            "EP300",
            "SRC",
            "BCL2",
            "BCL2L1",
            "CDKN1A",
            "CDKN2A",
            "IL1A",
            "IL6",
            "LMNB1",
            "MKI67",
        ],
        "max_new_tokens": 128,
        "model": "c2s-scale",
        "model_variant": "C2S-Scale-Gemma-2-2B",
        "negative_control_panel": [
            "gene_rank_shuffled_cell_sentence_null_prompt_test",
            "CHEMBL575929_known_inactive_mtor_calibration_trap_boundary_check",
            "non_senescent_inflammatory_IL1A_IL6_vs_cell_cycle_arrest_CDKN1A_CDKN2A_separation",
            "donor_grouped_held_out_evaluation_and_prompt_paraphrase_stability",
        ],
        "notes": (
            "Strictly in_silico_or_synthetic_only C2S-Scale dry-run cell-sentence intake "
            "fixture anchored read-only to curated atlas target pathways (MTOR, SRC, BCL2, "
            "PRKAA1, EP300) and senescence-specificity boundary markers. Generated text or "
            "predicted gene ranks never elevate curated hallmark grades and require wet-lab "
            "replication; review Apache-2.0 / Gemma Terms of Use prior to any live run."
        ),
        "prompt_template": (
            "Predict rank-ordered transcriptional perturbation shifts across curated MTOR, "
            "PRKAA1, EP300, SRC, and BCL2 pathway genes in primary human dermal fibroblasts "
            "while separating inflammatory cytokine activation (IL1A/IL6) from cell-cycle "
            "arrest markers (CDKN1A/CDKN2A), and state uncertainty explicitly."
        ),
        "request_id": "geroscience-c2s-scale-intake-v1",
        "schema_version": "c2s-scale-request/1",
        "target_repo": REPO_ID,
        "task": "perturbation_prediction",
        "top_k_genes": 20,
    }

    fixtures = {
        "tahoe-x1-geroscience-intake.json": tahoe_fixture,
        "cellgemma-geroscience-intake.json": cellgemma_fixture,
        "omtx-mtor-lula-intake.json": omtx_fixture,
        "c2s-scale-geroscience-intake.json": c2s_fixture,
    }
    for fname, obj in fixtures.items():
        text = _canonical_json_bytes(obj).decode("utf-8")
        _check_no_host_paths(text, fname)
    return fixtures


def emit_fixtures(
    *,
    repo_root: Path = REPO_ROOT,
    out_dir: Path | None = None,
) -> dict[str, dict[str, Any]]:
    """Write all four canonical dry-run intake fixtures and return byte/SHA-256 metadata."""
    target_dir = (out_dir or (repo_root / DEFAULT_OUT_DIR_REL)).resolve()
    _check_safe_output_path(target_dir)
    target_dir.mkdir(parents=True, exist_ok=True)
    fixtures = build_virtual_cell_fixtures(repo_root)
    summary: dict[str, dict[str, Any]] = {}
    for fname in FIXTURE_FILENAMES:
        out_path = target_dir / fname
        _check_safe_output_path(out_path)
        blob = _canonical_json_bytes(fixtures[fname])
        out_path.write_bytes(blob)
        summary[fname] = {
            "path": f"{DEFAULT_OUT_DIR_REL}/{fname}",
            "schema_version": fixtures[fname]["schema_version"],
            "request_id": fixtures[fname]["request_id"],
            "bytes": len(blob),
            "sha256": _sha256_bytes(blob),
        }
    return summary


def check_fixtures(
    *,
    repo_root: Path = REPO_ROOT,
    out_dir: Path | None = None,
) -> dict[str, dict[str, Any]]:
    """Verify committed fixtures match deterministic rebuild byte-for-byte with zero host paths."""
    target_dir = (out_dir or (repo_root / DEFAULT_OUT_DIR_REL)).resolve()
    rebuilt = build_virtual_cell_fixtures(repo_root)
    summary: dict[str, dict[str, Any]] = {}
    for fname in FIXTURE_FILENAMES:
        path = target_dir / fname
        if not path.is_file() or path.is_symlink():
            raise ValueError(f"missing or symlinked fixture file: {path}")
        committed = path.read_bytes()
        expected = _canonical_json_bytes(rebuilt[fname])
        if committed != expected:
            raise ValueError(
                f"DRIFT: {fname} differs from deterministic rebuild "
                f"(committed={_sha256_bytes(committed)}, expected={_sha256_bytes(expected)})"
            )
        _check_no_host_paths(committed.decode("utf-8"), fname)
        summary[fname] = {
            "path": f"{DEFAULT_OUT_DIR_REL}/{fname}",
            "schema_version": rebuilt[fname]["schema_version"],
            "request_id": rebuilt[fname]["request_id"],
            "bytes": len(committed),
            "sha256": _sha256_bytes(committed),
        }
    return summary


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Emit or verify strictly in_silico_or_synthetic_only virtual-cell intake "
            "fixtures for geroscience-compound-atlas (settlement-007)."
        )
    )
    sub = parser.add_subparsers(dest="command", required=True)
    for cmd in ("emit", "check"):
        p = sub.add_parser(cmd)
        p.add_argument("--repo-root", type=Path, default=REPO_ROOT)
        p.add_argument("--out-dir", type=Path, default=None)
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        if args.command == "emit":
            res = emit_fixtures(repo_root=args.repo_root, out_dir=args.out_dir)
        else:
            res = check_fixtures(repo_root=args.repo_root, out_dir=args.out_dir)
    except (OSError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    print(json.dumps({"status": "ok", "command": args.command, "fixtures": res}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

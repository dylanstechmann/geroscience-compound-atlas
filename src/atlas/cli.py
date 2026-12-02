"""Command-line interface for Geroscience Compound Atlas."""

from __future__ import annotations

import argparse
import sys
from collections.abc import Sequence

from atlas import settlement_004, settlement_005, settlement_006
from atlas.chembl_join import run_phase2_pipeline
from atlas.lookup import main as lookup_main
from atlas.pipeline import run_phase1_pipeline
from viz.dashboard import build_dashboard_html


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="geroatlas",
        description="Geroscience Compound Atlas & Predictive Bench CLI",
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    # Subcommand: lookup
    lookup_parser = subparsers.add_parser(
        "lookup",
        help="Single-compound lookup (evidence card, hallmark edges, benchmark prediction)",
    )
    lookup_parser.add_argument("compound", help="Compound name, synonym, CID, InChIKey, or canonical SMILES")
    lookup_parser.add_argument("--json", action="store_true", help="Output machine-readable JSON")
    lookup_parser.add_argument("--out", type=str, help="Optional output file destination")
    lookup_parser.add_argument("--compounds", default="artifacts/compounds.parquet", help="Path to compounds table")
    lookup_parser.add_argument("--edges", default="artifacts/evidence_edges.parquet", help="Path to evidence edges")
    lookup_parser.add_argument("--coverage", default="artifacts/chembl_coverage.parquet", help="Path to ChEMBL coverage")
    lookup_parser.add_argument("--benchmark", default="artifacts/benchmark_dataset.parquet", help="Path to benchmark parquet")
    lookup_parser.add_argument("--splits", default="artifacts/splits.json", help="Path to splits json")

    # Subcommand: pipeline
    subparsers.add_parser(
        "pipeline",
        help="Run Phase 1 compound resolution and featurization",
    )

    # Subcommand: chembl-join
    subparsers.add_parser(
        "chembl-join",
        help="Run Phase 2 ChEMBL bioactivity join and evidence graph construction",
    )

    # Subcommand: dashboard
    subparsers.add_parser(
        "dashboard",
        help="Generate standalone interactive HTML dashboard",
    )

    # Subcommand: emit-settlement-004
    s04_emit = subparsers.add_parser(
        "emit-settlement-004",
        help="Emit canonical settlement-004 operations-contribution/2 JSON",
    )
    s04_emit.add_argument("--out", default=str(settlement_004.DEFAULT_OUT_PATH))
    s04_emit.add_argument("--scenario", default=str(settlement_004.DEFAULT_SCENARIO_PATH))
    s04_emit.add_argument("--repo-root", default=str(settlement_004.REPO_ROOT))

    # Subcommand: check-settlement-004
    s04_check = subparsers.add_parser(
        "check-settlement-004",
        help="Verify pinned settlement-004 scenario, contribution bytes, and repo source_refs",
    )
    s04_check.add_argument("--out", default=str(settlement_004.DEFAULT_OUT_PATH))
    s04_check.add_argument("--scenario", default=str(settlement_004.DEFAULT_SCENARIO_PATH))
    s04_check.add_argument("--repo-root", default=str(settlement_004.REPO_ROOT))

    # Subcommand: emit-settlement-005
    s05_emit = subparsers.add_parser(
        "emit-settlement-005",
        help="Emit canonical settlement-005 operations-contribution/3 JSON",
    )
    s05_emit.add_argument("--out", default=str(settlement_005.DEFAULT_OUT_PATH))
    s05_emit.add_argument("--scenario", default=str(settlement_005.DEFAULT_SCENARIO_PATH))
    s05_emit.add_argument("--repo-root", default=str(settlement_005.REPO_ROOT))

    # Subcommand: check-settlement-005
    s05_check = subparsers.add_parser(
        "check-settlement-005",
        help="Verify pinned settlement-005 scenario, dossiers, contribution bytes, and repo source_refs",
    )
    s05_check.add_argument("--out", default=str(settlement_005.DEFAULT_OUT_PATH))
    s05_check.add_argument("--scenario", default=str(settlement_005.DEFAULT_SCENARIO_PATH))
    s05_check.add_argument("--repo-root", default=str(settlement_005.REPO_ROOT))

    # Subcommand: emit-settlement-006
    s06_emit = subparsers.add_parser(
        "emit-settlement-006",
        help="Emit canonical settlement-006 operations-contribution/4 JSON",
    )
    s06_emit.add_argument("--out", default=str(settlement_006.DEFAULT_OUT_PATH))
    s06_emit.add_argument("--scenario", default=str(settlement_006.DEFAULT_SCENARIO_PATH))
    s06_emit.add_argument("--repo-root", default=str(settlement_006.REPO_ROOT))

    # Subcommand: export-s3-worksheet
    s06_ws = subparsers.add_parser(
        "export-s3-worksheet",
        help="Emit non-authorizing settlement-006 owner-s3-adjudication-worksheet/1 JSON",
    )
    s06_ws.add_argument("--out", default=str(settlement_006.DEFAULT_WORKSHEET_PATH))
    s06_ws.add_argument("--scenario", default=str(settlement_006.DEFAULT_SCENARIO_PATH))
    s06_ws.add_argument("--repo-root", default=str(settlement_006.REPO_ROOT))

    # Subcommand: check-settlement-006
    s06_check = subparsers.add_parser(
        "check-settlement-006",
        help="Verify pinned settlement-006 scenario, dossiers, calibration audit, contribution, and S3 worksheet",
    )
    s06_check.add_argument("--out", default=str(settlement_006.DEFAULT_OUT_PATH))
    s06_check.add_argument("--worksheet", default=str(settlement_006.DEFAULT_WORKSHEET_PATH))
    s06_check.add_argument("--scenario", default=str(settlement_006.DEFAULT_SCENARIO_PATH))
    s06_check.add_argument("--repo-root", default=str(settlement_006.REPO_ROOT))

    args = parser.parse_args(argv)

    if args.command == "lookup":
        # Forward remaining args to lookup_main
        lookup_args = [args.compound]
        if args.json:
            lookup_args.append("--json")
        if args.out:
            lookup_args.extend(["--out", args.out])
        lookup_args.extend([
            "--compounds", args.compounds,
            "--edges", args.edges,
            "--coverage", args.coverage,
            "--benchmark", args.benchmark,
            "--splits", args.splits,
        ])
        return lookup_main(lookup_args)
    elif args.command == "pipeline":
        run_phase1_pipeline()
        return 0
    elif args.command == "chembl-join":
        run_phase2_pipeline()
        return 0
    elif args.command == "dashboard":
        build_dashboard_html()
        return 0
    elif args.command == "emit-settlement-004":
        return settlement_004.main([
            "emit-settlement-004",
            "--out", args.out,
            "--scenario", args.scenario,
            "--repo-root", args.repo_root,
        ])
    elif args.command == "check-settlement-004":
        return settlement_004.main([
            "check",
            "--out", args.out,
            "--scenario", args.scenario,
            "--repo-root", args.repo_root,
        ])
    elif args.command == "emit-settlement-005":
        return settlement_005.main([
            "emit-settlement-005",
            "--out", args.out,
            "--scenario", args.scenario,
            "--repo-root", args.repo_root,
        ])
    elif args.command == "check-settlement-005":
        return settlement_005.main([
            "check",
            "--out", args.out,
            "--scenario", args.scenario,
            "--repo-root", args.repo_root,
        ])
    elif args.command == "emit-settlement-006":
        return settlement_006.main([
            "emit-settlement-006",
            "--out", args.out,
            "--scenario", args.scenario,
            "--repo-root", args.repo_root,
        ])
    elif args.command == "export-s3-worksheet":
        return settlement_006.main([
            "export-s3-worksheet",
            "--out", args.out,
            "--scenario", args.scenario,
            "--repo-root", args.repo_root,
        ])
    elif args.command == "check-settlement-006":
        return settlement_006.main([
            "check",
            "--out", args.out,
            "--worksheet", args.worksheet,
            "--scenario", args.scenario,
            "--repo-root", args.repo_root,
        ])
    else:
        parser.print_help()
        return 1


if __name__ == "__main__":
    sys.exit(main())

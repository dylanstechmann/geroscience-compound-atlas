"""Tests for geroscience-compound-atlas settlement-005 contract, dossiers, emitter, and guardrails.

Pure standard-library unittest suite so it passes cleanly under both Python 3.11
(pytest inside .venv) and bare system Python 3.12 (unittest with no third-party deps).
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import os
import re
import subprocess
import sys
import tempfile
import unittest
from decimal import Decimal
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SCENARIO_PATH = REPO_ROOT / "examples" / "settlement-005" / "scenario.json"
CONTRIBUTION_PATH = REPO_ROOT / "examples" / "settlement-005" / "operations-contribution.json"
CONTRACT_PATH = REPO_ROOT / "src" / "atlas" / "settlement_005_contract.py"
EMITTER_PATH = REPO_ROOT / "src" / "atlas" / "settlement_005.py"
STUDY_DIR = REPO_ROOT / "docs" / "hallmark-evidence-dossiers-2026-12-02"
FETCH_RECEIPTS_PATH = STUDY_DIR / "FETCH_RECEIPTS.json"
DOSSIERS_PATH = STUDY_DIR / "DOSSIERS.json"
STUDY_README_PATH = STUDY_DIR / "README.md"
DOCS_PATH = REPO_ROOT / "docs" / "settlement-005.md"

EXPECTED_SCENARIO_BYTES = 15581
EXPECTED_SCENARIO_SHA256 = "0be359efe13d7fd471f9e825d8a384507638dda0080895e984ff94ad61611217"

EXPECTED_CONTRACT_BYTES = 66976
EXPECTED_CONTRACT_SHA256 = "e7835fac2ac0c7d4af753f0c92c229546ca0ee2c5e6a015a1b4ac8db3dfd5607"

EXPECTED_FETCH_RECEIPTS_BYTES = 54440
EXPECTED_FETCH_RECEIPTS_SHA256 = "d2621b9854b400d57ba55255b618766867e6048afed89128eaafe4b87dd8b0ee"

EXPECTED_DOSSIERS_BYTES = 69673
EXPECTED_DOSSIERS_SHA256 = "176ec89ebe16a2190119eabb835c6e8f490ffcb0cb2bf0156f07f966050385b2"

EXPECTED_CONTRIBUTION_BYTES = 25895
EXPECTED_CONTRIBUTION_SHA256 = "ff7fffdbfee95eba49ccc9780173da92cbd2832d1285e01253d53954ad5d48e8"

EXPECTED_HALLMARK_DEPTH: dict[str, str] = {
    "altered_intercellular_communication": "E3_in_vivo_model",
    "cellular_senescence": "E3_in_vivo_model",
    "chronic_inflammation": "E3_in_vivo_model",
    "deregulated_nutrient_sensing": "E3_in_vivo_model",
    "disabled_macroautophagy": "E3_in_vivo_model",
    "dysbiosis": "E3_in_vivo_model",
    "epigenetic_alterations": "E1_in_vitro_or_correlative",
    "loss_of_proteostasis": "E3_in_vivo_model",
    "mitochondrial_dysfunction": "E3_in_vivo_model",
    "stem_cell_exhaustion": "E3_in_vivo_model",
    "telomere_attrition": "E3_in_vivo_model",
}

EXPECTED_CREWED_SITES = [
    "deep-space-ship",
    "earth-subsurface",
    "earth-underwater",
    "mars-subsurface",
    "moon-subsurface",
    "orbital-station",
    "sky-island",
]

EXPECTED_DEPENDENCIES = [
    "base-editing-evidence",
    "bioprinting-workbench",
    "habitat-resource-sandbox",
    "regen-workbench",
    "uniStemCourseSimulators",
]

RETIRED_OR_FORBIDDEN_DEPS = {
    "regen-benchmark-kit",
    "senescence-module-score",
    "senolytic-likeness-screen",
    "open-perfusion-rig",
    "organoid-oxygen-lab",
    "organoid-phenotyping",
    "anagen",
}


def _load_module_from_path(name: str, path: Path):
    prev = sys.dont_write_bytecode
    sys.dont_write_bytecode = True
    try:
        spec = importlib.util.spec_from_file_location(name, path)
        assert spec is not None and spec.loader is not None
        module = importlib.util.module_from_spec(spec)
        sys.modules[name] = module
        spec.loader.exec_module(module)
        return module
    finally:
        sys.dont_write_bytecode = prev


class Settlement005Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.contract = _load_module_from_path("settlement_005_contract", CONTRACT_PATH)
        cls.emitter = _load_module_from_path("settlement_005_emitter", EMITTER_PATH)

    def test_vendored_scenario_and_contract_pins(self) -> None:
        scen_raw = SCENARIO_PATH.read_bytes()
        self.assertEqual(len(scen_raw), EXPECTED_SCENARIO_BYTES)
        self.assertEqual(hashlib.sha256(scen_raw).hexdigest(), EXPECTED_SCENARIO_SHA256)
        scenario, digest = self.contract.load_scenario(SCENARIO_PATH)
        self.assertEqual(digest, EXPECTED_SCENARIO_SHA256)
        self.assertEqual(scenario["scenario_id"], "settlement-005")
        self.assertEqual(scenario["schema"], "settlement-operations-scenario/3")

        contract_raw = CONTRACT_PATH.read_bytes()
        self.assertEqual(len(contract_raw), EXPECTED_CONTRACT_BYTES)
        self.assertEqual(hashlib.sha256(contract_raw).hexdigest(), EXPECTED_CONTRACT_SHA256)

    def test_dossier_and_fetch_receipt_pins_and_cross_verification(self) -> None:
        receipts_raw = FETCH_RECEIPTS_PATH.read_bytes()
        self.assertEqual(len(receipts_raw), EXPECTED_FETCH_RECEIPTS_BYTES)
        self.assertEqual(hashlib.sha256(receipts_raw).hexdigest(), EXPECTED_FETCH_RECEIPTS_SHA256)

        dossiers_raw = DOSSIERS_PATH.read_bytes()
        self.assertEqual(len(dossiers_raw), EXPECTED_DOSSIERS_BYTES)
        self.assertEqual(hashlib.sha256(dossiers_raw).hexdigest(), EXPECTED_DOSSIERS_SHA256)

        curated_stats = self.emitter.load_curated_hallmark_stats()
        self.assertEqual(curated_stats["total_active_rows"], 57)
        self.assertEqual(curated_stats["needs_reading_lines"], [37, 46, 49, 57])

        dossier_stats = self.emitter.load_verified_dossiers(curated_stats=curated_stats)
        self.assertEqual(dossier_stats["receipt_count"], 42)
        self.assertEqual(dossier_stats["dossier_count"], 45)
        self.assertEqual(len(dossier_stats["needs_reading_resolutions"]), 4)

        by_line = {
            r["source_row_line"]: r for r in dossier_stats["needs_reading_resolutions"]
        }
        self.assertEqual(by_line[37]["verdict"], "partially_substantiated_biochemical_only")
        self.assertEqual(by_line[46]["verdict"], "does_not_substantiate")
        self.assertEqual(by_line[49]["verdict"], "does_not_substantiate")
        self.assertEqual(by_line[57]["verdict"], "does_not_substantiate")

        # Verify epigenetic_alterations entries are strictly <= E1 and zero E4 anywhere.
        for hallmark, entries in dossier_stats["per_hallmark"].items():
            for entry in entries:
                self.assertFalse(entry["e4_claim_allowed"])
                self.assertEqual(entry["owner_review_status"], "pending")
                self.assertNotEqual(entry["evidence_depth_candidate"], "E4_human_or_lifespan")
                if hallmark == "epigenetic_alterations":
                    self.assertIn(
                        entry["evidence_depth_candidate"],
                        {"E0_hypothesis_or_slogan", "E1_in_vitro_or_correlative"},
                    )

    def test_dossier_tamper_detection(self) -> None:
        curated_stats = self.emitter.load_curated_hallmark_stats()
        base_dossiers = json.loads(DOSSIERS_PATH.read_text(encoding="utf-8"))

        with tempfile.TemporaryDirectory() as tmpdir:
            # 1. Tampered receipt_sha256 must fail cross-verification.
            bad1 = json.loads(json.dumps(base_dossiers))
            bad1["dossiers"][0]["receipt_sha256"] = "0" * 64
            p1 = Path(tmpdir) / "bad_receipt.json"
            p1.write_text(json.dumps(bad1), encoding="utf-8")
            with self.assertRaises(self.contract.OperationsError):
                self.emitter.load_verified_dossiers(
                    dossiers_path=p1, curated_stats=curated_stats
                )

            # 2. Promoting epigenetic_alterations above E1 must fail.
            bad2 = json.loads(json.dumps(base_dossiers))
            for entry in bad2["dossiers"]:
                if entry["hallmark"] == "epigenetic_alterations":
                    entry["evidence_depth_candidate"] = "E2_target_engagement"
                    break
            p2 = Path(tmpdir) / "bad_epi.json"
            p2.write_text(json.dumps(bad2), encoding="utf-8")
            with self.assertRaises(self.contract.OperationsError):
                self.emitter.load_verified_dossiers(
                    dossiers_path=p2, curated_stats=curated_stats
                )

            # 3. Allowing E4 claim on any dossier entry must fail.
            bad3 = json.loads(json.dumps(base_dossiers))
            bad3["dossiers"][0]["e4_claim_allowed"] = True
            p3 = Path(tmpdir) / "bad_e4.json"
            p3.write_text(json.dumps(bad3), encoding="utf-8")
            with self.assertRaises(self.contract.OperationsError):
                self.emitter.load_verified_dossiers(
                    dossiers_path=p3, curated_stats=curated_stats
                )

    def test_contribution_byte_exact_reemit_and_validation(self) -> None:
        committed_raw = CONTRIBUTION_PATH.read_bytes()
        self.assertEqual(len(committed_raw), EXPECTED_CONTRIBUTION_BYTES)
        self.assertEqual(hashlib.sha256(committed_raw).hexdigest(), EXPECTED_CONTRIBUTION_SHA256)

        rebuilt_obj = self.emitter.build_contribution()
        rebuilt_raw = self.contract.canonical_json_bytes(rebuilt_obj)
        self.assertEqual(rebuilt_raw, committed_raw)

        scenario, scenario_sha = self.contract.load_scenario(SCENARIO_PATH)
        committed_obj, _ = self.contract.load_strict_json(CONTRIBUTION_PATH)
        errors = self.contract.validate_contribution(
            committed_obj, scenario, scenario_sha, repo_root=REPO_ROOT, raise_on_error=False
        )
        self.assertEqual(errors, [])

        # Tampering with a retired dependency must be rejected by contract v3.
        tampered = json.loads(json.dumps(committed_obj))
        tampered["dependencies"].append(
            {"on_repo": "regen-benchmark-kit", "reason": "retired test"}
        )
        bad_errors = self.contract.validate_contribution(
            tampered, scenario, scenario_sha, repo_root=REPO_ROOT, raise_on_error=False
        )
        self.assertTrue(any("retired settlement-004 repo" in err for err in bad_errors))

    def test_tasks_dependencies_and_longevity_links_invariants(self) -> None:
        obj, _ = self.contract.load_strict_json(CONTRIBUTION_PATH)
        self.assertEqual(obj["schema"], "operations-contribution/3")
        self.assertEqual(obj["scenario_id"], "settlement-005")
        self.assertEqual(obj["scenario_sha256"], EXPECTED_SCENARIO_SHA256)
        self.assertEqual(obj["repo"], "geroscience-compound-atlas")
        self.assertEqual(obj["zone_id"], "medical-research")
        self.assertEqual(obj["capabilities"], [])

        # Tasks invariant
        tasks = {t["task_id"]: t for t in obj["tasks"]}
        self.assertEqual(len(tasks), 3)
        total_hours = sum(Decimal(t["hours_per_week"]) for t in tasks.values())
        self.assertEqual(total_hours, Decimal("6.5"))
        for task in tasks.values():
            self.assertEqual(task["zone_id"], "medical-research")
            self.assertEqual(task["site_ids"], EXPECTED_CREWED_SITES)
            self.assertEqual(task["required_skills"], ["data_review_evidence"])
            self.assertEqual(task["status"], "declared_assumption")
            self.assertTrue((REPO_ROOT / task["source_ref"]).exists())

        # Live dependencies invariant: no retired repos and no coupling to anagen.
        dep_repos = [d["on_repo"] for d in obj["dependencies"]]
        self.assertEqual(dep_repos, EXPECTED_DEPENDENCIES)
        self.assertTrue(set(dep_repos).isdisjoint(RETIRED_OR_FORBIDDEN_DEPS))

        # Longevity links invariant
        links = obj["longevity_links"]
        self.assertEqual(len(links), len(EXPECTED_HALLMARK_DEPTH))
        observed: dict[str, str] = {}
        for link in links:
            self.assertEqual(link["approach"], "pharmacological")
            self.assertEqual(link["evidence_level"], "literature_evidence_only")
            self.assertEqual(link["owner_review_status"], "pending")
            self.assertEqual(
                link["source_ref"],
                "docs/hallmark-evidence-dossiers-2026-12-02/DOSSIERS.json",
            )
            self.assertEqual(len(link["hallmarks"]), 1)
            hallmark = link["hallmarks"][0]
            observed[hallmark] = link["evidence_depth"]
            self.assertNotEqual(link["evidence_depth"], "E4_human_or_lifespan")
            self.assertIn("withheld at E0", link["description"])
            self.assertTrue((REPO_ROOT / link["source_ref"]).exists())

        self.assertEqual(observed, EXPECTED_HALLMARK_DEPTH)
        self.assertNotIn("genomic_instability", observed)

        by_h = {link["hallmarks"][0]: link["description"].lower() for link in links}
        self.assertIn("epitalon rows 57-58 remain unmodified and withheld at e0", by_h["telomere_attrition"])
        self.assertIn("do not establish functional rejuvenation", by_h["epigenetic_alterations"])
        self.assertIn("bafilomycin a1", by_h["disabled_macroautophagy"])
        self.assertIn("bpc-157", by_h["altered_intercellular_communication"])

    def test_prohibited_claims_and_host_path_guardrails_across_all_outputs(self) -> None:
        forbidden_patterns = (
            r"\btake this\b",
            r"\breverses aging\b",
            r"\breversing aging\b",
            r"\bmg/day\b",
            r"\bmcg/day\b",
            r"\bml/day\b",
            r"\brecommended stack\b",
            r"\bdose guide\b",
            r"/workspace/",
        )
        for path in (
            CONTRIBUTION_PATH,
            DOSSIERS_PATH,
            FETCH_RECEIPTS_PATH,
            STUDY_README_PATH,
            DOCS_PATH,
        ):
            text = path.read_text(encoding="utf-8")
            for pattern in forbidden_patterns:
                self.assertIsNone(
                    re.search(pattern, text, re.IGNORECASE),
                    f"forbidden pattern {pattern!r} matched in {path.name}",
                )

        obj, _ = self.contract.load_strict_json(CONTRIBUTION_PATH)
        self.assertIn("personal hobby and learning", obj["disclaimer"].lower())
        self.assertIn("ai-assisted", obj["disclaimer"].lower())
        self.assertIn("bg-001..015", obj["disclaimer"].lower())
        self.assertIn("not_assessed", obj["disclaimer"].lower())

    def test_cli_emit_check_and_module_subprocess(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            out_path = Path(tmpdir) / "operations-contribution.json"
            rc_emit = self.emitter.main(["emit-settlement-005", "--out", str(out_path)])
            self.assertEqual(rc_emit, 0)
            self.assertEqual(out_path.read_bytes(), CONTRIBUTION_PATH.read_bytes())

            rc_check = self.emitter.main(["check", "--out", str(out_path)])
            self.assertEqual(rc_check, 0)

            out_path.write_text('{"tampered": true}\n', encoding="utf-8")
            rc_fail = self.emitter.main(["check", "--out", str(out_path)])
            self.assertEqual(rc_fail, 2)

        env = dict(os.environ)
        env["PYTHONPATH"] = str(REPO_ROOT / "src")
        proc = subprocess.run(
            [sys.executable, "-B", "-m", "atlas.settlement_005", "check"],
            cwd=str(REPO_ROOT),
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr or proc.stdout)
        self.assertIn("OK:", proc.stdout)

    def test_atlas_cli_wiring_when_full_env_available(self) -> None:
        try:
            from atlas.cli import main as cli_main
        except ModuleNotFoundError:
            self.skipTest("optional atlas dependencies not installed in bare stdlib runtime")
        self.assertEqual(cli_main(["check-settlement-005"]), 0)


if __name__ == "__main__":
    unittest.main()

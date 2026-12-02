"""Tests for geroscience-compound-atlas settlement-004 contract, emitter, and guardrails.

Pure standard-library unittest suite so it passes cleanly under both Python 3.11
(pytest inside .venv) and bare system Python 3.12 (unittest with no third-party deps).
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import re
import subprocess
import sys
import tempfile
import unittest
from decimal import Decimal
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SCENARIO_PATH = REPO_ROOT / "examples" / "settlement-004" / "scenario.json"
CONTRIBUTION_PATH = REPO_ROOT / "examples" / "settlement-004" / "operations-contribution.json"
CONTRACT_PATH = REPO_ROOT / "src" / "atlas" / "settlement_004_contract.py"
EMITTER_PATH = REPO_ROOT / "src" / "atlas" / "settlement_004.py"

EXPECTED_SCENARIO_BYTES = 12094
EXPECTED_SCENARIO_SHA256 = "a6294aebab8d506ac3039c3cfb3256060952581cf8ce54d9908264246b12846b"

EXPECTED_CONTRACT_BYTES = 47100
EXPECTED_CONTRACT_SHA256 = "79caca0e4e5c874382bf08ba822a8ce6b73cd934e2cd99ef1244705afa416a47"

EXPECTED_CONTRIBUTION_BYTES = 19162
EXPECTED_CONTRIBUTION_SHA256 = "e2b79f75d7e30cc2957db683ac577539276295a9bb07de46c369611e49e7b2d7"

EXPECTED_HALLMARK_DEPTH: dict[str, str] = {
    "altered_intercellular_communication": "E0_hypothesis_or_slogan",
    "cellular_senescence": "E3_in_vivo_model",
    "chronic_inflammation": "E3_in_vivo_model",
    "deregulated_nutrient_sensing": "E3_in_vivo_model",
    "disabled_macroautophagy": "E3_in_vivo_model",
    "dysbiosis": "E3_in_vivo_model",
    "epigenetic_alterations": "E0_hypothesis_or_slogan",
    "loss_of_proteostasis": "E0_hypothesis_or_slogan",
    "mitochondrial_dysfunction": "E3_in_vivo_model",
    "stem_cell_exhaustion": "E3_in_vivo_model",
    "telomere_attrition": "E0_hypothesis_or_slogan",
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


class Settlement004Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.contract = _load_module_from_path("settlement_004_contract", CONTRACT_PATH)
        cls.emitter = _load_module_from_path("settlement_004_emitter", EMITTER_PATH)

    def test_vendored_scenario_byte_exact_and_sha256_pin(self) -> None:
        raw = SCENARIO_PATH.read_bytes()
        self.assertEqual(len(raw), EXPECTED_SCENARIO_BYTES)
        self.assertEqual(hashlib.sha256(raw).hexdigest(), EXPECTED_SCENARIO_SHA256)
        scenario, digest = self.contract.load_scenario(SCENARIO_PATH)
        self.assertEqual(digest, EXPECTED_SCENARIO_SHA256)
        self.assertEqual(scenario["scenario_id"], "settlement-004")

    def test_vendored_contract_byte_exact_and_sha256_pin(self) -> None:
        raw = CONTRACT_PATH.read_bytes()
        self.assertEqual(len(raw), EXPECTED_CONTRACT_BYTES)
        self.assertEqual(hashlib.sha256(raw).hexdigest(), EXPECTED_CONTRACT_SHA256)

    def test_contribution_byte_exact_reemit_and_sha256_pin(self) -> None:
        committed_raw = CONTRIBUTION_PATH.read_bytes()
        self.assertEqual(len(committed_raw), EXPECTED_CONTRIBUTION_BYTES)
        self.assertEqual(hashlib.sha256(committed_raw).hexdigest(), EXPECTED_CONTRIBUTION_SHA256)

        rebuilt_obj = self.emitter.build_contribution()
        rebuilt_raw = self.contract.canonical_json_bytes(rebuilt_obj)
        self.assertEqual(rebuilt_raw, committed_raw)

    def test_validate_contribution_passes_with_repo_root(self) -> None:
        scenario, scenario_sha = self.contract.load_scenario(SCENARIO_PATH)
        committed_obj, _ = self.contract.load_strict_json(CONTRIBUTION_PATH)
        errors = self.contract.validate_contribution(
            committed_obj, scenario, scenario_sha, repo_root=REPO_ROOT
        )
        self.assertEqual(errors, [])

        # Confirm source_ref checking catches a missing file.
        tampered = json.loads(json.dumps(committed_obj))
        tampered["tasks"][0]["source_ref"] = "does/not/exist.json"
        bad_errors = self.contract.validate_contribution(
            tampered, scenario, scenario_sha, repo_root=REPO_ROOT
        )
        self.assertTrue(any("does not exist" in err for err in bad_errors))

    def test_tasks_capabilities_and_hours_invariants(self) -> None:
        obj, _ = self.contract.load_strict_json(CONTRIBUTION_PATH)
        self.assertEqual(obj["schema"], "operations-contribution/2")
        self.assertEqual(obj["scenario_id"], "settlement-004")
        self.assertEqual(obj["scenario_sha256"], EXPECTED_SCENARIO_SHA256)
        self.assertEqual(obj["repo"], "geroscience-compound-atlas")
        self.assertEqual(obj["zone_id"], "medical-research")
        self.assertEqual(obj["capabilities"], [])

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

        t_audit = tasks["geroscience-compound-atlas:evidence-edge-citation-audit-verification"]
        self.assertEqual(t_audit["safety_class"], "S0_software_only")
        self.assertEqual(t_audit["hours_per_week"], "2.5")
        self.assertEqual(t_audit["source_ref"], "src/atlas/data/citation_audit.json")
        self.assertEqual(t_audit["longevity_hallmarks"], sorted(EXPECTED_HALLMARK_DEPTH.keys()))

        t_bench = tasks["geroscience-compound-atlas:frozen-mtor-benchmark-regression-audit"]
        self.assertEqual(t_bench["safety_class"], "S0_software_only")
        self.assertEqual(t_bench["hours_per_week"], "2")
        self.assertEqual(t_bench["source_ref"], "REPORT.md")
        self.assertEqual(
            t_bench["longevity_hallmarks"],
            ["deregulated_nutrient_sensing", "disabled_macroautophagy"],
        )

        t_human = tasks["geroscience-compound-atlas:human-evidence-grade-claim-adjudication"]
        self.assertEqual(t_human["safety_class"], "S3_crew_judgement_only")
        self.assertEqual(t_human["hours_per_week"], "2")
        self.assertEqual(t_human["source_ref"], "REPORT.md")
        self.assertEqual(t_human["longevity_hallmarks"], sorted(EXPECTED_HALLMARK_DEPTH.keys()))

    def test_curated_csv_and_citation_audit_reconciliation(self) -> None:
        stats = self.emitter.load_curated_hallmark_stats()
        self.assertEqual(stats["audit_date"], "2026-10-07")
        self.assertEqual(stats["total_active_rows"], 57)
        cats = stats["overall_categories"]
        self.assertEqual(cats["on_topic"], 15)
        self.assertEqual(cats["on_topic_label_differs"], 3)
        self.assertEqual(cats["needs_reading"], 4)
        self.assertEqual(cats["title_unrelated"], 28)
        self.assertEqual(cats["not_found"], 3)
        self.assertEqual(cats["chembl_not_found"], 2)
        self.assertEqual(cats["no_identifier"], 2)
        self.assertEqual(sum(cats.values()), 57)

        per_atlas = stats["per_atlas_hallmark"]
        self.assertEqual(per_atlas["ecm_fibrosis"]["active_rows"], 2)
        mapped_rows = sum(
            per_atlas[slug]["active_rows"] for slug in self.emitter.ATLAS_TO_SCENARIO_HALLMARK
        )
        self.assertEqual(mapped_rows, 55)

    def test_longevity_links_evidence_depth_and_anti_overclaiming(self) -> None:
        obj, _ = self.contract.load_strict_json(CONTRIBUTION_PATH)
        links = obj["longevity_links"]
        self.assertEqual(len(links), len(EXPECTED_HALLMARK_DEPTH))

        observed: dict[str, str] = {}
        for link in links:
            self.assertEqual(link["approach"], "pharmacological")
            self.assertEqual(link["evidence_level"], "literature_evidence_only")
            self.assertEqual(len(link["hallmarks"]), 1)
            hallmark = link["hallmarks"][0]
            observed[hallmark] = link["evidence_depth"]
            self.assertNotEqual(
                link["evidence_depth"],
                "E4_human_or_lifespan",
                f"{hallmark} must not claim E4 while active display withholds E4",
            )
            self.assertIn("withheld at E0", link["description"])
            self.assertTrue((REPO_ROOT / link["source_ref"]).exists())

        self.assertEqual(observed, EXPECTED_HALLMARK_DEPTH)
        self.assertNotIn("genomic_instability", observed)

        # Verify thin/slogan hallmarks carry explicit warnings in descriptions.
        by_h = {link["hallmarks"][0]: link["description"].lower() for link in links}
        self.assertIn("slogan-dominated", by_h["telomere_attrition"])
        self.assertIn("single-edge thin coverage", by_h["dysbiosis"])
        self.assertIn("correlative", by_h["epigenetic_alterations"])
        self.assertIn("0/2", by_h["loss_of_proteostasis"])
        self.assertIn("0/3", by_h["altered_intercellular_communication"])

        # Anti-formulary and non-overclaiming language checks across entire JSON payload.
        payload_text = CONTRIBUTION_PATH.read_text(encoding="utf-8").lower()
        forbidden_patterns = (
            r"\btake this\b",
            r"\breverses aging\b",
            r"\breversing aging\b",
            r"\bmg/day\b",
            r"\bmcg/day\b",
            r"\bml/day\b",
            r"\brecommended stack\b",
            r"\bdose guide\b",
        )
        for pattern in forbidden_patterns:
            self.assertIsNone(
                re.search(pattern, payload_text),
                f"forbidden formulary/overclaiming pattern matched: {pattern}",
            )
        self.assertIn("personal hobby and learning", obj["disclaimer"].lower())
        self.assertIn("bg-001..015", obj["disclaimer"].lower())
        self.assertIn("not_assessed", obj["disclaimer"].lower())

    def test_cli_emit_and_check_roundtrip(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            out_path = Path(tmpdir) / "operations-contribution.json"
            rc_emit = self.emitter.main(["emit-settlement-004", "--out", str(out_path)])
            self.assertEqual(rc_emit, 0)
            self.assertEqual(out_path.read_bytes(), CONTRIBUTION_PATH.read_bytes())

            rc_check = self.emitter.main(["check", "--out", str(out_path)])
            self.assertEqual(rc_check, 0)

            # Mutated output must fail check with exit code 2.
            out_path.write_text('{"tampered": true}\n', encoding="utf-8")
            rc_fail = self.emitter.main(["check", "--out", str(out_path)])
            self.assertEqual(rc_fail, 2)

    def test_standalone_stdlib_subprocess_check(self) -> None:
        proc = subprocess.run(
            [sys.executable, "-B", str(EMITTER_PATH), "check"],
            cwd=str(REPO_ROOT),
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
        self.assertEqual(cli_main(["check-settlement-004"]), 0)


if __name__ == "__main__":
    unittest.main()

"""Tests for settlement-006 mTOR calibration audit, contribution v4, and Owner-S3 worksheet.

Pure standard-library unittest suite so it passes cleanly under both Python 3.11
(pytest inside .venv) and bare system Python 3.12 (unittest with no third-party deps).
"""

from __future__ import annotations

import copy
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
SCENARIO_PATH = REPO_ROOT / "examples" / "settlement-006" / "scenario.json"
CONTRIBUTION_PATH = REPO_ROOT / "examples" / "settlement-006" / "operations-contribution.json"
WORKSHEET_PATH = REPO_ROOT / "examples" / "settlement-006" / "owner-s3-worksheet.json"
CONTRACT_PATH = REPO_ROOT / "src" / "atlas" / "settlement_006_contract.py"
EMITTER_PATH = REPO_ROOT / "src" / "atlas" / "settlement_006.py"
CALIBRATION_MODULE_PATH = REPO_ROOT / "src" / "bench" / "calibration.py"
CAL_DIR = REPO_ROOT / "docs" / "mtor-calibration-audit-2026-12-02"
CAL_JSON_PATH = CAL_DIR / "calibration_audit.json"
CAL_README_PATH = CAL_DIR / "README.md"
DOCS_PATH = REPO_ROOT / "docs" / "settlement-006.md"

EXPECTED_SCENARIO_BYTES = 16069
EXPECTED_SCENARIO_SHA256 = "ede4fbba0218b1fc2a05c4cf329e0730f952c81094161a45395d13ed16e92ff8"
EXPECTED_CONTRACT_BYTES = 96957
EXPECTED_CONTRACT_SHA256 = "334ecabac318a5b1de02e80c9c0de48862f680bea3ca8269428d02e5cadc6aca"
EXPECTED_CAL_JSON_BYTES = 323485
EXPECTED_CAL_JSON_SHA256 = "056b5d1703550e3d14a2c9e76de2b00ee160270697ca3ad8c0cac902fbbb0ed7"
EXPECTED_CONTRIBUTION_BYTES = 27843
EXPECTED_CONTRIBUTION_SHA256 = "f71622ac5a5efe48501ffdfdb92c71f312e189899b93ce4289101640ba2c5a8d"
EXPECTED_WORKSHEET_BYTES = 93098
EXPECTED_WORKSHEET_SHA256 = "b108d2d8f0e3f2cb08eb6bea75eebfcaa51245b53ee5b523a00cc8b8603cc525"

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


class CalibrationMathTests(unittest.TestCase):
    """Pure-stdlib unit tests for src/bench/calibration.py mathematical invariants."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.cal = _load_module_from_path("bench_calibration_s06", CALIBRATION_MODULE_PATH)

    def test_perfect_calibration_and_murphy_identity(self) -> None:
        # Perfectly calibrated discrete forecasts: 10 at p=0.2 (2 pos), 10 at p=0.8 (8 pos)
        y_true = [1, 1] + [0] * 8 + [1] * 8 + [0, 0]
        y_prob = [0.2] * 10 + [0.8] * 10

        ew_bins = self.cal.reliability_curve_equal_width(y_true, y_prob, n_bins=10)
        self.assertEqual(len(ew_bins), 10)
        self.assertEqual(sum(b["count"] for b in ew_bins), 20)
        self.assertAlmostEqual(self.cal.expected_calibration_error(ew_bins), 0.0, places=9)
        self.assertAlmostEqual(self.cal.max_calibration_error(ew_bins), 0.0, places=9)

        q_bins = self.cal.reliability_curve_quantile(y_true, y_prob, n_bins=10)
        self.assertEqual(sum(b["count"] for b in q_bins), 20)
        self.assertAlmostEqual(self.cal.expected_calibration_error(q_bins), 0.0, places=9)

        for strategy in ("equal_width", "quantile"):
            dec = self.cal.brier_score_decomposition(y_true, y_prob, strategy=strategy, n_bins=10)
            self.assertAlmostEqual(dec["reliability"], 0.0, places=6)
            self.assertAlmostEqual(dec["uncertainty"], 0.25, places=6)
            self.assertAlmostEqual(dec["resolution"], 0.09, places=6)
            self.assertAlmostEqual(dec["brier_exact"], 0.16, places=6)
            self.assertAlmostEqual(dec["brier_binned"], 0.16, places=6)
            self.assertAlmostEqual(dec["within_bin_residual"], 0.0, places=6)
            self.assertAlmostEqual(
                dec["brier_binned"],
                dec["reliability"] - dec["resolution"] + dec["uncertainty"],
                places=6,
            )
            self.assertAlmostEqual(dec["brier_skill_score"], 0.36, places=6)

    def test_constant_predictor_and_order_invariance(self) -> None:
        y_true = [1, 1, 1, 0]
        y_prob = [0.9, 0.9, 0.9, 0.9]
        q_bins = self.cal.reliability_curve_quantile(y_true, y_prob, n_bins=10)
        self.assertEqual(len(q_bins), 1)
        self.assertEqual(q_bins[0]["count"], 4)
        self.assertAlmostEqual(self.cal.expected_calibration_error(q_bins), 0.15, places=6)
        self.assertAlmostEqual(self.cal.max_calibration_error(q_bins), 0.15, places=6)

        dec = self.cal.brier_score_decomposition(y_true, y_prob, strategy="quantile", n_bins=10)
        self.assertAlmostEqual(dec["resolution"], 0.0, places=6)
        self.assertAlmostEqual(dec["reliability"], 0.0225, places=6)
        self.assertAlmostEqual(dec["uncertainty"], 0.1875, places=6)
        self.assertAlmostEqual(dec["brier_exact"], 0.21, places=6)
        self.assertLess(dec["brier_skill_score"], 0.0)

        # Reversed order produces identical quantile summary.
        s1 = self.cal.calibration_summary(y_true, y_prob, n_bins=10)
        s2 = self.cal.calibration_summary(list(reversed(y_true)), list(reversed(y_prob)), n_bins=10)
        self.assertEqual(s1, s2)

    def test_ece_bounded_by_mce_and_input_validation(self) -> None:
        y_true = [0, 0, 1, 0, 1, 1, 1, 1, 0, 1]
        y_prob = [0.0, 0.12, 0.25, 0.45, 0.55, 0.68, 0.77, 0.85, 0.99, 1.0]
        summ = self.cal.calibration_summary(y_true, y_prob, n_bins=10)
        for key in ("equal_width", "quantile"):
            self.assertGreaterEqual(summ[key]["ece"], 0.0)
            self.assertLessEqual(summ[key]["ece"], summ[key]["mce"] + 1e-9)
            dec = summ[key]["brier_decomposition"]
            self.assertLess(dec["decomposition_identity_error"], 1e-9)
            self.assertEqual(sum(b["count"] for b in summ[key]["bins"]), len(y_true))

        with self.assertRaises(ValueError):
            self.cal.calibration_summary([], [])
        with self.assertRaises(ValueError):
            self.cal.calibration_summary([0, 1], [0.5])
        with self.assertRaises(ValueError):
            self.cal.calibration_summary([0, 2], [0.2, 0.8])
        with self.assertRaises(ValueError):
            self.cal.calibration_summary([0, 1], [-0.1, 0.5])
        with self.assertRaises(ValueError):
            self.cal.calibration_summary([0, 1], [0.2, 1.2])

    def test_high_score_false_positive_audit_and_committed_artifact_invariants(self) -> None:
        raw = CAL_JSON_PATH.read_bytes()
        self.assertEqual(len(raw), EXPECTED_CAL_JSON_BYTES)
        self.assertEqual(hashlib.sha256(raw).hexdigest(), EXPECTED_CAL_JSON_SHA256)
        self.assertNotIn(b"/workspace/", raw)

        audit = json.loads(raw.decode("utf-8"))
        self.assertEqual(audit["schema"], "mtor-calibration-audit/1")
        self.assertIs(audit["fit_calibrator"], False)
        self.assertIs(audit["decision_threshold_changed"], False)
        self.assertIs(audit["split_file_unchanged"], True)
        self.assertIs(audit["second_target_family_added"], False)

        # 12/12 exact parity with frozen artifacts/metrics.json
        parity = audit["metrics_json_parity_check"]
        self.assertEqual(parity["checked_entries"], 12)
        self.assertIs(parity["all_brier_scores_match"], True)
        self.assertIs(parity["all_auroc_match"], True)
        self.assertIs(parity["all_auprc_match"], True)

        # CHEMBL575929 false-positive spotlight check
        spot = audit["high_score_false_positive_audit"]["chembl575929_spotlight"]
        self.assertIsNotNone(spot)
        self.assertEqual(spot["molecule_chembl_id"], "CHEMBL575929")
        self.assertAlmostEqual(spot["predicted_prob"], 0.9997, places=4)
        self.assertAlmostEqual(spot["true_pchembl"], 5.22, places=2)
        self.assertEqual(spot["true_label"], 0)

        # Murphy decomposition identity & ECE <= MCE across all internal and external blocks
        for split_type in ("scaffold", "random"):
            for model in ("baseline", "contender"):
                for seed in ("42", "123", "456"):
                    cell = audit["internal_splits"][split_type][model]["per_seed"][seed]
                    for strat in ("equal_width", "quantile"):
                        self.assertLessEqual(cell[strat]["ece"], cell[strat]["mce"] + 1e-6)
                        dec = cell[strat]["brier_decomposition"]
                        self.assertAlmostEqual(
                            dec["brier_binned"],
                            dec["reliability"] - dec["resolution"] + dec["uncertainty"],
                            places=5,
                        )

        # 2026-10-04 external holdout contrast: worse than prevalence baseline on every seed/model
        ext = audit["external_holdout_contrast_2026_10_04"]
        self.assertEqual(ext["n_rows"], 2910)
        self.assertEqual(ext["n_documents"], 170)
        for model in ("logistic", "hgb"):
            summ = ext["models"][model]["summary_across_seeds"]
            self.assertLess(summ["brier_skill_score"]["mean"], 0.0)
            for seed in ("42", "123", "456"):
                cell = ext["models"][model]["per_seed"][seed]
                self.assertIs(cell["brier_worse_than_prevalence"], True)

        # Cross-check live pure-stdlib external CSV evaluation matches committed external block.
        live_ext = self.cal.evaluate_external_predictions_csv(
            REPO_ROOT / "studies/chembl_external_2026-10-04/predictions.csv",
            REPO_ROOT / "studies/chembl_external_2026-10-04/results.json",
        )
        self.assertEqual(live_ext, ext)


class Settlement006Tests(unittest.TestCase):
    """Tests for vendored contract v4, contribution v4, Owner-S3 worksheet, and fail-closed guards."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.contract = _load_module_from_path("settlement_006_contract", CONTRACT_PATH)
        cls.emitter = _load_module_from_path("settlement_006_emitter", EMITTER_PATH)

    def test_vendored_scenario_and_contract_pins(self) -> None:
        scen_raw = SCENARIO_PATH.read_bytes()
        self.assertEqual(len(scen_raw), EXPECTED_SCENARIO_BYTES)
        self.assertEqual(hashlib.sha256(scen_raw).hexdigest(), EXPECTED_SCENARIO_SHA256)
        scenario, digest = self.contract.load_scenario(SCENARIO_PATH)
        self.assertEqual(digest, EXPECTED_SCENARIO_SHA256)
        self.assertEqual(scenario["scenario_id"], "settlement-006")
        self.assertEqual(scenario["schema"], "settlement-operations-scenario/4")

        contract_raw = CONTRACT_PATH.read_bytes()
        self.assertEqual(len(contract_raw), EXPECTED_CONTRACT_BYTES)
        self.assertEqual(hashlib.sha256(contract_raw).hexdigest(), EXPECTED_CONTRACT_SHA256)

    def test_contribution_v4_byte_exact_and_invariants(self) -> None:
        committed_raw = CONTRIBUTION_PATH.read_bytes()
        self.assertEqual(len(committed_raw), EXPECTED_CONTRIBUTION_BYTES)
        self.assertEqual(hashlib.sha256(committed_raw).hexdigest(), EXPECTED_CONTRIBUTION_SHA256)
        self.assertNotIn(b"/workspace/", committed_raw)

        rebuilt = self.emitter.build_contribution()
        self.assertEqual(self.contract.canonical_json_bytes(rebuilt), committed_raw)

        scenario, scenario_sha = self.contract.load_scenario(SCENARIO_PATH)
        obj, _ = self.contract.load_strict_json(CONTRIBUTION_PATH)
        self.assertEqual(
            self.contract.validate_contribution(
                obj, scenario, scenario_sha, repo_root=REPO_ROOT, raise_on_error=False
            ),
            [],
        )
        self.assertEqual(obj["schema"], "operations-contribution/4")
        self.assertEqual(obj["scenario_id"], "settlement-006")
        self.assertEqual(obj["capabilities"], [])

        # Dependencies: zero anagen, zero retired repos.
        dep_repos = [d["on_repo"] for d in obj["dependencies"]]
        self.assertEqual(dep_repos, EXPECTED_DEPENDENCIES)
        self.assertTrue(set(dep_repos).isdisjoint(RETIRED_OR_FORBIDDEN_DEPS))

        # Tasks reference calibration_audit.json and total 6.5 h/wk.
        tasks = {t["task_id"]: t for t in obj["tasks"]}
        self.assertEqual(len(tasks), 3)
        self.assertEqual(sum(Decimal(t["hours_per_week"]) for t in tasks.values()), Decimal("6.5"))
        self.assertEqual(
            tasks["geroscience-compound-atlas:frozen-mtor-benchmark-regression-audit"]["source_ref"],
            "docs/mtor-calibration-audit-2026-12-02/calibration_audit.json",
        )

        # All 11 pending empirical links, zero E4, epigenetic hard-capped at E1.
        links = obj["longevity_links"]
        self.assertEqual(len(links), 11)
        observed = {}
        for link in links:
            self.assertEqual(link["owner_review_status"], "pending")
            self.assertNotEqual(link["evidence_depth"], "E4_human_or_lifespan")
            observed[link["hallmarks"][0]] = link["evidence_depth"]
        self.assertEqual(observed, EXPECTED_HALLMARK_DEPTH)
        self.assertNotIn("genomic_instability", observed)

    def test_owner_s3_worksheet_byte_exact_bindings_and_fail_closed_checks(self) -> None:
        committed_raw = WORKSHEET_PATH.read_bytes()
        self.assertEqual(len(committed_raw), EXPECTED_WORKSHEET_BYTES)
        self.assertEqual(hashlib.sha256(committed_raw).hexdigest(), EXPECTED_WORKSHEET_SHA256)
        self.assertNotIn(b"/workspace/", committed_raw)

        rebuilt_ws = self.emitter.build_owner_s3_worksheet()
        self.assertEqual(self.contract.canonical_json_bytes(rebuilt_ws), committed_raw)

        ws, _ = self.contract.load_strict_json(WORKSHEET_PATH)
        self.assertEqual(
            self.contract.validate_owner_s3_worksheet(
                ws, repo_root=REPO_ROOT, raise_on_error=False
            ),
            [],
        )
        self.assertEqual(ws["schema_version"], "owner-s3-adjudication-worksheet/1")
        self.assertEqual(ws["scenario_id"], "settlement-006")
        self.assertIs(ws["authorizing"], False)
        self.assertIs(ws["human_adjudication_required"], True)
        self.assertIs(ws["agent_self_sign_forbidden"], True)
        self.assertEqual(ws["source_contribution_sha256"], EXPECTED_CONTRIBUTION_SHA256)
        self.assertEqual(ws["source_contribution_bytes"], EXPECTED_CONTRIBUTION_BYTES)

        # Summary binds DOSSIERS (45), FETCH_RECEIPTS (42 + PMC4076149), 4/4 needs_reading verdicts.
        summ = ws["summary"]
        self.assertEqual(summ["pending_link_count"], 11)
        self.assertEqual(summ["e4_claim_count"], 0)
        self.assertEqual(summ["dossiers_entry_count"], 45)
        self.assertEqual(summ["pubmed_xml_receipt_count"], 42)
        self.assertEqual(summ["needs_reading_verdict_count"], 4)
        self.assertEqual(
            [p["pmcid"] for p in summ["pmc_fulltext_checks"]],
            ["PMC4076149"],
        )
        self.assertEqual(
            sorted(v["source_row_line"] for v in summ["needs_reading_verdicts"]),
            [37, 46, 49, 57],
        )
        self.assertEqual(summ["calibration_audit"]["sha256"], EXPECTED_CAL_JSON_SHA256)

        # All 11 links blank human-authority fields and unique priority ranks 1..11.
        self.assertEqual(len(ws["links"]), 11)
        ranks = [link["priority_rank"] for link in ws["links"]]
        self.assertEqual(sorted(ranks), list(range(1, 12)))
        for link in ws["links"]:
            self.assertEqual(link["current_owner_review_status"], "pending")
            self.assertNotEqual(link["current_evidence_tier"], "E4_human_or_lifespan")
            self.assertIsNone(link["proposed_owner_decision"])
            self.assertIsNone(link["reviewer_identity"])
            self.assertIsNone(link["review_date_utc"])
            self.assertIs(link["full_text_checked"], False)
            pin_paths = {p["path"] for p in link["receipt_pins"]}
            self.assertIn("docs/hallmark-evidence-dossiers-2026-12-02/DOSSIERS.json", pin_paths)
            self.assertIn("docs/hallmark-evidence-dossiers-2026-12-02/FETCH_RECEIPTS.json", pin_paths)
            self.assertIn("data/curated/curated_evidence.csv", pin_paths)
            self.assertIn("src/atlas/data/citation_audit.json", pin_paths)

        # Fail-closed anti-rubber-stamp mutation matrix.
        mutations = []
        m1 = copy.deepcopy(ws)
        m1["authorizing"] = True
        mutations.append(("authorizing_true", m1))

        m2 = copy.deepcopy(ws)
        m2["links"][0]["proposed_owner_decision"] = "confirm"
        mutations.append(("prefilled_decision", m2))

        m3 = copy.deepcopy(ws)
        m3["links"][0]["reviewer_identity"] = "agent"
        mutations.append(("agent_self_sign", m3))

        m4 = copy.deepcopy(ws)
        m4["links"][0]["review_date_utc"] = "2026-12-02T00:00:00Z"
        mutations.append(("stamped_date", m4))

        m5 = copy.deepcopy(ws)
        m5["links"][0]["full_text_checked"] = True
        mutations.append(("full_text_checked_true", m5))

        m6 = copy.deepcopy(ws)
        m6["links"][0]["current_evidence_tier"] = "E4_human_or_lifespan"
        mutations.append(("e4_forbidden", m6))

        m7 = copy.deepcopy(ws)
        m7["links"][0]["receipt_pins"][0]["sha256"] = "0" * 64
        mutations.append(("tampered_pin_sha", m7))

        for label, bad in mutations:
            with self.subTest(case=label):
                errs = self.contract.validate_owner_s3_worksheet(
                    bad, repo_root=REPO_ROOT, raise_on_error=False
                )
                self.assertTrue(errs, f"expected fail-closed error for {label}")

    def test_prohibited_claims_and_docs_virtual_cell_boundaries(self) -> None:
        forbidden = (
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
        for path in (CONTRIBUTION_PATH, WORKSHEET_PATH, CAL_JSON_PATH, CAL_README_PATH, DOCS_PATH):
            text = path.read_text(encoding="utf-8")
            for pat in forbidden:
                self.assertIsNone(
                    re.search(pat, text, re.IGNORECASE),
                    f"forbidden pattern {pat!r} matched in {path.name}",
                )

        doc_text = DOCS_PATH.read_text(encoding="utf-8")
        for model_name in ("CellGemma", "Tahoe-x1", "Arc State", "Arc Stack", "C2S-Scale"):
            self.assertIn(model_name, doc_text)
        self.assertIn("in_silico_or_synthetic_only", doc_text)
        self.assertIn("CHEMBL575929", doc_text)
        self.assertIn(EXPECTED_CONTRIBUTION_SHA256, doc_text)
        self.assertIn(EXPECTED_WORKSHEET_SHA256, doc_text)

    def test_cli_emit_export_check_and_subprocess(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            c_out = Path(tmpdir) / "operations-contribution.json"
            w_out = Path(tmpdir) / "owner-s3-worksheet.json"
            self.assertEqual(self.emitter.main(["emit-settlement-006", "--out", str(c_out)]), 0)
            self.assertEqual(self.emitter.main(["export-s3-worksheet", "--out", str(w_out)]), 0)
            self.assertEqual(c_out.read_bytes(), CONTRIBUTION_PATH.read_bytes())
            self.assertEqual(w_out.read_bytes(), WORKSHEET_PATH.read_bytes())
            self.assertEqual(
                self.emitter.main(["check", "--out", str(c_out), "--worksheet", str(w_out)]),
                0,
            )

            w_out.write_text('{"tampered": true}\n', encoding="utf-8")
            self.assertEqual(
                self.emitter.main(["check", "--out", str(c_out), "--worksheet", str(w_out)]),
                2,
            )

        env = dict(os.environ)
        env["PYTHONPATH"] = str(REPO_ROOT / "src")
        proc = subprocess.run(
            [sys.executable, "-B", "-m", "atlas.settlement_006", "check"],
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
        self.assertEqual(cli_main(["check-settlement-006"]), 0)


if __name__ == "__main__":
    unittest.main()

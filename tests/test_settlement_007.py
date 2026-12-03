"""Tests for settlement-007 frozen-val recalibration, Tanimoto abstention, intake fixtures, and contribution v5.

Pure standard-library unittest suite so it passes cleanly under both Python 3.11
(pytest inside .venv) and bare system Python 3.12 (unittest with no third-party deps).
"""

from __future__ import annotations

import copy
import hashlib
import importlib.util
import json
import os
import subprocess
import sys
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SCENARIO_PATH = REPO_ROOT / "examples" / "settlement-007" / "scenario.json"
CONTRIBUTION_PATH = REPO_ROOT / "examples" / "settlement-007" / "operations-contribution.json"
FIXTURES_DIR = REPO_ROOT / "examples" / "settlement-007" / "virtual-cell-fixtures"
CONTRACT_PATH = REPO_ROOT / "src" / "atlas" / "settlement_007_contract.py"
EMITTER_PATH = REPO_ROOT / "src" / "atlas" / "settlement_007.py"
INTAKE_PATH = REPO_ROOT / "src" / "atlas" / "virtual_cell_intake.py"
RECAL_MODULE_PATH = REPO_ROOT / "src" / "bench" / "recalibration_diagnostic.py"
RECAL_DIR = REPO_ROOT / "docs" / "mtor-recalibration-abstention-2026-12-02"
RECAL_JSON_PATH = RECAL_DIR / "recalibration_abstention_audit.json"
RECAL_README_PATH = RECAL_DIR / "README.md"
DOCS_PATH = REPO_ROOT / "docs" / "settlement-007.md"
EXT_PRED_PATH = REPO_ROOT / "studies" / "chembl_external_2026-10-04" / "predictions.csv"

EXPECTED_SCENARIO_BYTES = 16908
EXPECTED_SCENARIO_SHA256 = "c116fd948ed6bd31aa4b4f4145330ab20ae06b77cb656273a021050c145ab475"
EXPECTED_CONTRACT_BYTES = 107744
EXPECTED_CONTRACT_SHA256 = "90c3245a41067833281c309ffb885be0e30c7be7a5256885f92b5f444c2f511e"
EXPECTED_RECAL_JSON_BYTES = 506996
EXPECTED_RECAL_JSON_SHA256 = "c23b5fef83bed2b5f93e258dfd58f13196184bac65e609ebffa0f0a0f281c8d7"
EXPECTED_CONTRIBUTION_BYTES = 31530
EXPECTED_CONTRIBUTION_SHA256 = "90788cfd39e80d395ed5f136f08b704defa166ded2bd43da1dbb47e1daf132ee"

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

HOST_TOKENS = ("/" + "workspace" + "/", "/" + "home" + "/" + "vscode" + "/")


def _load_module_from_path(name: str, path: Path):
    prev = sys.dont_write_bytecode
    sys.dont_write_bytecode = True
    try:
        src_str = str(REPO_ROOT / "src")
        if src_str not in sys.path:
            sys.path.insert(0, src_str)
        spec = importlib.util.spec_from_file_location(name, path)
        assert spec is not None and spec.loader is not None
        module = importlib.util.module_from_spec(spec)
        sys.modules[name] = module
        spec.loader.exec_module(module)
        return module
    finally:
        sys.dont_write_bytecode = prev


class RecalibrationMathTests(unittest.TestCase):
    """Pure-stdlib unit tests for Platt, Temperature, PAV Isotonic, AUROC, and Tanimoto abstention."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.recal = _load_module_from_path("bench_recal_s07", RECAL_MODULE_PATH)

    def test_platt_and_temperature_preserve_rank_order_and_auroc(self) -> None:
        # Overconfident scores with genuine rank separation on val
        y_val = [0, 0, 0, 0, 1, 0, 1, 1, 1, 1, 1, 1]
        p_val = [0.05, 0.15, 0.25, 0.40, 0.45, 0.60, 0.70, 0.80, 0.88, 0.92, 0.96, 0.99]

        y_test = [0, 1, 0, 1, 0, 1, 1, 0]
        p_test = [0.12, 0.35, 0.55, 0.62, 0.74, 0.81, 0.95, 0.97]
        raw_auc = self.recal.compute_auroc(y_test, p_test)
        assert raw_auc is not None

        platt = self.recal.fit_platt_calibrator(y_val, p_val)
        self.assertTrue(platt["strictly_monotone"])
        self.assertGreater(platt["slope_a"], 0.0)
        p_platt = self.recal.apply_platt_calibrator(p_test, platt)
        self.assertTrue(all(0.0 < p < 1.0 for p in p_platt))
        self.assertAlmostEqual(self.recal.compute_auroc(y_test, p_platt), raw_auc, places=12)

        temp = self.recal.fit_temperature_calibrator(y_val, p_val)
        self.assertTrue(temp["strictly_monotone"])
        self.assertGreater(temp["temperature_T"], 0.0)
        p_temp = self.recal.apply_temperature_calibrator(p_test, temp)
        self.assertTrue(all(0.0 < p < 1.0 for p in p_temp))
        self.assertAlmostEqual(self.recal.compute_auroc(y_test, p_temp), raw_auc, places=12)

    def test_pav_isotonic_order_invariance_and_monotonicity(self) -> None:
        # Includes tied probabilities and adjacent violators
        y_val = [0, 1, 0, 0, 1, 1, 0, 1, 1, 1]
        p_val = [0.1, 0.2, 0.2, 0.3, 0.4, 0.4, 0.6, 0.7, 0.85, 0.95]

        iso_fwd = self.recal.fit_pav_isotonic_calibrator(y_val, p_val)
        iso_rev = self.recal.fit_pav_isotonic_calibrator(list(reversed(y_val)), list(reversed(p_val)))
        self.assertEqual(iso_fwd["blocks"], iso_rev["blocks"])

        grid = [i / 20.0 for i in range(21)]
        preds = self.recal.apply_pav_isotonic_calibrator(grid, iso_fwd)
        self.assertTrue(all(0.0 <= v <= 1.0 for v in preds))
        for a, b in zip(preds, preds[1:]):
            self.assertLessEqual(a, b + 1e-12)

    def test_auroc_exact_with_ties_and_single_class(self) -> None:
        self.assertIsNone(self.recal.compute_auroc([1, 1, 1], [0.2, 0.5, 0.9]))
        self.assertIsNone(self.recal.compute_auroc([0, 0], [0.1, 0.8]))
        # Exact tie gives 0.5
        self.assertAlmostEqual(
            self.recal.compute_auroc([0, 1, 0, 1], [0.5, 0.5, 0.5, 0.5]), 0.5, places=12
        )
        # Perfect separation gives 1.0
        self.assertAlmostEqual(
            self.recal.compute_auroc([0, 0, 1, 1], [0.1, 0.2, 0.8, 0.9]), 1.0, places=12
        )

    def test_tanimoto_abstention_sweep_conservation(self) -> None:
        y = [1, 0, 1, 1, 0, 1, 0, 1]
        p = [0.8, 0.7, 0.6, 0.9, 0.2, 0.85, 0.4, 0.75]
        s = [0.15, 0.22, 0.28, 0.34, 0.42, 0.55, 0.62, 0.70]
        curve = self.recal.tanimoto_abstention_sweep(y, p, s)
        self.assertEqual([c["tau"] for c in curve], [0.0, 0.25, 0.3, 0.35, 0.4, 0.5, 0.6])
        for row in curve:
            self.assertEqual(row["retained"]["n"] + row["abstained"]["n"], len(y))
            self.assertAlmostEqual(row["retained_fraction"] + row["abstention_rate"], 1.0, places=6)
        # At tau=0.0, zero rows abstained -> abstained metrics are None
        self.assertEqual(curve[0]["abstained"]["n"], 0)
        self.assertIsNone(curve[0]["abstained"]["auroc"])
        self.assertIsNone(curve[0]["abstained"]["brier_exact"])
        # Retained count is non-increasing with tau
        retained_counts = [row["retained"]["n"] for row in curve]
        self.assertEqual(retained_counts, sorted(retained_counts, reverse=True))

    def test_external_csv_abstention_matches_committed_audit(self) -> None:
        live = self.recal.evaluate_external_abstention_csv(EXT_PRED_PATH)
        committed = json.loads(RECAL_JSON_PATH.read_text(encoding="utf-8"))
        ext_comm = committed["external_holdout_2026_10_04"]
        self.assertEqual(live["n_rows"], 2910)
        self.assertEqual(live["n_rows"], ext_comm["n_rows"])
        for model_key in ("logistic", "hgb"):
            self.assertEqual(
                live["models"][model_key]["tanimoto_abstention"],
                ext_comm["models"][model_key]["tanimoto_abstention"],
            )


class CommittedRecalibrationAuditTests(unittest.TestCase):
    """Verify committed frozen-val recalibration & Tanimoto abstention report integrity."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.raw_bytes = RECAL_JSON_PATH.read_bytes()
        cls.audit = json.loads(cls.raw_bytes.decode("utf-8"))
        cls.readme_text = RECAL_README_PATH.read_text(encoding="utf-8")

    def test_pinned_digest_and_no_host_paths(self) -> None:
        self.assertEqual(len(self.raw_bytes), EXPECTED_RECAL_JSON_BYTES)
        self.assertEqual(hashlib.sha256(self.raw_bytes).hexdigest(), EXPECTED_RECAL_JSON_SHA256)
        json_text = self.raw_bytes.decode("utf-8")
        for token in HOST_TOKENS:
            self.assertNotIn(token, json_text)
            self.assertNotIn(token, self.readme_text)

    def test_strict_val_only_non_leakage_and_parity(self) -> None:
        self.assertEqual(self.audit["schema"], "mtor-recalibration-abstention-audit/1")
        self.assertFalse(self.audit["test_or_external_labels_used_in_fit"])
        self.assertTrue(self.audit["split_file_unchanged"])
        self.assertFalse(self.audit["decision_threshold_changed"])
        self.assertEqual(self.audit["dataset_summary"]["val_partition_rows"], 56)
        parity = self.audit["metrics_json_parity_check"]
        self.assertEqual(parity["checked_entries"], 12)
        self.assertTrue(parity["all_brier_scores_match"])
        self.assertTrue(parity["all_auroc_match"])
        self.assertTrue(parity["all_auprc_match"])

        for split_type in ("scaffold", "random"):
            for model_name in ("baseline", "contender"):
                cals = self.audit["internal_splits"][split_type][model_name]["val_fitted_calibrators"]
                for seed_key in ("42", "123", "456"):
                    self.assertEqual(cals[seed_key]["platt"]["n_val"], 56)
                    self.assertEqual(cals[seed_key]["temperature"]["n_val"], 56)
                    self.assertEqual(cals[seed_key]["isotonic"]["n_val"], 56)

    def test_monotone_recalibration_cannot_rescue_external_discrimination(self) -> None:
        ext_models = self.audit["external_holdout_2026_10_04"]["models"]
        for model_key, expected_auc in (("logistic", 0.5508), ("hgb", 0.4736)):
            methods = ext_models[model_key]["methods"]
            u_auc = methods["uncalibrated"]["summary_across_seeds"]["auroc"]["mean"]
            p_auc = methods["platt"]["summary_across_seeds"]["auroc"]["mean"]
            t_auc = methods["temperature"]["summary_across_seeds"]["auroc"]["mean"]
            self.assertAlmostEqual(u_auc, expected_auc, places=3)
            self.assertAlmostEqual(p_auc, u_auc, places=6)
            self.assertAlmostEqual(t_auc, u_auc, places=6)
            for method in ("uncalibrated", "platt", "temperature", "isotonic"):
                summ = methods[method]["summary_across_seeds"]
                self.assertLess(summ["brier_skill_score"]["mean"], 0.0)
                self.assertLess(summ["resolution_equal_width"]["mean"], 0.01)

            # Tanimoto abstention sweep covers all 7 thresholds and stays negative BSS
            curve = ext_models[model_key]["tanimoto_abstention"]["summary_across_seeds"]
            self.assertEqual(
                [r["tau"] for r in curve], [0.0, 0.25, 0.3, 0.35, 0.4, 0.5, 0.6]
            )
            for row in curve:
                self.assertLess(row["retained"]["brier_skill_score"]["mean"], 0.0)


class VirtualCellIntakeTests(unittest.TestCase):
    """Verify read-only curated virtual-cell intake fixtures and zero host-path leakage."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.intake = _load_module_from_path("atlas_vc_intake_s07", INTAKE_PATH)

    def test_curated_anchors_and_byte_exact_fixtures(self) -> None:
        anchors = self.intake.load_curated_anchors(REPO_ROOT)
        self.assertEqual(
            set(anchors["compounds"].keys()),
            {"Rapamycin", "Dasatinib", "Navitoclax", "Metformin", "Spermidine"},
        )
        self.assertEqual(anchors["compounds"]["Rapamycin"]["target_id"], "CHEMBL2842")
        self.assertEqual(anchors["compounds"]["Rapamycin"]["target_symbol"], "MTOR")
        self.assertEqual(anchors["compounds"]["Dasatinib"]["target_symbol"], "SRC")
        self.assertEqual(anchors["compounds"]["Navitoclax"]["target_symbol"], "BCL2")
        self.assertEqual(anchors["compounds"]["Metformin"]["target_symbol"], "PRKAA1")
        self.assertEqual(anchors["compounds"]["Spermidine"]["target_symbol"], "EP300")
        self.assertEqual(anchors["chembl575929"]["molecule_chembl_id"], "CHEMBL575929")

        summary = self.intake.check_fixtures(repo_root=REPO_ROOT)
        self.assertEqual(len(summary), 4)
        expected_schemas = {
            "tahoe-x1-geroscience-intake.json": "tahoe-x1-request/1",
            "cellgemma-geroscience-intake.json": "cellgemma-perturbation-request/1",
            "omtx-mtor-lula-intake.json": "omtx-screen-request/1",
            "c2s-scale-geroscience-intake.json": "c2s-scale-request/1",
        }
        for fname, schema_ver in expected_schemas.items():
            self.assertEqual(summary[fname]["schema_version"], schema_ver)
            raw = (FIXTURES_DIR / fname).read_text(encoding="utf-8")
            self.assertIn("in_silico_or_synthetic_only", raw)
            self.assertIn("CHEMBL575929", raw)
            for token in HOST_TOKENS:
                self.assertNotIn(token, raw)

    def test_intake_cli_check_passes(self) -> None:
        env = dict(os.environ)
        env["PYTHONPATH"] = str(REPO_ROOT / "src")
        proc = subprocess.run(
            [sys.executable, "-B", "-m", "atlas.virtual_cell_intake", "check"],
            cwd=REPO_ROOT,
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr + proc.stdout)


class Settlement007ContributionTests(unittest.TestCase):
    """Verify vendored pins, contribution v5, virtual_cell_tool_hooks, and fail-closed guards."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.contract = _load_module_from_path("atlas_s07_contract", CONTRACT_PATH)
        cls.s07 = _load_module_from_path("atlas_s07_emitter", EMITTER_PATH)

    def test_vendored_pins_byte_identical(self) -> None:
        c_raw = CONTRACT_PATH.read_bytes()
        s_raw = SCENARIO_PATH.read_bytes()
        self.assertEqual(len(c_raw), EXPECTED_CONTRACT_BYTES)
        self.assertEqual(hashlib.sha256(c_raw).hexdigest(), EXPECTED_CONTRACT_SHA256)
        self.assertEqual(len(s_raw), EXPECTED_SCENARIO_BYTES)
        self.assertEqual(hashlib.sha256(s_raw).hexdigest(), EXPECTED_SCENARIO_SHA256)

    def test_contribution_v5_determinism_links_hooks_and_boundaries(self) -> None:
        scenario, scenario_sha = self.contract.load_scenario(SCENARIO_PATH)
        committed_obj, committed_bytes = self.contract.load_strict_json(CONTRIBUTION_PATH)
        self.assertEqual(len(committed_bytes), EXPECTED_CONTRIBUTION_BYTES)
        self.assertEqual(
            hashlib.sha256(committed_bytes).hexdigest(), EXPECTED_CONTRIBUTION_SHA256
        )

        rebuilt = self.s07.build_contribution(repo_root=REPO_ROOT)
        self.assertEqual(self.contract.canonical_json_bytes(rebuilt), committed_bytes)
        self.assertEqual(
            self.contract.validate_contribution(
                committed_obj, scenario, scenario_sha, repo_root=REPO_ROOT, raise_on_error=False
            ),
            [],
        )

        self.assertEqual(committed_obj["schema"], "operations-contribution/5")
        self.assertEqual(committed_obj["scenario_id"], "settlement-007")
        self.assertEqual(committed_obj["capabilities"], [])

        # All 11 empirical hallmark links preserved, pending, 0 E4, epigenetic locked at E1
        links = committed_obj["longevity_links"]
        self.assertEqual(len(links), 11)
        by_hallmark = {lnk["hallmarks"][0]: lnk for lnk in links}
        self.assertEqual(
            {h: lnk["evidence_depth"] for h, lnk in by_hallmark.items()},
            EXPECTED_HALLMARK_DEPTH,
        )
        for lnk in links:
            self.assertEqual(lnk["owner_review_status"], "pending")
            self.assertNotEqual(lnk["evidence_depth"], "E4_human_or_lifespan")

        # Live dependencies only; zero anagen or retired repos
        dep_repos = sorted(d["on_repo"] for d in committed_obj["dependencies"])
        self.assertEqual(dep_repos, EXPECTED_DEPENDENCIES)
        self.assertTrue(set(dep_repos).isdisjoint(RETIRED_OR_FORBIDDEN_DEPS))

        # 4 virtual_cell_tool_hooks strictly capped at in_silico_or_synthetic_only
        hooks = committed_obj["virtual_cell_tool_hooks"]
        self.assertEqual(len(hooks), 4)
        self.assertEqual(
            sorted(h["model_family"] for h in hooks),
            ["c2s-scale", "cellgemma", "omtx", "tahoe-x1"],
        )
        for hook in hooks:
            self.assertEqual(hook["adapter_status"], "offline_dry_run_fixture")
            self.assertEqual(hook["evidence_depth_cap"], "in_silico_or_synthetic_only")
            self.assertIs(hook["wet_lab_validation_required"], True)
            self.assertIs(hook["clinical_or_therapeutic_authorized"], False)
            self.assertTrue((REPO_ROOT / hook["source_ref"]).is_file())

        # Zero host paths in contribution and docs/settlement-007.md
        contrib_text = committed_bytes.decode("utf-8")
        docs_text = DOCS_PATH.read_text(encoding="utf-8")
        for token in HOST_TOKENS:
            self.assertNotIn(token, contrib_text)
            self.assertNotIn(token, docs_text)

    def test_contract_rejects_hook_elevation_and_clinical_authorization(self) -> None:
        scenario, scenario_sha = self.contract.load_scenario(SCENARIO_PATH)
        base_obj, _ = self.contract.load_strict_json(CONTRIBUTION_PATH)

        bad_cap = copy.deepcopy(base_obj)
        bad_cap["virtual_cell_tool_hooks"][0]["evidence_depth_cap"] = "E2_target_engagement"
        errs = self.contract.validate_contribution(
            bad_cap, scenario, scenario_sha, repo_root=REPO_ROOT, raise_on_error=False
        )
        self.assertTrue(any("evidence_depth_cap" in e for e in errs), errs)

        bad_clin = copy.deepcopy(base_obj)
        bad_clin["virtual_cell_tool_hooks"][0]["clinical_or_therapeutic_authorized"] = True
        errs = self.contract.validate_contribution(
            bad_clin, scenario, scenario_sha, repo_root=REPO_ROOT, raise_on_error=False
        )
        self.assertTrue(any("clinical_or_therapeutic_authorized" in e for e in errs), errs)

    def test_settlement_007_cli_check_passes(self) -> None:
        env = dict(os.environ)
        env["PYTHONPATH"] = str(REPO_ROOT / "src")
        proc = subprocess.run(
            [sys.executable, "-B", "-m", "atlas.settlement_007", "check"],
            cwd=REPO_ROOT,
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr + proc.stdout)


if __name__ == "__main__":
    unittest.main()

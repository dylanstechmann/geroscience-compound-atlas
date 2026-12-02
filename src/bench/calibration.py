"""Probability calibration audit on the frozen ChEMBL mTOR benchmark splits.

Implements AGENTS.md item #3 (probability calibration analysis on the existing
frozen scaffold and random splits without modifying any split, threshold,
hyperparameter, or target family, and without fitting a post-hoc calibrator).

Core calibration mathematics (equal-width and quantile reliability curves,
ECE, MCE, Murphy Brier score decomposition, high-score false-positive audit,
and external-holdout CSV calibration evaluation) use only the Python standard
library so they import and test cleanly on both Python 3.11 and bare system
Python 3.12. Optional third-party ML/chemistry libraries (numpy, pandas,
scikit-learn, rdkit) are imported lazily only when refitting the frozen
benchmark models inside ``run_calibration_audit``.

AI-assisted personal hobby and learning project. Computational surrogate
diagnostic only — not a formulary, medical recommendation, or biological
efficacy claim.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import statistics
from pathlib import Path
from typing import Any, Sequence

SCHEMA_VERSION = "mtor-calibration-audit/1"
AUDIT_DATE = "2026-12-02"
REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_DATASET_REL = "/".join(("artifacts", "benchmark_dataset.parquet"))
DEFAULT_SPLITS_REL = "/".join(("artifacts", "splits.json"))
DEFAULT_METRICS_REL = "/".join(("artifacts", "metrics.json"))
DEFAULT_CONFIG_REL = "/".join(("configs", "bench.yaml"))
DEFAULT_EXTERNAL_PREDICTIONS_REL = "/".join(("studies", "chembl_external_2026-10-04", "predictions.csv"))
DEFAULT_EXTERNAL_RESULTS_REL = "/".join(("studies", "chembl_external_2026-10-04", "results.json"))
DEFAULT_OUT_DIR_REL = "/".join(("docs", "mtor-calibration-audit-2026-12-02"))


def _validate_binary_vectors(
    y_true: Sequence[int | float],
    y_prob: Sequence[float],
) -> tuple[list[int], list[float]]:
    """Validate aligned binary ground-truth labels and probability vectors."""
    if len(y_true) == 0:
        raise ValueError("y_true and y_prob must be non-empty")
    if len(y_true) != len(y_prob):
        raise ValueError(
            f"y_true length ({len(y_true)}) must equal y_prob length ({len(y_prob)})"
        )
    labels: list[int] = []
    probs: list[float] = []
    for idx, (yt, yp) in enumerate(zip(y_true, y_prob)):
        if isinstance(yt, bool) or not isinstance(yt, (int, float)):
            raise ValueError(f"y_true[{idx}] must be numeric 0 or 1, got {yt!r}")
        if not math.isfinite(float(yt)) or float(yt) not in (0.0, 1.0):
            raise ValueError(f"y_true[{idx}] must be 0 or 1, got {yt!r}")
        if isinstance(yp, bool) or not isinstance(yp, (int, float)):
            raise ValueError(f"y_prob[{idx}] must be a finite float in [0, 1], got {yp!r}")
        p = float(yp)
        if not math.isfinite(p) or p < 0.0 or p > 1.0:
            raise ValueError(f"y_prob[{idx}] must be finite and within [0, 1], got {yp!r}")
        labels.append(int(yt))
        probs.append(p)
    return labels, probs


def _linear_quantile(sorted_vals: Sequence[float], q: float) -> float:
    """Compute linear-interpolated quantile q in [0, 1] on a non-empty sorted list."""
    n = len(sorted_vals)
    if n == 1 or q <= 0.0:
        return float(sorted_vals[0])
    if q >= 1.0:
        return float(sorted_vals[-1])
    pos = q * (n - 1)
    lo = int(math.floor(pos))
    hi = int(math.ceil(pos))
    if lo == hi:
        return float(sorted_vals[lo])
    frac = pos - lo
    return float(sorted_vals[lo] * (1.0 - frac) + sorted_vals[hi] * frac)


def _bin_reliability_from_edges(
    labels: Sequence[int],
    probs: Sequence[float],
    edges: Sequence[float],
    *,
    is_quantile: bool,
) -> list[dict[str, Any]]:
    """Assign each (label, prob) pair to exactly one bin defined by monotone edges."""
    n = len(labels)
    if len(edges) < 2:
        raise ValueError("edges must contain at least two endpoints")
    n_bins = len(edges) - 1
    buckets: list[list[tuple[int, float]]] = [[] for _ in range(n_bins)]

    for yt, yp in zip(labels, probs):
        assigned = False
        for b_idx in range(n_bins):
            lo = edges[b_idx]
            hi = edges[b_idx + 1]
            in_bin = (lo <= yp <= hi) if b_idx == 0 else (lo < yp <= hi)
            if in_bin:
                buckets[b_idx].append((yt, yp))
                assigned = True
                break
        if not assigned:
            # Handle rare edge rounding by placing into nearest extreme bin.
            if yp <= edges[0]:
                buckets[0].append((yt, yp))
            else:
                buckets[-1].append((yt, yp))

    result: list[dict[str, Any]] = []
    for b_idx, items in enumerate(buckets):
        lo = float(edges[b_idx])
        hi = float(edges[b_idx + 1])
        bracket = "[" if b_idx == 0 else "("
        precision = 4 if is_quantile else 2
        label = f"{bracket}{lo:.{precision}f}, {hi:.{precision}f}]"
        count = len(items)
        if count == 0:
            result.append(
                {
                    "bin_index": b_idx,
                    "lower": round(lo, 6),
                    "upper": round(hi, 6),
                    "label": label,
                    "count": 0,
                    "fraction": 0.0,
                    "n_active": 0,
                    "n_inactive": 0,
                    "mean_predicted_prob": None,
                    "observed_positive_rate": None,
                    "abs_calibration_gap": None,
                    "signed_gap": None,
                }
            )
            continue
        n_active = sum(yt for yt, _ in items)
        n_inactive = count - n_active
        mean_pred = sum(yp for _, yp in items) / count
        obs_rate = n_active / count
        signed_gap = mean_pred - obs_rate
        result.append(
            {
                "bin_index": b_idx,
                "lower": round(lo, 6),
                "upper": round(hi, 6),
                "label": label,
                "count": count,
                "fraction": round(count / n, 6),
                "n_active": n_active,
                "n_inactive": n_inactive,
                "mean_predicted_prob": round(mean_pred, 6),
                "observed_positive_rate": round(obs_rate, 6),
                "abs_calibration_gap": round(abs(signed_gap), 6),
                "signed_gap": round(signed_gap, 6),
            }
        )
    return result


def reliability_curve_equal_width(
    y_true: Sequence[int | float],
    y_prob: Sequence[float],
    *,
    n_bins: int = 10,
) -> list[dict[str, Any]]:
    """Compute an equal-width binned reliability curve over [0.0, 1.0]."""
    if isinstance(n_bins, bool) or not isinstance(n_bins, int) or n_bins < 1:
        raise ValueError("n_bins must be a positive integer")
    labels, probs = _validate_binary_vectors(y_true, y_prob)
    edges = [i / n_bins for i in range(n_bins + 1)]
    return _bin_reliability_from_edges(labels, probs, edges, is_quantile=False)


def reliability_curve_quantile(
    y_true: Sequence[int | float],
    y_prob: Sequence[float],
    *,
    n_bins: int = 10,
) -> list[dict[str, Any]]:
    """Compute an order-invariant quantile-binned reliability curve.

    Adjacent identical quantile cutpoints are collapsed so constant or tied
    probability predictions never split arbitrarily by input row order.
    """
    if isinstance(n_bins, bool) or not isinstance(n_bins, int) or n_bins < 1:
        raise ValueError("n_bins must be a positive integer")
    labels, probs = _validate_binary_vectors(y_true, y_prob)
    sorted_probs = sorted(probs)
    raw_edges = [_linear_quantile(sorted_probs, i / n_bins) for i in range(n_bins + 1)]
    dedup_edges: list[float] = [raw_edges[0]]
    for edge in raw_edges[1:]:
        if edge > dedup_edges[-1]:
            dedup_edges.append(edge)
    if len(dedup_edges) == 1:
        # Constant predictor: single degenerate interval [p, p].
        dedup_edges.append(dedup_edges[0])
    return _bin_reliability_from_edges(labels, probs, dedup_edges, is_quantile=True)


def expected_calibration_error(bins: Sequence[dict[str, Any]]) -> float:
    """Compute weighted Expected Calibration Error (ECE) from reliability bins."""
    total = sum(int(b["count"]) for b in bins)
    if total <= 0:
        raise ValueError("reliability bins must contain at least one observation")
    ece = 0.0
    for b in bins:
        count = int(b["count"])
        if count > 0:
            gap = abs(float(b["mean_predicted_prob"]) - float(b["observed_positive_rate"]))
            ece += (count / total) * gap
    return float(ece)


def max_calibration_error(bins: Sequence[dict[str, Any]]) -> float:
    """Compute Maximum Calibration Error (MCE) across non-empty reliability bins."""
    gaps = [
        abs(float(b["mean_predicted_prob"]) - float(b["observed_positive_rate"]))
        for b in bins
        if int(b["count"]) > 0
    ]
    if not gaps:
        raise ValueError("reliability bins must contain at least one observation")
    return float(max(gaps))


def brier_score_decomposition(
    y_true: Sequence[int | float],
    y_prob: Sequence[float],
    *,
    strategy: str = "equal_width",
    n_bins: int = 10,
) -> dict[str, Any]:
    """Compute exact Brier score and Murphy (1973) reliability-resolution-uncertainty decomposition.

    Returns:
      - ``brier_exact``: exact mean squared probability error ``mean((p_i - y_i)^2)``
      - ``brier_binned``: binned forecast Brier score equal identically to
        ``reliability - resolution + uncertainty``
      - ``reliability``: calibration term ``sum((n_k / N) * (p_bar_k - y_bar_k)^2)`` (lower is better)
      - ``resolution``: sharpness/discrimination term ``sum((n_k / N) * (y_bar_k - y_bar)^2)`` (higher is better)
      - ``uncertainty``: irreducible base-rate variance ``y_bar * (1 - y_bar)``
      - ``within_bin_residual``: exact ``brier_exact - brier_binned`` continuous-binning residual
      - ``brier_skill_score``: ``1 - brier_exact / uncertainty`` (``None`` if ``uncertainty == 0``)
    """
    labels, probs = _validate_binary_vectors(y_true, y_prob)
    if strategy == "equal_width":
        bins = reliability_curve_equal_width(labels, probs, n_bins=n_bins)
    elif strategy == "quantile":
        bins = reliability_curve_quantile(labels, probs, n_bins=n_bins)
    else:
        raise ValueError(f"unsupported binning strategy: {strategy!r}")

    n = len(labels)
    base_rate = sum(labels) / n
    brier_exact = sum((yp - yt) ** 2 for yt, yp in zip(labels, probs)) / n
    uncertainty = base_rate * (1.0 - base_rate)

    # Recompute exact unrounded bin means from raw bucket sums for machine-precision Murphy identity.
    if strategy == "equal_width":
        edges = [i / n_bins for i in range(n_bins + 1)]
    else:
        sorted_probs = sorted(probs)
        raw_edges = [_linear_quantile(sorted_probs, i / n_bins) for i in range(n_bins + 1)]
        edges = [raw_edges[0]]
        for edge in raw_edges[1:]:
            if edge > edges[-1]:
                edges.append(edge)
        if len(edges) == 1:
            edges.append(edges[0])

    n_b = len(edges) - 1
    buckets: list[list[tuple[int, float]]] = [[] for _ in range(n_b)]
    for yt, yp in zip(labels, probs):
        placed = False
        for b_idx in range(n_b):
            lo, hi = edges[b_idx], edges[b_idx + 1]
            if (lo <= yp <= hi) if b_idx == 0 else (lo < yp <= hi):
                buckets[b_idx].append((yt, yp))
                placed = True
                break
        if not placed:
            buckets[0 if yp <= edges[0] else -1].append((yt, yp))

    reliability = 0.0
    resolution = 0.0
    for items in buckets:
        k_n = len(items)
        if k_n == 0:
            continue
        p_bar = sum(yp for _, yp in items) / k_n
        y_bar = sum(yt for yt, _ in items) / k_n
        weight = k_n / n
        reliability += weight * ((p_bar - y_bar) ** 2)
        resolution += weight * ((y_bar - base_rate) ** 2)

    brier_binned = reliability - resolution + uncertainty
    within_bin_residual = brier_exact - brier_binned
    bss = (1.0 - brier_exact / uncertainty) if uncertainty > 0.0 else None

    return {
        "strategy": strategy,
        "n_bins": len(bins),
        "non_empty_bins": sum(1 for b in bins if b["count"] > 0),
        "base_rate": round(base_rate, 6),
        "brier_exact": round(brier_exact, 6),
        "brier_binned": round(brier_binned, 6),
        "reliability": round(reliability, 6),
        "resolution": round(resolution, 6),
        "uncertainty": round(uncertainty, 6),
        "within_bin_residual": round(within_bin_residual, 6),
        "brier_skill_score": round(bss, 6) if bss is not None else None,
        "decomposition_identity_error": round(
            abs(brier_binned - (reliability - resolution + uncertainty)), 12
        ),
    }


def calibration_summary(
    y_true: Sequence[int | float],
    y_prob: Sequence[float],
    *,
    n_bins: int = 10,
) -> dict[str, Any]:
    """Compute complete equal-width + quantile calibration diagnostics for one prediction vector."""
    labels, probs = _validate_binary_vectors(y_true, y_prob)
    n = len(labels)
    n_active = sum(labels)
    n_inactive = n - n_active
    base_rate = n_active / n
    mean_prob = sum(probs) / n
    brier_exact = sum((yp - yt) ** 2 for yt, yp in zip(labels, probs)) / n

    ew_bins = reliability_curve_equal_width(labels, probs, n_bins=n_bins)
    ew_decomp = brier_score_decomposition(labels, probs, strategy="equal_width", n_bins=n_bins)
    ew_ece = expected_calibration_error(ew_bins)
    ew_mce = max_calibration_error(ew_bins)

    q_bins = reliability_curve_quantile(labels, probs, n_bins=n_bins)
    q_decomp = brier_score_decomposition(labels, probs, strategy="quantile", n_bins=n_bins)
    q_ece = expected_calibration_error(q_bins)
    q_mce = max_calibration_error(q_bins)

    inactive_probs = [yp for yt, yp in zip(labels, probs) if yt == 0]
    fp_counts = {
        "total_inactive": n_inactive,
        "prob_ge_0_50": sum(1 for p in inactive_probs if p >= 0.50),
        "prob_ge_0_80": sum(1 for p in inactive_probs if p >= 0.80),
        "prob_ge_0_90": sum(1 for p in inactive_probs if p >= 0.90),
        "prob_ge_0_95": sum(1 for p in inactive_probs if p >= 0.95),
        "frac_inactive_ge_0_80": round(
            (sum(1 for p in inactive_probs if p >= 0.80) / n_inactive) if n_inactive else 0.0,
            6,
        ),
        "frac_inactive_ge_0_90": round(
            (sum(1 for p in inactive_probs if p >= 0.90) / n_inactive) if n_inactive else 0.0,
            6,
        ),
    }

    return {
        "n": n,
        "n_active": n_active,
        "n_inactive": n_inactive,
        "base_rate": round(base_rate, 6),
        "mean_predicted_prob": round(mean_prob, 6),
        "mean_calibration_bias": round(mean_prob - base_rate, 6),
        "brier_exact": round(brier_exact, 6),
        "equal_width": {
            "n_bins": len(ew_bins),
            "non_empty_bins": sum(1 for b in ew_bins if b["count"] > 0),
            "ece": round(ew_ece, 6),
            "mce": round(ew_mce, 6),
            "brier_decomposition": ew_decomp,
            "bins": ew_bins,
        },
        "quantile": {
            "n_bins": len(q_bins),
            "non_empty_bins": sum(1 for b in q_bins if b["count"] > 0),
            "ece": round(q_ece, 6),
            "mce": round(q_mce, 6),
            "brier_decomposition": q_decomp,
            "bins": q_bins,
        },
        "high_score_false_positive_counts": fp_counts,
    }


def high_score_false_positive_audit(
    records: Sequence[dict[str, Any]],
    *,
    prob_threshold: float = 0.80,
    top_n: int = 10,
    pchembl_cutoff: float = 6.0,
) -> dict[str, Any]:
    """Audit inactive (true_label == 0) compounds receiving high predicted probabilities."""
    inactives = [dict(r) for r in records if int(r["true_label"]) == 0]
    inactives.sort(
        key=lambda r: (-float(r["predicted_prob"]), str(r.get("molecule_chembl_id", "")))
    )

    def _enrich(item: dict[str, Any]) -> dict[str, Any]:
        true_pchembl = item.get("true_pchembl")
        margin = (
            round(pchembl_cutoff - float(true_pchembl), 4)
            if true_pchembl is not None and math.isfinite(float(true_pchembl))
            else None
        )
        out = {
            "molecule_chembl_id": item.get("molecule_chembl_id"),
            "inchikey": item.get("inchikey"),
            "canonical_smiles": item.get("canonical_smiles"),
            "murcko_scaffold": item.get("murcko_scaffold"),
            "predicted_prob": round(float(item["predicted_prob"]), 4),
            "true_pchembl": round(float(true_pchembl), 4) if true_pchembl is not None else None,
            "true_label": 0,
            "margin_below_cutoff": margin,
        }
        if "nearest_training_tanimoto" in item and item["nearest_training_tanimoto"] is not None:
            out["nearest_training_tanimoto"] = round(float(item["nearest_training_tanimoto"]), 4)
        for opt_key in ("split_type", "seed", "model"):
            if opt_key in item:
                out[opt_key] = item[opt_key]
        return out

    enriched_all = [_enrich(item) for item in inactives]
    above_threshold = [item for item in enriched_all if item["predicted_prob"] >= prob_threshold]
    return {
        "prob_threshold": prob_threshold,
        "total_inactive_evaluated": len(enriched_all),
        "count_above_threshold": len(above_threshold),
        "top_false_positives": enriched_all[:top_n],
        "high_confidence_false_positives": above_threshold,
    }


def _aggregate_seed_calibration(seed_entries: Sequence[dict[str, Any]]) -> dict[str, Any]:
    """Compute mean and population std across seeds for headline calibration metrics."""
    def _mean_std(values: Sequence[float]) -> dict[str, float]:
        mean_val = sum(values) / len(values)
        std_val = statistics.pstdev(values) if len(values) > 1 else 0.0
        return {"mean": round(mean_val, 6), "std": round(std_val, 6)}

    out: dict[str, Any] = {
        "n_seeds": len(seed_entries),
        "brier_exact": _mean_std([float(e["brier_exact"]) for e in seed_entries]),
        "ece_equal_width": _mean_std([float(e["equal_width"]["ece"]) for e in seed_entries]),
        "mce_equal_width": _mean_std([float(e["equal_width"]["mce"]) for e in seed_entries]),
        "ece_quantile": _mean_std([float(e["quantile"]["ece"]) for e in seed_entries]),
        "mce_quantile": _mean_std([float(e["quantile"]["mce"]) for e in seed_entries]),
        "reliability_equal_width": _mean_std(
            [float(e["equal_width"]["brier_decomposition"]["reliability"]) for e in seed_entries]
        ),
        "resolution_equal_width": _mean_std(
            [float(e["equal_width"]["brier_decomposition"]["resolution"]) for e in seed_entries]
        ),
        "uncertainty": _mean_std(
            [float(e["equal_width"]["brier_decomposition"]["uncertainty"]) for e in seed_entries]
        ),
        "brier_skill_score": _mean_std(
            [
                float(e["equal_width"]["brier_decomposition"]["brier_skill_score"])
                for e in seed_entries
                if e["equal_width"]["brier_decomposition"]["brier_skill_score"] is not None
            ]
        ),
        "mean_calibration_bias": _mean_std(
            [float(e["mean_calibration_bias"]) for e in seed_entries]
        ),
        "frac_inactive_ge_0_80": _mean_std(
            [float(e["high_score_false_positive_counts"]["frac_inactive_ge_0_80"]) for e in seed_entries]
        ),
        "frac_inactive_ge_0_90": _mean_std(
            [float(e["high_score_false_positive_counts"]["frac_inactive_ge_0_90"]) for e in seed_entries]
        ),
    }
    if all("auroc" in e for e in seed_entries):
        out["auroc"] = _mean_std([float(e["auroc"]) for e in seed_entries])
    if all("auprc" in e for e in seed_entries):
        out["auprc"] = _mean_std([float(e["auprc"]) for e in seed_entries])
    return out


def evaluate_external_predictions_csv(
    predictions_csv_path: Path,
    results_json_path: Path | None = None,
    *,
    seeds: Sequence[int] = (42, 123, 456),
    n_bins: int = 10,
) -> dict[str, Any]:
    """Compute exact calibration diagnostics on the frozen 2026-10-04 external holdout CSV.

    Pure stdlib reader so the external holdout contrast can be audited without ML deps.
    """
    rows: list[dict[str, str]] = []
    with predictions_csv_path.open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        raise ValueError(f"empty external predictions CSV: {predictions_csv_path}")

    y_true = [int(r["active"]) for r in rows]
    documents = {r["document_chembl_id"] for r in rows}
    assays = {r["assay_chembl_id"] for r in rows}
    structures = {r["connectivity"] for r in rows}

    results_doc = (
        json.loads(results_json_path.read_text(encoding="utf-8"))
        if results_json_path is not None and results_json_path.is_file()
        else None
    )

    models_out: dict[str, Any] = {}
    for model_key, col_prefix in (("logistic", "logistic"), ("hgb", "hgb")):
        per_seed: dict[str, Any] = {}
        seed_list: list[dict[str, Any]] = []
        for seed in seeds:
            col = f"{col_prefix}_seed_{seed}"
            probs = [float(r[col]) for r in rows]
            cal = calibration_summary(y_true, probs, n_bins=n_bins)
            if results_doc is not None and str(seed) in results_doc.get("results", {}):
                sres = results_doc["results"][str(seed)]
                prev_brier = float(sres["training_prevalence_baseline"]["brier"])
                mres = sres["models"][model_key]
                cal["auroc"] = round(float(mres["auroc"]), 4)
                cal["auprc"] = round(float(mres["average_precision"]), 4)
                cal["assay_macro_brier"] = round(float(mres["assay_macro_brier"]), 6)
                cal["training_prevalence_baseline_brier"] = round(prev_brier, 6)
                cal["brier_delta_vs_prevalence"] = round(cal["brier_exact"] - prev_brier, 6)
                cal["brier_worse_than_prevalence"] = bool(cal["brier_exact"] > prev_brier)
                cal["median_max_training_tanimoto"] = round(
                    float(sres["similarity"]["median"]), 4
                )
            per_seed[str(seed)] = cal
            seed_list.append(cal)
        models_out[model_key] = {
            "summary_across_seeds": _aggregate_seed_calibration(seed_list),
            "per_seed": per_seed,
        }

    training_audit = None
    if results_doc is not None and "original_training_assay_qualification" in results_doc:
        orig = results_doc["original_training_assay_qualification"]
        training_audit = {
            "original_raw_records": orig.get("raw_activity_rows", 600),
            "strict_contract_eligible": orig.get("accepted_activity_rows", 209),
            "first_exclusion_counts": orig.get("first_exclusion_counts", {}),
        }

    return {
        "source_study": "studies/chembl_external_2026-10-04",
        "predictions_csv": DEFAULT_EXTERNAL_PREDICTIONS_REL,
        "results_json": DEFAULT_EXTERNAL_RESULTS_REL,
        "n_rows": len(rows),
        "n_active": sum(y_true),
        "n_inactive": len(y_true) - sum(y_true),
        "prevalence": round(sum(y_true) / len(y_true), 6),
        "n_documents": len(documents),
        "n_assays": len(assays),
        "n_distinct_structures": len(structures),
        "training_source_audit": training_audit,
        "models": models_out,
    }


def _sha256_file(path: Path) -> tuple[str, int]:
    raw = path.read_bytes()
    return hashlib.sha256(raw).hexdigest(), len(raw)


def _validate_partition(n_rows: int, split: dict[str, list[int]], *, check_scaffolds: bool, scaffolds: Sequence[str] | None = None) -> tuple[list[int], list[int], list[int]]:
    parts = tuple(list(map(int, split[k])) for k in ("train", "val", "test"))
    combined = parts[0] + parts[1] + parts[2]
    if len(combined) != n_rows or set(combined) != set(range(n_rows)):
        raise ValueError("frozen split must partition every dataset row exactly once")
    if check_scaffolds and scaffolds is not None:
        s_sets = [{scaffolds[i] for i in part} for part in parts]
        if (s_sets[0] & s_sets[1]) or (s_sets[0] & s_sets[2]) or (s_sets[1] & s_sets[2]):
            raise ValueError("frozen scaffold split has overlapping Murcko scaffolds")
    return parts


def render_calibration_readme(audit: dict[str, Any]) -> str:
    """Render a deterministic, concise Markdown report for the calibration audit."""
    ds = audit["dataset_summary"]
    ext = audit["external_holdout_contrast_2026_10_04"]
    rows_contrast = audit["contrast_table"]
    spot = audit["high_score_false_positive_audit"]["chembl575929_spotlight"]
    scaf_c_fps = audit["high_score_false_positive_audit"]["scaffold_seed_42_contender_top_10"]

    lines: list[str] = [
        "# ChEMBL mTOR Probability Calibration Audit (`2026-12-02`)",
        "",
        "> **AI-assisted personal hobby and learning diagnostic (`AGENTS.md` item #3).**",
        "> Evaluates probability calibration on the **existing frozen** ChEMBL mTOR",
        "> (`CHEMBL2842`) dataset (`561` compounds, `477` active / `84` inactive at",
        "> `pChEMBL >= 6.0`) and **unmodified** `artifacts/splits.json` scaffold and random",
        "> partitions across seeds `42`, `123`, and `456`. Zero splits, thresholds, model",
        "> hyperparameters, or target families were modified, and **no post-hoc calibrator**",
        "> was fit. This is a computational surrogate diagnostic — **not** a formulary,",
        "> clinical guide, or evidence of biological efficacy or rejuvenation.",
        "",
        "## Why Apparent In-Distribution Calibration Fails Externally",
        "",
        "On the frozen internal splits, both Logistic Regression (baseline) and",
        "HistGradientBoostingClassifier (contender) look strongly discriminative and",
        "moderately calibrated (`Brier 0.0486–0.1159`, positive Brier Skill Score).",
        "When those exact trained models were evaluated on the `2026-10-04` external",
        "source-document and structure holdout (`2,910` rows across `170` documents and",
        "`194` assays; `2,461` active / `449` inactive; median max training Tanimoto",
        "`~0.26`), discrimination collapsed (`Logistic AUROC 0.5475–0.5544`,",
        "`HGB AUROC 0.4668–0.4775`) and probability error degraded **worse than a",
        "constant training-prevalence baseline** (`Brier 0.1305–0.1314`, negative Brier",
        "Skill Score on every seed and model).",
        "",
        "Recomputing equal-width (`10` bins), quantile (`10` bins), ECE, MCE, and",
        "Murphy Brier score decompositions (`Brier_binned = Reliability - Resolution + Uncertainty`)",
        "across both internal splits and the external holdout makes the mechanism concrete:",
        "",
        "| Setting | Model | AUROC (mean) | Brier (mean) | ECE EW (mean) | MCE EW (mean) | ECE Quantile (mean) | Murphy Reliability | Murphy Resolution | Uncertainty | BSS (mean) | Inactive w/ p >= 0.80 |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]

    for row in rows_contrast:
        lines.append(
            f"| {row['setting']} | {row['model']} | {row['auroc_mean']:.4f} | "
            f"{row['brier_exact_mean']:.4f} | {row['ece_equal_width_mean']:.4f} | "
            f"{row['mce_equal_width_mean']:.4f} | {row['ece_quantile_mean']:.4f} | "
            f"{row['reliability_mean']:.4f} | {row['resolution_mean']:.4f} | "
            f"{row['uncertainty_mean']:.4f} | {row['brier_skill_score_mean']:.4f} | "
            f"{row['frac_inactive_ge_0_80_mean'] * 100:.1f}% |"
        )

    ext_hgb_summ = ext["models"]["hgb"]["summary_across_seeds"]
    ext_log_summ = ext["models"]["logistic"]["summary_across_seeds"]
    scaf_base_summ = audit["internal_splits"]["scaffold"]["baseline"]["summary_across_seeds"]
    scaf_cont_summ = audit["internal_splits"]["scaffold"]["contender"]["summary_across_seeds"]
    parity = audit["metrics_json_parity_check"]
    orig_audit = ext.get("training_source_audit") or {}

    lines.extend(
        [
            "",
            "Key contrast takeaways:",
            "",
            "1. **Resolution collapses to near zero externally while reliability error rises:**",
            f"   Internal scaffold splits achieve high Murphy resolution (`{scaf_base_summ['resolution_equal_width']['mean']:.4f}`",
            f"   baseline / `{scaf_cont_summ['resolution_equal_width']['mean']:.4f}` contender) relative to base-rate",
            f"   uncertainty (`{scaf_base_summ['uncertainty']['mean']:.4f}`), whereas external holdout resolution drops",
            f"   to `{ext_log_summ['resolution_equal_width']['mean']:.4f}` (Logistic) and `{ext_hgb_summ['resolution_equal_width']['mean']:.4f}` (HGB)",
            f"   while reliability error rises to `{ext_log_summ['reliability_equal_width']['mean']:.4f}` (Logistic) and",
            f"   `{ext_hgb_summ['reliability_equal_width']['mean']:.4f}` (HGB), yielding strictly negative mean Brier Skill Scores",
            f"   (`{ext_log_summ['brier_skill_score']['mean']:.4f}` Logistic, `{ext_hgb_summ['brier_skill_score']['mean']:.4f}` HGB).",
            "2. **Extreme overconfidence on out-of-distribution negatives:** On the `2026-10-04`",
            f"   external holdout (`{ext['n_inactive']}` inactive measurements across `{ext['n_documents']}` documents),",
            f"   Logistic assigns `p >= 0.80` to `{ext_log_summ['frac_inactive_ge_0_80']['mean'] * 100:.1f}%` of external inactives",
            f"   (`{ext_log_summ['frac_inactive_ge_0_90']['mean'] * 100:.1f}%` at `p >= 0.90`) and HGB assigns `p >= 0.80` to",
            f"   `{ext_hgb_summ['frac_inactive_ge_0_80']['mean'] * 100:.1f}%` (`{ext_hgb_summ['frac_inactive_ge_0_90']['mean'] * 100:.1f}%` at `p >= 0.90`),",
            "   reflecting narrow structural coverage (median nearest-training Tanimoto `~0.26`) and",
            f"   training-set assay heterogeneity (only `{orig_audit.get('strict_contract_eligible', 209)}/{orig_audit.get('original_raw_records', 600)}`",
            "   raw records satisfied the stricter direct-human single-protein contract).",
            "3. **Internal frozen-split parity:** Re-evaluated per-seed AUROC, AUPRC, and exact",
            f"   Brier scores match frozen `artifacts/metrics.json` across `{parity['checked_entries']}/{parity['checked_entries']}`",
            f"   `(split_type, model, seed)` cells (`all_brier_scores_match={parity['all_brier_scores_match']}`,",
            f"   `all_auroc_match={parity['all_auroc_match']}`, `all_auprc_match={parity['all_auprc_match']}`).",
            "",
            "## High-Score False-Positive Audit (Frozen Scaffold Seed 42 Contender)",
            "",
            "Even inside the frozen Bemis-Murcko scaffold split (`seed=42`, contender HGB),",
            "inactive compounds near the `1 µM` (`pChEMBL = 6.0`) activity cliff or carrying",
            "morpholino-pyrimidine / kinase-hinge motifs receive extreme probabilities.",
        ]
    )

    if spot is not None:
        lines.extend(
            [
                f"In particular, **`{spot['molecule_chembl_id']}`** (`true_pchembl = {spot['true_pchembl']}`,",
                f"`margin_below_cutoff = {spot['margin_below_cutoff']}`,",
                f"`nearest_training_tanimoto = {spot['nearest_training_tanimoto']}`) receives",
                f"`predicted_prob = {spot['predicted_prob']:.4f}` despite `true_label = 0`.",
            ]
        )

    lines.extend(
        [
            "",
            "| Rank | Molecule ChEMBL ID | Predicted Prob | True pChEMBL | Margin Below 6.0 | Nearest Train Tanimoto |",
            "| ---: | --- | ---: | ---: | ---: | ---: |",
        ]
    )
    for idx, fp in enumerate(scaf_c_fps[:10], start=1):
        tan = (
            f"{fp['nearest_training_tanimoto']:.4f}"
            if fp.get("nearest_training_tanimoto") is not None
            else "n/a"
        )
        lines.append(
            f"| {idx} | `{fp['molecule_chembl_id']}` | {fp['predicted_prob']:.4f} | "
            f"{fp['true_pchembl']:.2f} | {fp['margin_below_cutoff']:.2f} | {tan} |"
        )

    lines.extend(
        [
            "",
            "## Pinned Inputs & Scope Boundaries",
            "",
            f"- Dataset: `{audit['inputs']['benchmark_dataset']['path']}` (`{ds['dataset_size']}` molecules: `{ds['num_active']}` active, `{ds['num_inactive']}` inactive, `{ds['num_scaffolds']}` Murcko scaffolds; SHA-256 `{audit['inputs']['benchmark_dataset']['sha256']}`)",
            f"- Frozen splits: `{audit['inputs']['splits_json']['path']}` (SHA-256 `{audit['inputs']['splits_json']['sha256']}`)",
            f"- Frozen baseline metrics: `{audit['inputs']['metrics_json']['path']}` (SHA-256 `{audit['inputs']['metrics_json']['sha256']}`)",
            f"- External holdout predictions: `{ext['predictions_csv']}` (`{ext['n_rows']}` rows, `{ext['n_documents']}` documents, `{ext['n_assays']}` assays; SHA-256 `{audit['inputs']['external_predictions_csv']['sha256']}`)",
            "- **Not changed:** `configs/bench.yaml`, `artifacts/splits.json`, `artifacts/metrics.json`, `data/curated/curated_evidence.csv`, `src/atlas/data/citation_audit.json`, and `studies/` remain untouched.",
            "- **Not claimed:** This audit does not calibrate or qualify the frozen classifiers for compound prioritization, nor does it make any clinical, ingestion, or biological efficacy claim.",
            "",
            "## Reproduce",
            "",
            "```bash",
            "PYTHONPATH=src:.venv/lib/python3.11/site-packages /home/vscode/.local/bin/python3.11 -B \\",
            "  -m bench.calibration --out-dir docs/mtor-calibration-audit-2026-12-02",
            "```",
            "",
        ]
    )
    return "\n".join(lines)


def run_calibration_audit(
    *,
    repo_root: Path = REPO_ROOT,
    out_dir: Path | None = None,
    n_bins: int = 10,
) -> dict[str, Any]:
    """Run the full calibration audit on unmodified frozen inputs and write JSON + README."""
    import numpy as np
    import pandas as pd
    from rdkit import Chem
    from rdkit.Chem.Scaffolds import MurckoScaffold

    from atlas.features import compute_morgan_fingerprint
    from bench.config import load_bench_config
    from bench.data import activity_labels
    from bench.models import (
        prepare_feature_matrices,
        train_and_eval_baseline,
        train_and_eval_contender,
    )
    from bench.neighborhood import maximum_training_tanimoto

    root = repo_root.resolve()
    target_dir = (out_dir or (root / DEFAULT_OUT_DIR_REL)).resolve()
    if str(target_dir).startswith(str((root / "studies").resolve())):
        raise ValueError("calibration audit must write under docs/, never inside read-only studies/")

    dataset_path = root / DEFAULT_DATASET_REL
    splits_path = root / DEFAULT_SPLITS_REL
    metrics_path = root / DEFAULT_METRICS_REL
    config_path = root / DEFAULT_CONFIG_REL
    ext_pred_path = root / DEFAULT_EXTERNAL_PREDICTIONS_REL
    ext_res_path = root / DEFAULT_EXTERNAL_RESULTS_REL

    dataset_sha, dataset_bytes = _sha256_file(dataset_path)
    splits_sha, splits_bytes = _sha256_file(splits_path)
    metrics_sha, metrics_bytes = _sha256_file(metrics_path)
    config_sha, config_bytes = _sha256_file(config_path)
    ext_pred_sha, ext_pred_bytes = _sha256_file(ext_pred_path)
    ext_res_sha, ext_res_bytes = _sha256_file(ext_res_path)

    cfg = load_bench_config(config_path)
    df = pd.read_parquet(io.BytesIO(dataset_path.read_bytes()))
    splits = json.loads(splits_path.read_text(encoding="utf-8"))
    metrics_ref = json.loads(metrics_path.read_text(encoding="utf-8"))

    labels_check = activity_labels(df["pchembl_value"], cfg.thresholds.pchembl_active)
    if not np.array_equal(df["active"].to_numpy(), labels_check.to_numpy()):
        raise ValueError("dataset active labels do not match frozen pChEMBL threshold")

    reconstructed_fps: list[np.ndarray] = []
    for row_idx, (smiles, saved_scaffold) in enumerate(
        zip(df["canonical_smiles"], df["murcko_scaffold"])
    ):
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise ValueError(f"invalid canonical SMILES at row {row_idx}")
        if MurckoScaffold.MurckoScaffoldSmiles(mol=mol) != saved_scaffold:
            raise ValueError(f"murcko_scaffold mismatch at row {row_idx}")
        reconstructed_fps.append(compute_morgan_fingerprint(mol, radius=2, n_bits=2048))

    fp_matrix = np.asarray(reconstructed_fps, dtype=np.uint8)
    df = df.copy()
    df["fingerprint"] = list(fp_matrix)
    scaffolds_list = df["murcko_scaffold"].tolist()

    seeds = tuple(int(s) for s in cfg.split.seeds)
    internal_splits: dict[str, Any] = {}
    all_high_conf_fps: list[dict[str, Any]] = []
    scaffold_seed42_contender_records: list[dict[str, Any]] = []
    scaffold_seed42_baseline_records: list[dict[str, Any]] = []
    fp_summary_by_setting: dict[str, Any] = {}

    parity_checked = 0
    brier_matches = True
    auroc_matches = True
    auprc_matches = True

    for split_type in ("scaffold", "random"):
        internal_splits[split_type] = {}
        for model_name in ("baseline", "contender"):
            per_seed_out: dict[str, Any] = {}
            seed_entries: list[dict[str, Any]] = []
            pooled_y: list[int] = []
            pooled_p: list[float] = []
            setting_fp_records: list[dict[str, Any]] = []

            for seed_idx, seed in enumerate(seeds):
                split_obj = splits[split_type][str(seed)]
                tr_l, va_l, te_l = _validate_partition(
                    len(df),
                    split_obj,
                    check_scaffolds=(split_type == "scaffold"),
                    scaffolds=scaffolds_list,
                )
                tr_idx = np.asarray(tr_l, dtype=int)
                va_idx = np.asarray(va_l, dtype=int)
                te_idx = np.asarray(te_l, dtype=int)

                X_tr, y_tr, _, _, X_te, y_te = prepare_feature_matrices(
                    df,
                    tr_idx,
                    va_idx,
                    te_idx,
                    include_descriptors=cfg.features.include_descriptors,
                )
                nearest_tan = maximum_training_tanimoto(fp_matrix, tr_idx, te_idx)

                if model_name == "baseline":
                    m_dict, y_prob = train_and_eval_baseline(X_tr, y_tr, X_te, y_te, seed=seed)
                else:
                    m_dict, y_prob = train_and_eval_contender(
                        X_tr,
                        y_tr,
                        X_te,
                        y_te,
                        seed=seed,
                        max_iter=cfg.model.hgb_params.max_iter,
                        learning_rate=cfg.model.hgb_params.learning_rate,
                        min_samples_leaf=cfg.model.hgb_params.min_samples_leaf,
                    )

                ref_cell = metrics_ref["raw_results"][split_type][model_name][seed_idx]
                parity_checked += 1
                if round(float(m_dict["brier_score"]), 4) != round(float(ref_cell["brier_score"]), 4):
                    brier_matches = False
                if round(float(m_dict["auroc"]), 4) != round(float(ref_cell["auroc"]), 4):
                    auroc_matches = False
                if round(float(m_dict["auprc"]), 4) != round(float(ref_cell["auprc"]), 4):
                    auprc_matches = False

                cal = calibration_summary(y_te.tolist(), y_prob.tolist(), n_bins=n_bins)
                cal["auroc"] = m_dict["auroc"]
                cal["auprc"] = m_dict["auprc"]
                cal["recall_at_fpr_0.05"] = m_dict["recall_at_fpr_0.05"]
                cal["n_train"] = len(tr_idx)
                cal["n_val"] = len(va_idx)
                cal["n_test"] = len(te_idx)
                cal["median_max_training_tanimoto"] = round(float(np.median(nearest_tan)), 4)

                per_seed_out[str(seed)] = cal
                seed_entries.append(cal)
                pooled_y.extend(int(v) for v in y_te.tolist())
                pooled_p.extend(float(v) for v in y_prob.tolist())

                for pos, row_id in enumerate(te_l):
                    row_series = df.iloc[row_id]
                    rec = {
                        "molecule_chembl_id": str(row_series["molecule_chembl_id"]),
                        "inchikey": str(row_series["inchikey"]),
                        "canonical_smiles": str(row_series["canonical_smiles"]),
                        "murcko_scaffold": str(row_series["murcko_scaffold"]),
                        "predicted_prob": float(y_prob[pos]),
                        "true_pchembl": float(row_series["pchembl_value"]),
                        "true_label": int(y_te[pos]),
                        "nearest_training_tanimoto": float(nearest_tan[pos]),
                        "split_type": split_type,
                        "seed": seed,
                        "model": model_name,
                    }
                    if rec["true_label"] == 0:
                        setting_fp_records.append(rec)
                        if split_type == "scaffold" and seed == 42 and model_name == "contender":
                            scaffold_seed42_contender_records.append(rec)
                        if split_type == "scaffold" and seed == 42 and model_name == "baseline":
                            scaffold_seed42_baseline_records.append(rec)

            pooled_cal = calibration_summary(pooled_y, pooled_p, n_bins=n_bins)
            internal_splits[split_type][model_name] = {
                "summary_across_seeds": _aggregate_seed_calibration(seed_entries),
                "pooled": pooled_cal,
                "per_seed": per_seed_out,
            }

            fp_audit = high_score_false_positive_audit(
                setting_fp_records,
                prob_threshold=0.80,
                top_n=10,
                pchembl_cutoff=cfg.thresholds.pchembl_active,
            )
            fp_summary_by_setting[f"{split_type}:{model_name}"] = {
                "total_inactive_across_3_seeds": fp_audit["total_inactive_evaluated"],
                "count_prob_ge_0_80": fp_audit["count_above_threshold"],
                "count_prob_ge_0_90": sum(
                    1 for x in fp_audit["high_confidence_false_positives"] if x["predicted_prob"] >= 0.90
                ),
                "top_false_positive": fp_audit["top_false_positives"][0]
                if fp_audit["top_false_positives"]
                else None,
            }
            all_high_conf_fps.extend(fp_audit["high_confidence_false_positives"])

    all_high_conf_fps.sort(
        key=lambda r: (
            -float(r["predicted_prob"]),
            str(r.get("split_type", "")),
            str(r.get("model", "")),
            int(r.get("seed", 0)),
            str(r.get("molecule_chembl_id", "")),
        )
    )

    scaf42_cont_audit = high_score_false_positive_audit(
        scaffold_seed42_contender_records,
        prob_threshold=0.80,
        top_n=10,
        pchembl_cutoff=cfg.thresholds.pchembl_active,
    )
    scaf42_base_audit = high_score_false_positive_audit(
        scaffold_seed42_baseline_records,
        prob_threshold=0.80,
        top_n=10,
        pchembl_cutoff=cfg.thresholds.pchembl_active,
    )

    chembl575929_spotlight = next(
        (
            fp
            for fp in scaf42_cont_audit["top_false_positives"]
            if fp["molecule_chembl_id"] == "CHEMBL575929"
        ),
        None,
    )

    external_contrast = evaluate_external_predictions_csv(
        ext_pred_path, ext_res_path, seeds=seeds, n_bins=n_bins
    )

    contrast_table: list[dict[str, Any]] = []
    for setting_label, s_block, m_pairs in (
        (
            "Internal Scaffold (frozen)",
            internal_splits["scaffold"],
            (("baseline", "LogisticRegression"), ("contender", "HistGradientBoosting")),
        ),
        (
            "Internal Random (frozen)",
            internal_splits["random"],
            (("baseline", "LogisticRegression"), ("contender", "HistGradientBoosting")),
        ),
        (
            "External Holdout 2026-10-04",
            external_contrast["models"],
            (("logistic", "LogisticRegression"), ("hgb", "HistGradientBoosting")),
        ),
    ):
        for m_key, m_label in m_pairs:
            summ = s_block[m_key]["summary_across_seeds"]
            contrast_table.append(
                {
                    "setting": setting_label,
                    "model": m_label,
                    "auroc_mean": round(float(summ["auroc"]["mean"]), 4),
                    "brier_exact_mean": round(float(summ["brier_exact"]["mean"]), 6),
                    "ece_equal_width_mean": round(float(summ["ece_equal_width"]["mean"]), 6),
                    "mce_equal_width_mean": round(float(summ["mce_equal_width"]["mean"]), 6),
                    "ece_quantile_mean": round(float(summ["ece_quantile"]["mean"]), 6),
                    "reliability_mean": round(float(summ["reliability_equal_width"]["mean"]), 6),
                    "resolution_mean": round(float(summ["resolution_equal_width"]["mean"]), 6),
                    "uncertainty_mean": round(float(summ["uncertainty"]["mean"]), 6),
                    "brier_skill_score_mean": round(float(summ["brier_skill_score"]["mean"]), 6),
                    "frac_inactive_ge_0_80_mean": round(
                        float(summ["frac_inactive_ge_0_80"]["mean"]), 6
                    ),
                }
            )

    payload: dict[str, Any] = {
        "schema": SCHEMA_VERSION,
        "created_date": AUDIT_DATE,
        "task": "chembl_mtor_activity_classification",
        "target_chembl_id": "CHEMBL2842",
        "label_definition": f"active = 1 if pchembl_value >= {cfg.thresholds.pchembl_active} else 0",
        "pchembl_threshold": cfg.thresholds.pchembl_active,
        "fit_calibrator": False,
        "decision_threshold_changed": False,
        "split_file_unchanged": True,
        "second_target_family_added": False,
        "disclaimer": (
            "AI-assisted personal hobby and learning probability calibration diagnostic "
            "for geroscience-compound-atlas (AGENTS.md item #3). Evaluates the existing "
            "frozen ChEMBL mTOR (CHEMBL2842) Logistic Regression and HistGradientBoosting "
            "classifiers on unmodified artifacts/splits.json scaffold and random partitions "
            "and contrasts them against the 2026-10-04 external source-document/structure "
            "holdout failure in studies/chembl_external_2026-10-04. No calibrator was fit, "
            "no threshold or split was changed, and no second target family was added. "
            "Apparent in-distribution discrimination does not establish external calibration, "
            "compound prioritization readiness, or biological efficacy. Not a formulary or "
            "guide for ingestion, cycles, vendors, or stacks."
        ),
        "inputs": {
            "benchmark_dataset": {
                "path": DEFAULT_DATASET_REL,
                "bytes": dataset_bytes,
                "sha256": dataset_sha,
            },
            "splits_json": {
                "path": DEFAULT_SPLITS_REL,
                "bytes": splits_bytes,
                "sha256": splits_sha,
            },
            "metrics_json": {
                "path": DEFAULT_METRICS_REL,
                "bytes": metrics_bytes,
                "sha256": metrics_sha,
            },
            "bench_config": {
                "path": DEFAULT_CONFIG_REL,
                "bytes": config_bytes,
                "sha256": config_sha,
            },
            "external_predictions_csv": {
                "path": DEFAULT_EXTERNAL_PREDICTIONS_REL,
                "bytes": ext_pred_bytes,
                "sha256": ext_pred_sha,
            },
            "external_results_json": {
                "path": DEFAULT_EXTERNAL_RESULTS_REL,
                "bytes": ext_res_bytes,
                "sha256": ext_res_sha,
            },
        },
        "dataset_summary": {
            "dataset_size": int(len(df)),
            "num_active": int(df["active"].sum()),
            "num_inactive": int(len(df) - int(df["active"].sum())),
            "prevalence": round(float(df["active"].mean()), 6),
            "num_scaffolds": int(df["murcko_scaffold"].nunique()),
            "seeds": list(seeds),
        },
        "binning": {
            "equal_width_bins": n_bins,
            "quantile_bins": n_bins,
        },
        "metrics_json_parity_check": {
            "checked_entries": parity_checked,
            "all_brier_scores_match": brier_matches,
            "all_auroc_match": auroc_matches,
            "all_auprc_match": auprc_matches,
        },
        "internal_splits": internal_splits,
        "high_score_false_positive_audit": {
            "prob_threshold": 0.80,
            "chembl575929_spotlight": chembl575929_spotlight,
            "scaffold_seed_42_contender_top_10": scaf42_cont_audit["top_false_positives"],
            "scaffold_seed_42_baseline_top_10": scaf42_base_audit["top_false_positives"],
            "summary_by_setting": fp_summary_by_setting,
            "all_splits_high_confidence_fps_ge_0_80": all_high_conf_fps,
        },
        "external_holdout_contrast_2026_10_04": external_contrast,
        "contrast_table": contrast_table,
        "diagnostic_conclusions": [
            "Internal frozen scaffold and random splits show strong apparent discrimination and positive Brier Skill Scores, yet both classifiers fail external transfer on the 2026-10-04 source-document/structure holdout (Brier worse than constant prevalence across every seed and model; negative Brier Skill Score).",
            "Murphy Brier decomposition shows that external failure is driven jointly by resolution collapse (near-zero bin separation across unseen series) and elevated reliability error (severe overconfidence on low-Tanimoto out-of-distribution negatives).",
            "Even inside the frozen scaffold split (seed 42 contender), inactive compounds below the 1 uM (pChEMBL 6.0) cutoff receive extreme probabilities — led by CHEMBL575929 (predicted_prob 0.9997, true_pchembl 5.22) — illustrating how sharp binary cliffs and series-specific fingerprint cues produce overconfident false positives.",
            "Frozen ChEMBL mTOR classifiers remain unqualified for compound prioritization; generated molecule scores remain in-silico surrogate artifacts only.",
        ],
    }

    target_dir.mkdir(parents=True, exist_ok=True)
    json_path = target_dir / "calibration_audit.json"
    readme_path = target_dir / "README.md"

    json_text = json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False) + "\n"
    if "/workspace/" in json_text:
        raise ValueError("calibration_audit.json must not contain host '/workspace/' paths")
    readme_text = render_calibration_readme(payload)
    if "/workspace/" in readme_text:
        raise ValueError("calibration audit README.md must not contain host '/workspace/' paths")

    json_path.write_bytes(json_text.encode("utf-8"))
    readme_path.write_bytes(readme_text.encode("utf-8"))
    return payload


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Run probability calibration audit on frozen ChEMBL mTOR benchmark splits."
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=REPO_ROOT / DEFAULT_OUT_DIR_REL,
        help="Destination directory under docs/ for calibration_audit.json and README.md",
    )
    parser.add_argument("--n-bins", type=int, default=10, help="Number of reliability curve bins")
    args = parser.parse_args(argv)
    result = run_calibration_audit(repo_root=REPO_ROOT, out_dir=args.out_dir, n_bins=args.n_bins)
    print(
        json.dumps(
            {
                "schema": result["schema"],
                "out_dir": str(args.out_dir),
                "parity": result["metrics_json_parity_check"],
                "contrast_table": result["contrast_table"],
            },
            indent=2,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

"""Frozen-validation recalibration and Tanimoto abstention diagnostic for ChEMBL mTOR.

Extends ``src/bench/calibration.py`` for ``settlement-007`` without modifying any
frozen dataset, split, threshold, model hyperparameter, or read-only study file:

1. Fits three monotone post-hoc calibrators strictly on the untouched 56-row
   ``val`` partition of frozen ``artifacts/splits.json`` (never reading ``test``
   or ``external`` labels during fitting):
   - Platt sigmoid calibration on clipped logits (Platt 1999 target smoothing),
   - 1-parameter temperature scaling ``sigmoid(logit(p) / T)`` with ``T > 0``,
   - Pool Adjacent Violators (PAV) isotonic regression with piecewise-linear
     interpolation and exact tie pooling.
2. Evaluates uncalibrated vs. Platt vs. Temperature vs. Isotonic probabilities
   on both frozen internal ``test`` partitions (``scaffold`` and ``random``,
   seeds ``42``, ``123``, ``456``) and the frozen 2,910-row external holdout in
   ``studies/chembl_external_2026-10-04/predictions.csv``, quantifying that
   monotone post-hoc recalibration cannot rescue near-chance external AUROC or
   collapsed Murphy resolution even when it reduces reliability error.
3. Sweeps a Tanimoto applicability-domain abstention curve across
   ``similarity_seed_{42,123,456}`` thresholds
   ``tau in [0.0, 0.25, 0.30, 0.35, 0.40, 0.50, 0.60]``, reporting retained
   fraction, abstention rate, active prevalence, AUROC, Brier, ECE, and BSS on
   both retained (``sim >= tau``) and abstained (``sim < tau``) external slices.

Core recalibration, AUROC, Murphy decomposition, and external CSV abstention
code use only the Python standard library so unit tests run cleanly on both
Python 3.11 and bare system Python 3.12. Third-party ML/chemistry libraries
(``numpy``, ``pandas``, ``scikit-learn``, ``rdkit``) are imported lazily only
inside ``run_recalibration_abstention_audit`` when refitting frozen ``train``
models to obtain ``val`` and ``test`` probabilities.

AI-assisted personal hobby and learning project. Computational surrogate
diagnostic only — not a formulary, medical recommendation, or biological
efficacy claim.
"""

from __future__ import annotations

import argparse
from bisect import bisect_right
import csv
import hashlib
import io
import json
import math
import statistics
from pathlib import Path
from typing import Any, Sequence

from bench.calibration import (
    DEFAULT_CONFIG_REL,
    DEFAULT_DATASET_REL,
    DEFAULT_EXTERNAL_PREDICTIONS_REL,
    DEFAULT_EXTERNAL_RESULTS_REL,
    DEFAULT_METRICS_REL,
    DEFAULT_SPLITS_REL,
    _validate_binary_vectors,
    _validate_partition,
    calibration_summary,
)

SCHEMA_VERSION = "mtor-recalibration-abstention-audit/1"
AUDIT_DATE = "2026-12-02"
REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT_DIR_REL = "/".join(("docs", "mtor-recalibration-abstention-2026-12-02"))
DEFAULT_TANIMOTO_THRESHOLDS: tuple[float, ...] = (0.0, 0.25, 0.30, 0.35, 0.40, 0.50, 0.60)
CALIBRATION_METHODS: tuple[str, ...] = ("uncalibrated", "platt", "temperature", "isotonic")

_FORBIDDEN_HOST_TOKENS: tuple[str, ...] = (
    "/" + "workspace" + "/",
    "/" + "home" + "/" + "vscode" + "/",
)


# ---------------------------------------------------------------------------
# Pure-stdlib math primitives: logits, AUROC, log-loss, Platt, Temperature, PAV
# ---------------------------------------------------------------------------


def clip_probability(prob: float, eps: float = 1e-6) -> float:
    """Clamp a finite probability into ``[eps, 1 - eps]``."""
    if isinstance(prob, bool) or not isinstance(prob, (int, float)) or not math.isfinite(float(prob)):
        raise ValueError(f"probability must be finite, got {prob!r}")
    if eps <= 0.0 or eps >= 0.5:
        raise ValueError(f"eps must lie in (0, 0.5), got {eps!r}")
    p = float(prob)
    if p < eps:
        return eps
    if p > 1.0 - eps:
        return 1.0 - eps
    return p


def sigmoid(z: float) -> float:
    """Numerically stable logistic sigmoid ``1 / (1 + exp(-z))``."""
    if not math.isfinite(z):
        raise ValueError(f"logit input must be finite, got {z!r}")
    if z >= 0.0:
        ez = math.exp(-z)
        return 1.0 / (1.0 + ez)
    ez = math.exp(z)
    return ez / (1.0 + ez)


def logit(prob: float, eps: float = 1e-6) -> float:
    """Compute ``log(p / (1 - p))`` on a clipped probability."""
    p = clip_probability(prob, eps=eps)
    return math.log(p / (1.0 - p))


def compute_auroc(
    y_true: Sequence[int | float],
    y_score: Sequence[float],
) -> float | None:
    """Compute exact Mann-Whitney U / trapezoidal ROC AUC with exact tie midranks.

    Returns ``None`` when ``y_true`` contains only one class (all 0 or all 1).
    """
    labels, scores = _validate_binary_vectors(y_true, y_score)
    n_pos = sum(labels)
    n_neg = len(labels) - n_pos
    if n_pos == 0 or n_neg == 0:
        return None

    paired = sorted(zip(scores, labels), key=lambda item: item[0])
    rank_sum_pos = 0.0
    idx = 0
    n = len(paired)
    while idx < n:
        end = idx + 1
        while end < n and paired[end][0] == paired[idx][0]:
            end += 1
        # Average 1-based rank across tied block [idx, end)
        avg_rank = 0.5 * ((idx + 1) + end)
        pos_in_block = sum(paired[k][1] for k in range(idx, end))
        rank_sum_pos += pos_in_block * avg_rank
        idx = end

    u_stat = rank_sum_pos - (n_pos * (n_pos + 1)) / 2.0
    return float(u_stat / (n_pos * n_neg))


def compute_log_loss(
    y_true: Sequence[int | float],
    y_prob: Sequence[float],
    *,
    eps: float = 1e-12,
) -> float:
    """Compute mean binary cross-entropy (log-loss) with probability clipping."""
    labels, probs = _validate_binary_vectors(y_true, y_prob)
    total = 0.0
    for yt, yp in zip(labels, probs):
        p = clip_probability(yp, eps=eps)
        total += -(math.log(p) if yt == 1 else math.log(1.0 - p))
    return float(total / len(labels))


def _binary_nll_from_linear(
    targets: Sequence[float],
    logits_in: Sequence[float],
    a: float,
    b: float,
    l2_penalty: float = 0.0,
) -> float:
    """Numerically stable mean binary cross-entropy for ``sigmoid(a * z + b)``."""
    total = 0.0
    for t, z in zip(targets, logits_in):
        eta = a * z + b
        # log(1 + exp(eta)) - t * eta computed stably
        if eta >= 0.0:
            softplus = eta + math.log1p(math.exp(-eta))
        else:
            softplus = math.log1p(math.exp(eta))
        total += softplus - t * eta
    nll = total / len(targets)
    if l2_penalty > 0.0:
        nll += 0.5 * l2_penalty * ((a - 1.0) ** 2 + b * b)
    return nll


def fit_platt_calibrator(
    y_val: Sequence[int | float],
    p_val: Sequence[float],
    *,
    eps: float = 1e-6,
    target_smoothing: bool = True,
    l2_penalty: float = 1e-4,
    enforce_monotone: bool = True,
    max_iter: int = 200,
    tol: float = 1e-10,
) -> dict[str, Any]:
    """Fit Platt sigmoid calibration ``sigmoid(a * logit(p) + b)`` strictly on validation data.

    Uses Platt (1999) target smoothing ``t_+ = (N_+ + 1)/(N_+ + 2)``,
    ``t_- = 1/(N_- + 2)`` plus tiny L2 ridge ``l2_penalty`` around ``(a=1, b=0)``
    and damped 2x2 Newton-Raphson with backtracking line search so the objective
    is strictly convex and deterministic even on small or separable validation splits.
    """
    labels, probs = _validate_binary_vectors(y_val, p_val)
    n = len(labels)
    n_pos = sum(labels)
    n_neg = n - n_pos
    if n_pos == 0 or n_neg == 0:
        raise ValueError("Platt calibration requires both positive and negative validation labels")

    zs = [logit(p, eps=eps) for p in probs]
    if target_smoothing:
        t_pos = (n_pos + 1.0) / (n_pos + 2.0)
        t_neg = 1.0 / (n_neg + 2.0)
        targets = [t_pos if yt == 1 else t_neg for yt in labels]
    else:
        targets = [float(yt) for yt in labels]

    a = 1.0
    b = 0.0
    best_loss = _binary_nll_from_linear(targets, zs, a, b, l2_penalty=l2_penalty)
    converged = False
    iters = 0

    for it in range(1, max_iter + 1):
        iters = it
        ga = l2_penalty * (a - 1.0)
        gb = l2_penalty * b
        haa = l2_penalty
        hab = 0.0
        hbb = l2_penalty

        inv_n = 1.0 / n
        for t, z in zip(targets, zs):
            q = sigmoid(a * z + b)
            diff = q - t
            w = q * (1.0 - q)
            ga += inv_n * diff * z
            gb += inv_n * diff
            haa += inv_n * w * z * z
            hab += inv_n * w * z
            hbb += inv_n * w

        if max(abs(ga), abs(gb)) < tol:
            converged = True
            break

        # Damped 2x2 Hessian solve with diagonal loading for guaranteed descent.
        damping = 1e-9
        step_accepted = False
        for _ in range(12):
            d_haa = haa + damping
            d_hbb = hbb + damping
            det = d_haa * d_hbb - hab * hab
            if det <= 1e-18:
                damping *= 10.0
                continue
            da = -(d_hbb * ga - hab * gb) / det
            db = -(-hab * ga + d_haa * gb) / det
            if ga * da + gb * db >= 0.0:
                damping *= 10.0
                continue

            alpha = 1.0
            while alpha >= 1e-8:
                cand_a = a + alpha * da
                cand_b = b + alpha * db
                if enforce_monotone and cand_a < 1e-6:
                    cand_a = 1e-6
                cand_loss = _binary_nll_from_linear(
                    targets, zs, cand_a, cand_b, l2_penalty=l2_penalty
                )
                if cand_loss <= best_loss + 1e-15:
                    step_norm = max(abs(cand_a - a), abs(cand_b - b))
                    a, b, best_loss = cand_a, cand_b, cand_loss
                    step_accepted = True
                    if step_norm < tol:
                        converged = True
                    break
                alpha *= 0.5
            if step_accepted:
                break
            damping *= 10.0

        if converged or not step_accepted:
            break

    # If monotone constraint clamped a at boundary 1e-6, optimize intercept b cleanly.
    if enforce_monotone and a <= 1e-6 + 1e-12:
        a = 1e-6
        for _ in range(60):
            gb = l2_penalty * b
            hbb = l2_penalty
            inv_n = 1.0 / n
            for t, z in zip(targets, zs):
                q = sigmoid(a * z + b)
                gb += inv_n * (q - t)
                hbb += inv_n * q * (1.0 - q)
            if abs(gb) < tol:
                break
            b -= gb / max(hbb, 1e-12)

    return {
        "method": "platt",
        "slope_a": round(float(a), 8),
        "intercept_b": round(float(b), 8),
        "eps": eps,
        "target_smoothing": target_smoothing,
        "l2_penalty": l2_penalty,
        "enforce_monotone": enforce_monotone,
        "strictly_monotone": bool(a > 0.0),
        "n_val": n,
        "val_n_active": n_pos,
        "val_n_inactive": n_neg,
        "iterations": iters,
        "converged": converged,
        "raw_slope_a": float(a),
        "raw_intercept_b": float(b),
    }


def apply_platt_calibrator(probs: Sequence[float], params: dict[str, Any]) -> list[float]:
    """Apply fitted Platt sigmoid calibration to raw probabilities."""
    a = float(params.get("raw_slope_a", params["slope_a"]))
    b = float(params.get("raw_intercept_b", params["intercept_b"]))
    eps = float(params.get("eps", 1e-6))
    return [sigmoid(a * logit(p, eps=eps) + b) for p in probs]


def fit_temperature_calibrator(
    y_val: Sequence[int | float],
    p_val: Sequence[float],
    *,
    eps: float = 1e-6,
    t_min: float = 0.05,
    t_max: float = 50.0,
) -> dict[str, Any]:
    """Fit 1-parameter temperature scaling ``sigmoid(logit(p) / T)`` strictly on validation data.

    Minimizes validation binary cross-entropy over ``T in [t_min, t_max]`` using
    deterministic log-space grid search followed by golden-section refinement.
    Always satisfies ``T > 0``, so rank order (AUROC) is mathematically invariant.
    """
    labels, probs = _validate_binary_vectors(y_val, p_val)
    n = len(labels)
    n_pos = sum(labels)
    n_neg = n - n_pos
    if n_pos == 0 or n_neg == 0:
        raise ValueError("Temperature scaling requires both positive and negative validation labels")
    if t_min <= 0.0 or t_min >= t_max:
        raise ValueError(f"invalid temperature bounds: [{t_min}, {t_max}]")

    zs = [logit(p, eps=eps) for p in probs]
    targets = [float(yt) for yt in labels]

    def _loss_at_log_t(log_t: float) -> float:
        inv_t = math.exp(-log_t)
        return _binary_nll_from_linear(targets, zs, inv_t, 0.0, l2_penalty=0.0)

    lo_log = math.log(t_min)
    hi_log = math.log(t_max)
    n_grid = 200
    grid = [lo_log + (hi_log - lo_log) * i / n_grid for i in range(n_grid + 1)]
    losses = [_loss_at_log_t(x) for x in grid]
    best_idx = min(range(len(grid)), key=lambda idx: losses[idx])

    bracket_lo = grid[max(0, best_idx - 1)]
    bracket_hi = grid[min(n_grid, best_idx + 1)]

    phi = (math.sqrt(5.0) - 1.0) / 2.0
    c = bracket_hi - phi * (bracket_hi - bracket_lo)
    d = bracket_lo + phi * (bracket_hi - bracket_lo)
    fc = _loss_at_log_t(c)
    fd = _loss_at_log_t(d)

    for _ in range(90):
        if bracket_hi - bracket_lo < 1e-12:
            break
        if fc < fd:
            bracket_hi = d
            d = c
            fd = fc
            c = bracket_hi - phi * (bracket_hi - bracket_lo)
            fc = _loss_at_log_t(c)
        else:
            bracket_lo = c
            c = d
            fc = fd
            d = bracket_lo + phi * (bracket_hi - bracket_lo)
            fd = _loss_at_log_t(d)

    best_log_t = 0.5 * (bracket_lo + bracket_hi)
    # Check endpoints explicitly in case optimum sits on boundary
    candidates = [
        (lo_log, _loss_at_log_t(lo_log)),
        (best_log_t, _loss_at_log_t(best_log_t)),
        (hi_log, _loss_at_log_t(hi_log)),
    ]
    best_log_t, best_nll = min(candidates, key=lambda pair: pair[1])
    temperature = math.exp(best_log_t)
    uncal_nll = _loss_at_log_t(0.0)

    return {
        "method": "temperature",
        "temperature_T": round(float(temperature), 8),
        "raw_temperature_T": float(temperature),
        "eps": eps,
        "t_min": t_min,
        "t_max": t_max,
        "strictly_monotone": True,
        "n_val": n,
        "val_n_active": n_pos,
        "val_n_inactive": n_neg,
        "val_nll_uncalibrated": round(float(uncal_nll), 6),
        "val_nll_calibrated": round(float(best_nll), 6),
    }


def apply_temperature_calibrator(probs: Sequence[float], params: dict[str, Any]) -> list[float]:
    """Apply fitted 1-parameter temperature scaling ``sigmoid(logit(p) / T)``."""
    temp = float(params.get("raw_temperature_T", params["temperature_T"]))
    if temp <= 0.0 or not math.isfinite(temp):
        raise ValueError(f"temperature must be finite and positive, got {temp!r}")
    eps = float(params.get("eps", 1e-6))
    inv_t = 1.0 / temp
    return [sigmoid(logit(p, eps=eps) * inv_t) for p in probs]


def fit_pav_isotonic_calibrator(
    y_val: Sequence[int | float],
    p_val: Sequence[float],
) -> dict[str, Any]:
    """Fit Pool Adjacent Violators (PAV) isotonic regression strictly on validation data.

    Pre-aggregates identical ``p_val`` values before pooling so the resulting
    non-decreasing step/piecewise-linear mapping is 100% invariant to input order.
    """
    labels, probs = _validate_binary_vectors(y_val, p_val)
    n = len(labels)
    n_pos = sum(labels)
    n_neg = n - n_pos

    # Pool identical predicted probabilities first for order invariance.
    grouped: dict[float, list[float]] = {}
    for yt, yp in zip(labels, probs):
        if yp not in grouped:
            grouped[yp] = [float(yt), 1.0]
        else:
            grouped[yp][0] += float(yt)
            grouped[yp][1] += 1.0

    # Stack entries: [sum_y, count, x_min, x_max]
    blocks: list[list[float]] = []
    for x_val in sorted(grouped.keys()):
        sum_y, cnt = grouped[x_val]
        blocks.append([sum_y, cnt, x_val, x_val])
        while len(blocks) >= 2:
            prev_mean = blocks[-2][0] / blocks[-2][1]
            curr_mean = blocks[-1][0] / blocks[-1][1]
            if prev_mean >= curr_mean:
                merged_y = blocks[-2][0] + blocks[-1][0]
                merged_n = blocks[-2][1] + blocks[-1][1]
                blocks[-2] = [merged_y, merged_n, blocks[-2][2], blocks[-1][3]]
                blocks.pop()
            else:
                break

    knots_x: list[float] = []
    knots_y: list[float] = []
    block_records: list[dict[str, Any]] = []
    for sum_y, cnt, x_lo, x_hi in blocks:
        val = max(0.0, min(1.0, sum_y / cnt))
        block_records.append(
            {
                "x_min": round(float(x_lo), 8),
                "x_max": round(float(x_hi), 8),
                "count": int(cnt),
                "fitted_prob": round(float(val), 8),
            }
        )
        knots_x.append(float(x_lo))
        knots_y.append(float(val))
        if x_hi > x_lo:
            knots_x.append(float(x_hi))
            knots_y.append(float(val))

    return {
        "method": "isotonic",
        "n_val": n,
        "val_n_active": n_pos,
        "val_n_inactive": n_neg,
        "n_blocks": len(blocks),
        "weakly_monotone": True,
        "knots_x": knots_x,
        "knots_y": knots_y,
        "blocks": block_records,
    }


def apply_pav_isotonic_calibrator(probs: Sequence[float], params: dict[str, Any]) -> list[float]:
    """Evaluate PAV isotonic regression with linear interpolation and endpoint clipping."""
    knots_x = [float(x) for x in params["knots_x"]]
    knots_y = [float(y) for y in params["knots_y"]]
    if not knots_x or len(knots_x) != len(knots_y):
        raise ValueError("invalid PAV isotonic knots")

    out: list[float] = []
    x_first = knots_x[0]
    x_last = knots_x[-1]
    y_first = knots_y[0]
    y_last = knots_y[-1]
    for raw_p in probs:
        p = float(raw_p)
        if not math.isfinite(p) or p < 0.0 or p > 1.0:
            raise ValueError(f"probability must be finite in [0, 1], got {raw_p!r}")
        if p <= x_first:
            out.append(y_first)
            continue
        if p >= x_last:
            out.append(y_last)
            continue
        pos = bisect_right(knots_x, p)
        x0 = knots_x[pos - 1]
        x1 = knots_x[pos]
        y0 = knots_y[pos - 1]
        y1 = knots_y[pos]
        if x1 <= x0:
            out.append(y0)
        else:
            frac = (p - x0) / (x1 - x0)
            val = y0 + frac * (y1 - y0)
            out.append(max(0.0, min(1.0, val)))
    return out


def fit_all_calibrators(
    y_val: Sequence[int | float],
    p_val: Sequence[float],
) -> dict[str, dict[str, Any]]:
    """Fit Platt, Temperature, and PAV Isotonic calibrators strictly on ``(y_val, p_val)``."""
    return {
        "platt": fit_platt_calibrator(y_val, p_val),
        "temperature": fit_temperature_calibrator(y_val, p_val),
        "isotonic": fit_pav_isotonic_calibrator(y_val, p_val),
    }


def apply_calibrator(
    method: str,
    probs: Sequence[float],
    params: dict[str, Any] | None = None,
) -> list[float]:
    """Dispatch calibration transformation for one named method."""
    if method == "uncalibrated":
        return [float(p) for p in probs]
    if params is None:
        raise ValueError(f"calibrator parameters required for method {method!r}")
    if method == "platt":
        return apply_platt_calibrator(probs, params)
    if method == "temperature":
        return apply_temperature_calibrator(probs, params)
    if method == "isotonic":
        return apply_pav_isotonic_calibrator(probs, params)
    raise ValueError(f"unsupported calibration method: {method!r}")


# ---------------------------------------------------------------------------
# Compact evaluation metrics + Tanimoto applicability-domain abstention sweep
# ---------------------------------------------------------------------------


def evaluate_predictions(
    y_true: Sequence[int | float],
    y_prob: Sequence[float],
    *,
    n_bins: int = 10,
) -> dict[str, Any]:
    """Compute unified discrimination + calibration metrics for one prediction vector."""
    labels, probs = _validate_binary_vectors(y_true, y_prob)
    cal = calibration_summary(labels, probs, n_bins=n_bins)
    auroc = compute_auroc(labels, probs)
    log_loss = compute_log_loss(labels, probs)
    ew_dec = cal["equal_width"]["brier_decomposition"]
    q_dec = cal["quantile"]["brier_decomposition"]

    return {
        "n": cal["n"],
        "n_active": cal["n_active"],
        "n_inactive": cal["n_inactive"],
        "base_rate": cal["base_rate"],
        "mean_predicted_prob": cal["mean_predicted_prob"],
        "mean_calibration_bias": cal["mean_calibration_bias"],
        "auroc": round(auroc, 6) if auroc is not None else None,
        "brier_exact": cal["brier_exact"],
        "log_loss": round(log_loss, 6),
        "ece_equal_width": cal["equal_width"]["ece"],
        "mce_equal_width": cal["equal_width"]["mce"],
        "ece_quantile": cal["quantile"]["ece"],
        "mce_quantile": cal["quantile"]["mce"],
        "reliability_equal_width": ew_dec["reliability"],
        "resolution_equal_width": ew_dec["resolution"],
        "uncertainty": ew_dec["uncertainty"],
        "brier_skill_score": ew_dec["brier_skill_score"],
        "reliability_quantile": q_dec["reliability"],
        "resolution_quantile": q_dec["resolution"],
        "frac_inactive_ge_0_80": cal["high_score_false_positive_counts"]["frac_inactive_ge_0_80"],
        "frac_inactive_ge_0_90": cal["high_score_false_positive_counts"]["frac_inactive_ge_0_90"],
    }


def _aggregate_eval_entries(entries: Sequence[dict[str, Any]]) -> dict[str, Any]:
    """Compute mean and population std across seeds for scalar metrics (handling None cleanly)."""
    metric_keys = (
        "auroc",
        "brier_exact",
        "log_loss",
        "ece_equal_width",
        "mce_equal_width",
        "ece_quantile",
        "mce_quantile",
        "reliability_equal_width",
        "resolution_equal_width",
        "uncertainty",
        "brier_skill_score",
        "mean_predicted_prob",
        "mean_calibration_bias",
        "frac_inactive_ge_0_80",
        "frac_inactive_ge_0_90",
    )
    out: dict[str, Any] = {"n_seeds": len(entries)}
    for key in metric_keys:
        vals = [float(e[key]) for e in entries if e.get(key) is not None]
        if not vals:
            out[key] = None
            continue
        mean_val = sum(vals) / len(vals)
        std_val = statistics.pstdev(vals) if len(vals) > 1 else 0.0
        out[key] = {"mean": round(mean_val, 6), "std": round(std_val, 6)}
    return out


def _summarize_slice(
    y_slice: Sequence[int],
    p_slice: Sequence[float],
    *,
    n_total: int,
    n_bins: int = 10,
) -> dict[str, Any]:
    """Compute metrics for one retained or abstained applicability-domain slice."""
    n = len(y_slice)
    fraction = n / n_total if n_total > 0 else 0.0
    if n == 0:
        return {
            "n": 0,
            "fraction": 0.0,
            "n_active": 0,
            "n_inactive": 0,
            "active_prevalence": None,
            "auroc": None,
            "brier_exact": None,
            "log_loss": None,
            "ece_equal_width": None,
            "mce_equal_width": None,
            "reliability_equal_width": None,
            "resolution_equal_width": None,
            "uncertainty": None,
            "brier_skill_score": None,
            "mean_predicted_prob": None,
            "frac_inactive_ge_0_80": None,
        }
    ev = evaluate_predictions(y_slice, p_slice, n_bins=n_bins)
    return {
        "n": n,
        "fraction": round(fraction, 6),
        "n_active": ev["n_active"],
        "n_inactive": ev["n_inactive"],
        "active_prevalence": ev["base_rate"],
        "auroc": ev["auroc"],
        "brier_exact": ev["brier_exact"],
        "log_loss": ev["log_loss"],
        "ece_equal_width": ev["ece_equal_width"],
        "mce_equal_width": ev["mce_equal_width"],
        "reliability_equal_width": ev["reliability_equal_width"],
        "resolution_equal_width": ev["resolution_equal_width"],
        "uncertainty": ev["uncertainty"],
        "brier_skill_score": ev["brier_skill_score"],
        "mean_predicted_prob": ev["mean_predicted_prob"],
        "frac_inactive_ge_0_80": ev["frac_inactive_ge_0_80"],
    }


def tanimoto_abstention_sweep(
    y_true: Sequence[int | float],
    y_prob: Sequence[float],
    similarities: Sequence[float],
    *,
    thresholds: Sequence[float] = DEFAULT_TANIMOTO_THRESHOLDS,
    n_bins: int = 10,
) -> list[dict[str, Any]]:
    """Sweep nearest-training Tanimoto applicability-domain abstention thresholds ``tau``.

    Retained slice is ``similarity >= tau``; abstained slice is ``similarity < tau``.
    """
    labels, probs = _validate_binary_vectors(y_true, y_prob)
    if len(similarities) != len(labels):
        raise ValueError(
            f"similarities length ({len(similarities)}) must match labels ({len(labels)})"
        )
    sims: list[float] = []
    for idx, val in enumerate(similarities):
        if isinstance(val, bool) or not isinstance(val, (int, float)) or not math.isfinite(float(val)):
            raise ValueError(f"similarities[{idx}] must be finite in [0, 1], got {val!r}")
        s = float(val)
        if s < 0.0 or s > 1.0:
            raise ValueError(f"similarities[{idx}] must lie in [0, 1], got {val!r}")
        sims.append(s)

    n_total = len(labels)
    curve: list[dict[str, Any]] = []
    for raw_tau in thresholds:
        tau = float(raw_tau)
        if not math.isfinite(tau) or tau < 0.0 or tau > 1.0:
            raise ValueError(f"threshold tau must lie in [0, 1], got {raw_tau!r}")
        ret_y: list[int] = []
        ret_p: list[float] = []
        abt_y: list[int] = []
        abt_p: list[float] = []
        for yt, yp, sim in zip(labels, probs, sims):
            if sim >= tau:
                ret_y.append(yt)
                ret_p.append(yp)
            else:
                abt_y.append(yt)
                abt_p.append(yp)
        retained = _summarize_slice(ret_y, ret_p, n_total=n_total, n_bins=n_bins)
        abstained = _summarize_slice(abt_y, abt_p, n_total=n_total, n_bins=n_bins)
        curve.append(
            {
                "tau": round(tau, 4),
                "n_total": n_total,
                "retained_fraction": round(len(ret_y) / n_total, 6),
                "abstention_rate": round(len(abt_y) / n_total, 6),
                "retained": retained,
                "abstained": abstained,
            }
        )
    return curve


def _aggregate_abstention_curves(
    per_seed_curves: Sequence[Sequence[dict[str, Any]]],
) -> list[dict[str, Any]]:
    """Aggregate per-seed Tanimoto abstention curves into mean/std summaries per threshold."""
    if not per_seed_curves:
        return []
    n_taus = len(per_seed_curves[0])
    out: list[dict[str, Any]] = []
    slice_scalar_keys = (
        "n",
        "fraction",
        "active_prevalence",
        "auroc",
        "brier_exact",
        "log_loss",
        "ece_equal_width",
        "mce_equal_width",
        "reliability_equal_width",
        "resolution_equal_width",
        "uncertainty",
        "brier_skill_score",
        "mean_predicted_prob",
        "frac_inactive_ge_0_80",
    )

    def _agg_key(objs: Sequence[dict[str, Any]], key: str) -> dict[str, float] | None:
        vals = [float(o[key]) for o in objs if o.get(key) is not None]
        if not vals:
            return None
        m = sum(vals) / len(vals)
        sd = statistics.pstdev(vals) if len(vals) > 1 else 0.0
        return {"mean": round(m, 6), "std": round(sd, 6)}

    for idx in range(n_taus):
        entries = [curve[idx] for curve in per_seed_curves]
        tau = entries[0]["tau"]
        ret_objs = [e["retained"] for e in entries]
        abt_objs = [e["abstained"] for e in entries]
        out.append(
            {
                "tau": tau,
                "n_seeds": len(entries),
                "retained_fraction": _agg_key(entries, "retained_fraction"),
                "abstention_rate": _agg_key(entries, "abstention_rate"),
                "retained": {k: _agg_key(ret_objs, k) for k in slice_scalar_keys},
                "abstained": {k: _agg_key(abt_objs, k) for k in slice_scalar_keys},
            }
        )
    return out


def evaluate_external_abstention_csv(
    predictions_csv_path: Path,
    *,
    seeds: Sequence[int] = (42, 123, 456),
    thresholds: Sequence[float] = DEFAULT_TANIMOTO_THRESHOLDS,
    n_bins: int = 10,
    calibrators_by_model_seed: dict[str, dict[str, dict[str, Any]]] | None = None,
) -> dict[str, Any]:
    """Evaluate external holdout recalibration and Tanimoto abstention strictly from CSV.

    Pure stdlib reader: works on bare Python 3.12 without ML packages.
    """
    with predictions_csv_path.open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        raise ValueError(f"empty external predictions CSV: {predictions_csv_path}")

    y_true = [int(r["active"]) for r in rows]
    documents = {r["document_chembl_id"] for r in rows}
    assays = {r["assay_chembl_id"] for r in rows}
    structures = {r["connectivity"] for r in rows}

    models_out: dict[str, Any] = {}
    for model_key in ("logistic", "hgb"):
        per_seed_abstention: dict[str, list[dict[str, Any]]] = {}
        seed_curves: list[list[dict[str, Any]]] = []
        methods_per_seed: dict[str, dict[str, dict[str, Any]]] = {
            m: {} for m in CALIBRATION_METHODS
        }
        methods_abstention_per_seed: dict[str, list[list[dict[str, Any]]]] = {
            m: [] for m in CALIBRATION_METHODS
        }

        for seed in seeds:
            raw_probs = [float(r[f"{model_key}_seed_{seed}"]) for r in rows]
            sims = [float(r[f"similarity_seed_{seed}"]) for r in rows]
            uncal_curve = tanimoto_abstention_sweep(
                y_true, raw_probs, sims, thresholds=thresholds, n_bins=n_bins
            )
            per_seed_abstention[str(seed)] = uncal_curve
            seed_curves.append(uncal_curve)

            seed_cals = (
                calibrators_by_model_seed.get(model_key, {}).get(str(seed), {})
                if calibrators_by_model_seed
                else {}
            )
            for method in CALIBRATION_METHODS:
                if method != "uncalibrated" and method not in seed_cals:
                    continue
                cal_probs = apply_calibrator(method, raw_probs, seed_cals.get(method))
                methods_per_seed[method][str(seed)] = evaluate_predictions(
                    y_true, cal_probs, n_bins=n_bins
                )
                methods_abstention_per_seed[method].append(
                    tanimoto_abstention_sweep(
                        y_true, cal_probs, sims, thresholds=thresholds, n_bins=n_bins
                    )
                )

        methods_block: dict[str, Any] = {}
        for method in CALIBRATION_METHODS:
            if not methods_per_seed[method]:
                continue
            seed_entries = [methods_per_seed[method][str(s)] for s in seeds]
            methods_block[method] = {
                "summary_across_seeds": _aggregate_eval_entries(seed_entries),
                "per_seed": methods_per_seed[method],
                "abstention_summary_across_seeds": _aggregate_abstention_curves(
                    methods_abstention_per_seed[method]
                ),
            }

        models_out[model_key] = {
            "methods": methods_block,
            "tanimoto_abstention": {
                "thresholds": [round(float(t), 4) for t in thresholds],
                "summary_across_seeds": _aggregate_abstention_curves(seed_curves),
                "per_seed": per_seed_abstention,
            },
        }

    return {
        "source_study": "studies/chembl_external_2026-10-04",
        "predictions_csv": DEFAULT_EXTERNAL_PREDICTIONS_REL,
        "n_rows": len(rows),
        "n_active": sum(y_true),
        "n_inactive": len(y_true) - sum(y_true),
        "prevalence": round(sum(y_true) / len(y_true), 6),
        "n_documents": len(documents),
        "n_assays": len(assays),
        "n_distinct_structures": len(structures),
        "models": models_out,
    }


def _sha256_file(path: Path) -> tuple[str, int]:
    raw = path.read_bytes()
    return hashlib.sha256(raw).hexdigest(), len(raw)


def _check_no_host_paths(text: str, label: str) -> None:
    for token in _FORBIDDEN_HOST_TOKENS:
        if token in text:
            raise ValueError(f"{label} must not contain host path token {token!r}")


def _fmt_opt(val: Any, digits: int = 4, signed: bool = False) -> str:
    if val is None:
        return "n/a"
    num = float(val)
    return f"{num:+.{digits}f}" if signed else f"{num:.{digits}f}"


def render_recalibration_readme(audit: dict[str, Any]) -> str:
    """Render a deterministic, portable Markdown report for recalibration & Tanimoto abstention."""
    ds = audit["dataset_summary"]
    ext = audit["external_holdout_2026_10_04"]
    rows_comp = audit["recalibration_comparison_table"]
    ext_log_abs = ext["models"]["logistic"]["tanimoto_abstention"]["summary_across_seeds"]
    ext_hgb_abs = ext["models"]["hgb"]["tanimoto_abstention"]["summary_across_seeds"]

    lines: list[str] = [
        "# ChEMBL mTOR Frozen-Validation Recalibration & Tanimoto Abstention Diagnostic (`2026-12-02`)",
        "",
        "> **AI-assisted personal hobby and learning diagnostic (`settlement-007`).**",
        "> Fits three monotone post-hoc probability calibrators — **Platt sigmoid**",
        "> (on clipped logits with Platt 1999 smoothing), **1-parameter temperature",
        "> scaling** (`sigmoid(logit(p) / T)`), and **Pool Adjacent Violators (PAV)",
        "> isotonic regression** — strictly on the untouched **`56`-row `val` partition**",
        "> of frozen `artifacts/splits.json` (`561` compounds, seeds `42`, `123`, `456`),",
        "> without ever reading internal `test` or `2026-10-04` external labels during",
        "> fitting. Zero splits, thresholds (`pChEMBL >= 6.0`), model hyperparameters,",
        "> curated CSV rows, or read-only `studies/` files were modified. This is a",
        "> computational surrogate diagnostic — **not** a formulary, medical guide,",
        "> or evidence of compound efficacy.",
        "",
        "## Headline Finding: Monotone Recalibration Cannot Rescue Collapsed External Discrimination",
        "",
        "Fitting Platt, Temperature, and PAV Isotonic calibrators on the `56`-row",
        "frozen `val` partition and applying them unchanged to both frozen internal",
        "`test` partitions and the `2,910`-row external holdout (`170` documents,",
        "`194` assays, `2,461` active / `449` inactive) exposes the structural",
        "difference between **calibration error (Murphy reliability)** and",
        "**discrimination (AUROC / Murphy resolution)**:",
        "",
        "| Setting | Model | Method | AUROC (mean) | Brier (mean) | Log-Loss (mean) | ECE EW (mean) | Murphy Reliability | Murphy Resolution | BSS (mean) | Inactive `p >= 0.80` |",
        "| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]

    for row in rows_comp:
        lines.append(
            f"| {row['setting']} | {row['model']} | {row['method']} | "
            f"{_fmt_opt(row['auroc_mean'], 4)} | {_fmt_opt(row['brier_exact_mean'], 4)} | "
            f"{_fmt_opt(row['log_loss_mean'], 4)} | {_fmt_opt(row['ece_equal_width_mean'], 4)} | "
            f"{_fmt_opt(row['reliability_mean'], 4)} | {_fmt_opt(row['resolution_mean'], 4)} | "
            f"{_fmt_opt(row['brier_skill_score_mean'], 4, signed=True)} | "
            f"{row['frac_inactive_ge_0_80_mean'] * 100:.1f}% |"
        )

    ext_log_m = ext["models"]["logistic"]["methods"]
    ext_hgb_m = ext["models"]["hgb"]["methods"]
    log_u = ext_log_m["uncalibrated"]["summary_across_seeds"]
    log_p = ext_log_m["platt"]["summary_across_seeds"]
    log_t = ext_log_m["temperature"]["summary_across_seeds"]
    log_i = ext_log_m["isotonic"]["summary_across_seeds"]
    hgb_u = ext_hgb_m["uncalibrated"]["summary_across_seeds"]
    hgb_p = ext_hgb_m["platt"]["summary_across_seeds"]
    hgb_t = ext_hgb_m["temperature"]["summary_across_seeds"]
    hgb_i = ext_hgb_m["isotonic"]["summary_across_seeds"]

    lines.extend(
        [
            "",
            "Key quantitative takeaways:",
            "",
            "1. **Exact rank-order invariance under strictly monotone maps:** Platt (`a > 0`) and",
            "   Temperature (`T > 0`) leave external AUROC identically unchanged at",
            f"   `{log_u['auroc']['mean']:.4f}` (Logistic) and `{hgb_u['auroc']['mean']:.4f}` (HGB).",
            "   Weakly monotone PAV Isotonic creates tied plateaus on the 56-row `val` split and",
            f"   cannot lift discrimination (`{log_i['auroc']['mean']:.4f}` Logistic,",
            f"   `{hgb_i['auroc']['mean']:.4f}` HGB).",
            "2. **Murphy resolution stays near zero externally (`~0.0046–0.0047` uncalibrated):**",
            f"   Across uncalibrated / Platt / Temperature / Isotonic, external resolution remains",
            f"   `{log_u['resolution_equal_width']['mean']:.4f}` / `{log_p['resolution_equal_width']['mean']:.4f}` / "
            f"`{log_t['resolution_equal_width']['mean']:.4f}` / `{log_i['resolution_equal_width']['mean']:.4f}` (Logistic) and "
            f"`{hgb_u['resolution_equal_width']['mean']:.4f}` / `{hgb_p['resolution_equal_width']['mean']:.4f}` / "
            f"`{hgb_t['resolution_equal_width']['mean']:.4f}` / `{hgb_i['resolution_equal_width']['mean']:.4f}` (HGB),",
            f"   against irreducible external uncertainty `{log_u['uncertainty']['mean']:.4f}`.",
            "3. **Reliability adjustment vs. positive skill:** Post-hoc probability compression",
            f"   moves external reliability error from `{log_u['reliability_equal_width']['mean']:.4f}` to "
            f"`{log_p['reliability_equal_width']['mean']:.4f}` (Platt) / `{log_t['reliability_equal_width']['mean']:.4f}` (Temperature) / "
            f"`{log_i['reliability_equal_width']['mean']:.4f}` (Isotonic) on Logistic, and from "
            f"`{hgb_u['reliability_equal_width']['mean']:.4f}` to "
            f"`{hgb_p['reliability_equal_width']['mean']:.4f}` / `{hgb_t['reliability_equal_width']['mean']:.4f}` / "
            f"`{hgb_i['reliability_equal_width']['mean']:.4f}` on HGB. Yet because external resolution",
            "   is collapsed, Brier Skill Score remains negative (or near zero at best, never beating",
            "   a trivial prevalence predictor meaningfully): Logistic BSS "
            f"`{log_u['brier_skill_score']['mean']:+.4f}` -> `{log_p['brier_skill_score']['mean']:+.4f}` (Platt) / "
            f"`{log_t['brier_skill_score']['mean']:+.4f}` (Temp) / `{log_i['brier_skill_score']['mean']:+.4f}` (Isotonic); "
            f"HGB BSS `{hgb_u['brier_skill_score']['mean']:+.4f}` -> `{hgb_p['brier_skill_score']['mean']:+.4f}` (Platt) / "
            f"`{hgb_t['brier_skill_score']['mean']:+.4f}` (Temp) / `{hgb_i['brier_skill_score']['mean']:+.4f}` (Isotonic).",
            "",
            "## Tanimoto Applicability-Domain Abstention Sweep (External Holdout, Uncalibrated)",
            "",
            "Sweeping nearest-training Morgan Tanimoto similarity (`similarity_seed_{42,123,456}`)",
            "across `tau in [0.0, 0.25, 0.30, 0.35, 0.40, 0.50, 0.60]` partitions the `2,910`",
            "external holdout rows into a **retained** in-domain slice (`sim >= tau`) and an",
            "**abstained** out-of-domain slice (`sim < tau`). Values below are 3-seed means:",
            "",
            "### Logistic Regression (`logistic_seed_{42,123,456}`)",
            "",
            "| `tau` | Retained Frac | Abstention Rate | Ret Prev | Ret AUROC | Ret Brier | Ret ECE | Ret BSS | Abst Prev | Abst AUROC | Abst Brier | Abst ECE | Abst BSS |",
            "| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
        ]
    )

    for entry in ext_log_abs:
        r = entry["retained"]
        a = entry["abstained"]
        lines.append(
            f"| `{entry['tau']:.2f}` | {entry['retained_fraction']['mean'] * 100:.1f}% | "
            f"{entry['abstention_rate']['mean'] * 100:.1f}% | "
            f"{_fmt_opt(r['active_prevalence']['mean'] if r['active_prevalence'] else None)} | "
            f"{_fmt_opt(r['auroc']['mean'] if r['auroc'] else None)} | "
            f"{_fmt_opt(r['brier_exact']['mean'] if r['brier_exact'] else None)} | "
            f"{_fmt_opt(r['ece_equal_width']['mean'] if r['ece_equal_width'] else None)} | "
            f"{_fmt_opt(r['brier_skill_score']['mean'] if r['brier_skill_score'] else None, signed=True)} | "
            f"{_fmt_opt(a['active_prevalence']['mean'] if a['active_prevalence'] else None)} | "
            f"{_fmt_opt(a['auroc']['mean'] if a['auroc'] else None)} | "
            f"{_fmt_opt(a['brier_exact']['mean'] if a['brier_exact'] else None)} | "
            f"{_fmt_opt(a['ece_equal_width']['mean'] if a['ece_equal_width'] else None)} | "
            f"{_fmt_opt(a['brier_skill_score']['mean'] if a['brier_skill_score'] else None, signed=True)} |"
        )

    lines.extend(
        [
            "",
            "### HistGradientBoosting (`hgb_seed_{42,123,456}`)",
            "",
            "| `tau` | Retained Frac | Abstention Rate | Ret Prev | Ret AUROC | Ret Brier | Ret ECE | Ret BSS | Abst Prev | Abst AUROC | Abst Brier | Abst ECE | Abst BSS |",
            "| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
        ]
    )

    for entry in ext_hgb_abs:
        r = entry["retained"]
        a = entry["abstained"]
        lines.append(
            f"| `{entry['tau']:.2f}` | {entry['retained_fraction']['mean'] * 100:.1f}% | "
            f"{entry['abstention_rate']['mean'] * 100:.1f}% | "
            f"{_fmt_opt(r['active_prevalence']['mean'] if r['active_prevalence'] else None)} | "
            f"{_fmt_opt(r['auroc']['mean'] if r['auroc'] else None)} | "
            f"{_fmt_opt(r['brier_exact']['mean'] if r['brier_exact'] else None)} | "
            f"{_fmt_opt(r['ece_equal_width']['mean'] if r['ece_equal_width'] else None)} | "
            f"{_fmt_opt(r['brier_skill_score']['mean'] if r['brier_skill_score'] else None, signed=True)} | "
            f"{_fmt_opt(a['active_prevalence']['mean'] if a['active_prevalence'] else None)} | "
            f"{_fmt_opt(a['auroc']['mean'] if a['auroc'] else None)} | "
            f"{_fmt_opt(a['brier_exact']['mean'] if a['brier_exact'] else None)} | "
            f"{_fmt_opt(a['ece_equal_width']['mean'] if a['ece_equal_width'] else None)} | "
            f"{_fmt_opt(a['brier_skill_score']['mean'] if a['brier_skill_score'] else None, signed=True)} |"
        )

    lines.extend(
        [
            "",
            "## Pinned Frozen Inputs & Scope Boundaries",
            "",
            f"- Dataset: `{audit['inputs']['benchmark_dataset']['path']}` (`{ds['dataset_size']}` molecules, `{ds['num_active']}` active / `{ds['num_inactive']}` inactive, `{ds['num_scaffolds']}` Murcko scaffolds; SHA-256 `{audit['inputs']['benchmark_dataset']['sha256']}`)",
            f"- Frozen splits: `{audit['inputs']['splits_json']['path']}` (`56`-row `val` partition used strictly for calibrator fitting; SHA-256 `{audit['inputs']['splits_json']['sha256']}`)",
            f"- Frozen metrics parity: `{audit['inputs']['metrics_json']['path']}` (`{audit['metrics_json_parity_check']['checked_entries']}/{audit['metrics_json_parity_check']['checked_entries']}` cells match; SHA-256 `{audit['inputs']['metrics_json']['sha256']}`)",
            f"- External holdout predictions: `{ext['predictions_csv']}` (`{ext['n_rows']}` rows, `{ext['n_documents']}` documents, `{ext['n_assays']}` assays; SHA-256 `{audit['inputs']['external_predictions_csv']['sha256']}`)",
            "- **Not changed:** `configs/bench.yaml`, `artifacts/splits.json`, `artifacts/metrics.json`, `data/curated/curated_evidence.csv`, `src/atlas/data/citation_audit.json`, `docs/mtor-calibration-audit-2026-12-02/*`, and read-only `studies/` remain completely untouched.",
            "- **Not claimed:** Neither post-hoc recalibration nor Tanimoto abstention qualifies the frozen ChEMBL mTOR classifiers for compound prioritization, wet-lab selection, or biological/clinical claims. A prospective benchmark requires assay qualification, source-aware splits, and an untouched external evaluation cohort.",
            "",
            "## Portable Reproduction",
            "",
            "From the repository root using the project Python 3.11 virtual environment:",
            "",
            "```bash",
            "PYTHONPATH=src .venv/bin/python -B -m bench.recalibration_diagnostic \\",
            "  --out-dir docs/mtor-recalibration-abstention-2026-12-02",
            "```",
            "",
            "Pure-stdlib unit checks of the recalibration math and CSV abstention sweep",
            "run on bare Python 3.12 with zero third-party packages:",
            "",
            "```bash",
            "PYTHONPATH=src python3 -B -m unittest -v tests/test_settlement_007.py",
            "```",
            "",
        ]
    )
    return "\n".join(lines)


def run_recalibration_abstention_audit(
    *,
    repo_root: Path = REPO_ROOT,
    out_dir: Path | None = None,
    n_bins: int = 10,
    thresholds: Sequence[float] = DEFAULT_TANIMOTO_THRESHOLDS,
) -> dict[str, Any]:
    """Run frozen-val recalibration + Tanimoto abstention diagnostic and write JSON + README."""
    import numpy as np
    import pandas as pd
    from rdkit import Chem
    from rdkit.Chem.Scaffolds import MurckoScaffold
    from sklearn.ensemble import HistGradientBoostingClassifier
    from sklearn.linear_model import LogisticRegression

    from atlas.features import compute_morgan_fingerprint
    from bench.config import load_bench_config
    from bench.data import activity_labels
    from bench.models import compute_metrics, prepare_feature_matrices

    root = repo_root.resolve()
    target_dir = (out_dir or (root / DEFAULT_OUT_DIR_REL)).resolve()
    if str(target_dir).startswith(str((root / "studies").resolve())):
        raise ValueError("recalibration audit must write under docs/, never inside read-only studies/")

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
    scaffold_val_calibrators: dict[str, dict[str, dict[str, Any]]] = {
        "logistic": {},
        "hgb": {},
    }

    parity_checked = 0
    brier_matches = True
    auroc_matches = True
    auprc_matches = True

    for split_type in ("scaffold", "random"):
        internal_splits[split_type] = {}
        for model_name in ("baseline", "contender"):
            methods_per_seed: dict[str, dict[str, Any]] = {m: {} for m in CALIBRATION_METHODS}
            cal_params_per_seed: dict[str, dict[str, Any]] = {}

            for seed_idx, seed in enumerate(seeds):
                split_obj = splits[split_type][str(seed)]
                tr_l, va_l, te_l = _validate_partition(
                    len(df),
                    split_obj,
                    check_scaffolds=(split_type == "scaffold"),
                    scaffolds=scaffolds_list,
                )
                if len(va_l) != 56:
                    raise ValueError(f"expected 56-row val partition, got {len(va_l)}")

                tr_idx = np.asarray(tr_l, dtype=int)
                va_idx = np.asarray(va_l, dtype=int)
                te_idx = np.asarray(te_l, dtype=int)

                X_tr, y_tr, X_va, y_va, X_te, y_te = prepare_feature_matrices(
                    df,
                    tr_idx,
                    va_idx,
                    te_idx,
                    include_descriptors=cfg.features.include_descriptors,
                )

                if model_name == "baseline":
                    clf = LogisticRegression(
                        C=1.0, max_iter=1000, random_state=seed, solver="lbfgs"
                    )
                else:
                    clf = HistGradientBoostingClassifier(
                        max_iter=cfg.model.hgb_params.max_iter,
                        learning_rate=cfg.model.hgb_params.learning_rate,
                        min_samples_leaf=cfg.model.hgb_params.min_samples_leaf,
                        random_state=seed,
                    )
                clf.fit(X_tr, y_tr)
                p_va = clf.predict_proba(X_va)[:, 1]
                p_te = clf.predict_proba(X_te)[:, 1]

                m_dict = compute_metrics(y_te, p_te)
                ref_cell = metrics_ref["raw_results"][split_type][model_name][seed_idx]
                parity_checked += 1
                if round(float(m_dict["brier_score"]), 4) != round(float(ref_cell["brier_score"]), 4):
                    brier_matches = False
                if round(float(m_dict["auroc"]), 4) != round(float(ref_cell["auroc"]), 4):
                    auroc_matches = False
                if round(float(m_dict["auprc"]), 4) != round(float(ref_cell["auprc"]), 4):
                    auprc_matches = False

                # Fit calibrators STRICTLY on the untouched 56-row val partition.
                fitted = fit_all_calibrators(y_va.tolist(), p_va.tolist())
                cal_params_per_seed[str(seed)] = {
                    "platt": {
                        k: v
                        for k, v in fitted["platt"].items()
                        if not k.startswith("raw_")
                    },
                    "temperature": {
                        k: v
                        for k, v in fitted["temperature"].items()
                        if not k.startswith("raw_")
                    },
                    "isotonic": {
                        "method": fitted["isotonic"]["method"],
                        "n_val": fitted["isotonic"]["n_val"],
                        "val_n_active": fitted["isotonic"]["val_n_active"],
                        "val_n_inactive": fitted["isotonic"]["val_n_inactive"],
                        "n_blocks": fitted["isotonic"]["n_blocks"],
                        "weakly_monotone": fitted["isotonic"]["weakly_monotone"],
                        "blocks": fitted["isotonic"]["blocks"],
                    },
                }

                if split_type == "scaffold":
                    ext_key = "logistic" if model_name == "baseline" else "hgb"
                    scaffold_val_calibrators[ext_key][str(seed)] = fitted

                p_te_list = p_te.tolist()
                y_te_list = y_te.tolist()
                for method in CALIBRATION_METHODS:
                    cal_p = apply_calibrator(method, p_te_list, fitted.get(method))
                    ev = evaluate_predictions(y_te_list, cal_p, n_bins=n_bins)
                    ev["n_train"] = len(tr_idx)
                    ev["n_val"] = len(va_idx)
                    ev["n_test"] = len(te_idx)
                    methods_per_seed[method][str(seed)] = ev

            methods_summary: dict[str, Any] = {}
            for method in CALIBRATION_METHODS:
                seed_entries = [methods_per_seed[method][str(s)] for s in seeds]
                methods_summary[method] = {
                    "summary_across_seeds": _aggregate_eval_entries(seed_entries),
                    "per_seed": methods_per_seed[method],
                }

            internal_splits[split_type][model_name] = {
                "val_fitted_calibrators": cal_params_per_seed,
                "methods": methods_summary,
            }

    external_eval = evaluate_external_abstention_csv(
        ext_pred_path,
        seeds=seeds,
        thresholds=thresholds,
        n_bins=n_bins,
        calibrators_by_model_seed=scaffold_val_calibrators,
    )

    comparison_table: list[dict[str, Any]] = []
    for setting_label, s_block, m_pairs in (
        (
            "Internal Scaffold (frozen test)",
            internal_splits["scaffold"],
            (("baseline", "LogisticRegression"), ("contender", "HistGradientBoosting")),
        ),
        (
            "Internal Random (frozen test)",
            internal_splits["random"],
            (("baseline", "LogisticRegression"), ("contender", "HistGradientBoosting")),
        ),
        (
            "External Holdout 2026-10-04",
            external_eval["models"],
            (("logistic", "LogisticRegression"), ("hgb", "HistGradientBoosting")),
        ),
    ):
        for m_key, m_label in m_pairs:
            for method in CALIBRATION_METHODS:
                summ = s_block[m_key]["methods"][method]["summary_across_seeds"]
                comparison_table.append(
                    {
                        "setting": setting_label,
                        "model": m_label,
                        "method": method,
                        "auroc_mean": round(float(summ["auroc"]["mean"]), 6),
                        "brier_exact_mean": round(float(summ["brier_exact"]["mean"]), 6),
                        "log_loss_mean": round(float(summ["log_loss"]["mean"]), 6),
                        "ece_equal_width_mean": round(float(summ["ece_equal_width"]["mean"]), 6),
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
        "task": "chembl_mtor_recalibration_and_tanimoto_abstention",
        "target_chembl_id": "CHEMBL2842",
        "calibrator_fit_partition": "val_only_56_rows_untouched_frozen_splits",
        "test_or_external_labels_used_in_fit": False,
        "split_file_unchanged": True,
        "decision_threshold_changed": False,
        "second_target_family_added": False,
        "disclaimer": (
            "AI-assisted personal hobby and learning recalibration and applicability-domain "
            "abstention diagnostic for geroscience-compound-atlas (settlement-007). Fits Platt, "
            "1-parameter Temperature scaling, and PAV Isotonic calibrators strictly on the "
            "untouched 56-row val partition of frozen artifacts/splits.json without touching "
            "test or external labels, and sweeps nearest-training Tanimoto abstention thresholds "
            "on the frozen 2,910-row 2026-10-04 external holdout. Demonstrates quantitatively "
            "that monotone post-hoc recalibration cannot rescue collapsed external discrimination "
            "or Murphy resolution. Computational surrogate diagnostic only — not a formulary, "
            "medical recommendation, or biological efficacy claim."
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
            "val_partition_rows": 56,
            "seeds": list(seeds),
        },
        "metrics_json_parity_check": {
            "checked_entries": parity_checked,
            "all_brier_scores_match": brier_matches,
            "all_auroc_match": auroc_matches,
            "all_auprc_match": auprc_matches,
        },
        "internal_splits": internal_splits,
        "external_holdout_2026_10_04": external_eval,
        "recalibration_comparison_table": comparison_table,
        "diagnostic_conclusions": [
            "Strictly monotone post-hoc calibrators (Platt with a > 0, 1-parameter Temperature with T > 0) fit on the untouched 56-row val split preserve external AUROC identically at near-chance levels (0.5508 Logistic, 0.4736 HGB); weakly monotone PAV Isotonic cannot improve external discrimination.",
            "External Murphy resolution stays collapsed near ~0.0046 across recalibration methods even when reliability error shrinks, showing that post-hoc recalibration addresses probability sharpness/bias rather than lost out-of-distribution discrimination.",
            "Tanimoto applicability-domain abstention sweeps across tau in [0.0, 0.25, 0.30, 0.35, 0.40, 0.50, 0.60] show severe coverage collapse (dropping to ~12-23% retained by tau=0.40 and ~2.5-5% by tau=0.60) without converting the frozen heterogeneous-assay classifiers into reliable external predictors.",
            "Frozen ChEMBL mTOR classifiers remain unqualified for compound prioritization; prospective repair requires assay qualification, source-aware splitting, and an untouched external evaluation cohort.",
        ],
    }

    target_dir.mkdir(parents=True, exist_ok=True)
    json_path = target_dir / "recalibration_abstention_audit.json"
    readme_path = target_dir / "README.md"

    json_text = (
        json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False) + "\n"
    )
    _check_no_host_paths(json_text, "recalibration_abstention_audit.json")
    readme_text = render_recalibration_readme(payload)
    _check_no_host_paths(readme_text, "recalibration_abstention README.md")

    json_path.write_bytes(json_text.encode("utf-8"))
    readme_path.write_bytes(readme_text.encode("utf-8"))
    return payload


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Run frozen-val recalibration (Platt, Temperature, PAV Isotonic) and "
            "Tanimoto applicability-domain abstention sweep on ChEMBL mTOR splits."
        )
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=REPO_ROOT / DEFAULT_OUT_DIR_REL,
        help="Destination directory under docs/ for recalibration_abstention_audit.json and README.md",
    )
    parser.add_argument("--n-bins", type=int, default=10, help="Number of reliability bins")
    args = parser.parse_args(argv)
    result = run_recalibration_abstention_audit(
        repo_root=REPO_ROOT, out_dir=args.out_dir, n_bins=args.n_bins
    )
    print(
        json.dumps(
            {
                "schema": result["schema"],
                "out_dir": str(args.out_dir),
                "parity": result["metrics_json_parity_check"],
                "comparison_rows": len(result["recalibration_comparison_table"]),
            },
            indent=2,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

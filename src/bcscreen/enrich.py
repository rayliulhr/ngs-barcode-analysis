"""Enrichment scores for pooled selections (input/pre-selection vs post-selection).

Per replicate r and element i (barcode or variant), with counts c and pseudocount k:

    f = (c + k) / sum(c + k)
    lfc_r = log2(f_post / f_pre) - median over control elements(log2(f_post / f_pre))

Controls are wild-type or synonymous elements whose true effect is taken as zero; without controls the median of
all elements is used. Sampling variance of lfc_r (delta method, Poisson counts) is
``(1/(c_pre + k) + 1/(c_post + k)) / ln(2)^2``. Replicate-level noise beyond counting (bottlenecks, growth
noise) is estimated from the controls as an extra variance term:

    s0_r^2 = max(0, robust_var(lfc_r over controls) - median(sampling var over controls))

Replicates are combined by inverse-variance weighting with weights ``1 / (sampling var + s0_r^2)``; z = lfc / se,
two-sided normal p-values, Benjamini-Hochberg FDR. Elements whose input count is below ``min_input_count`` in
any replicate are flagged ``low_coverage`` and get no p-value. This is a simple, transparent model (close in spirit
to Enrich2's ratio scores with a control-derived error floor), not a full negative-binomial GLM.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy import stats

LN2 = np.log(2.0)


def bh_fdr(p) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values; NaN entries stay NaN."""
    p = np.asarray(p, dtype=float)
    out = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    pv = p[ok]
    n = pv.size
    if n == 0:
        return out
    order = np.argsort(pv)
    ranked = pv[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    adj = np.empty(n)
    adj[order] = np.minimum(ranked, 1.0)
    out[ok] = adj
    return out


def robust_var(x) -> float:
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    if x.size < 3:
        return float(np.var(x, ddof=1)) if x.size > 1 else 0.0
    mad = np.median(np.abs(x - np.median(x)))
    return float((1.4826 * mad) ** 2)


@dataclass
class EnrichmentConfig:
    pseudocount: float = 0.5
    min_input_count: int = 10
    fdr: float = 0.05
    min_abs_lfc: float = 1.0
    control_noise: bool = True   # add the control-derived s0 term; False = counting (Poisson) error only


def replicate_lfc(pre: pd.Series, post: pd.Series, controls: pd.Series, pc: float):
    """Return (lfc, sampling_var, s0_sq) for one replicate pair."""
    pre = pre.astype(float)
    post = post.astype(float)
    f_pre = (pre + pc) / (pre + pc).sum()
    f_post = (post + pc) / (post + pc).sum()
    raw = np.log2(f_post / f_pre)
    ref = raw[controls] if controls.any() else raw
    lfc = raw - float(np.median(ref))
    var = (1.0 / (pre + pc) + 1.0 / (post + pc)) / LN2**2
    if controls.sum() >= 3:
        s0_sq = max(0.0, robust_var(lfc[controls]) - float(np.median(var[controls])))
    else:
        s0_sq = 0.0
    return lfc, var, s0_sq


def enrichment(counts: pd.DataFrame, pairs: list[tuple[str, str]], controls=None,
               cfg: EnrichmentConfig | None = None) -> tuple[pd.DataFrame, dict]:
    """Score elements (rows of ``counts``) for a list of (pre_sample, post_sample) replicate pairs.

    ``controls`` is a boolean Series aligned to ``counts.index`` (or None). Returns (table, info) where info holds
    per-replicate s0 and replicate correlations.
    """
    cfg = cfg or EnrichmentConfig()
    if controls is None:
        controls = pd.Series(False, index=counts.index)
    controls = controls.reindex(counts.index).fillna(False).astype(bool)
    out = pd.DataFrame(index=counts.index)
    out["control"] = controls
    low = pd.Series(False, index=counts.index)
    lfcs, ws, s0 = [], [], {}
    for r, (pre, post) in enumerate(pairs, 1):
        lfc, var, s0_sq = replicate_lfc(counts[pre], counts[post], controls, cfg.pseudocount)
        if not cfg.control_noise:
            s0_sq = 0.0
        out[f"count_pre_r{r}"] = counts[pre]
        out[f"count_post_r{r}"] = counts[post]
        out[f"lfc_r{r}"] = lfc
        out[f"se_r{r}"] = np.sqrt(var + s0_sq)
        low |= counts[pre] < cfg.min_input_count
        lfcs.append(lfc.to_numpy())
        ws.append(1.0 / (var.to_numpy() + s0_sq))
        s0[f"r{r}"] = float(np.sqrt(s0_sq))
    L, W = np.vstack(lfcs), np.vstack(ws)
    out["lfc"] = (L * W).sum(0) / W.sum(0)
    out["se"] = np.sqrt(1.0 / W.sum(0))
    out["z"] = out["lfc"] / out["se"]
    p = 2 * stats.norm.sf(np.abs(out["z"].to_numpy()))
    p[low.to_numpy()] = np.nan
    out["p"] = p
    out["fdr"] = bh_fdr(p)
    out["low_coverage"] = low
    out["hit"] = (out["fdr"] < cfg.fdr) & (out["lfc"].abs() >= cfg.min_abs_lfc) & ~low
    out["direction"] = np.where(out["hit"], np.where(out["lfc"] > 0, "enriched", "depleted"), "")
    info = {"s0": s0, "replicate_correlation": replicate_correlation(out[~low], len(pairs))}
    return out, info


def replicate_correlation(table: pd.DataFrame, n_rep: int) -> list[dict]:
    rows = []
    for a in range(1, n_rep + 1):
        for b in range(a + 1, n_rep + 1):
            x, y = table[f"lfc_r{a}"], table[f"lfc_r{b}"]
            ok = np.isfinite(x) & np.isfinite(y)
            if ok.sum() < 3:
                continue
            rows.append({"rep_a": a, "rep_b": b, "n": int(ok.sum()),
                         "pearson": float(stats.pearsonr(x[ok], y[ok])[0]),
                         "spearman": float(stats.spearmanr(x[ok], y[ok])[0])})
    return rows


def aggregate_to_variants(counts: pd.DataFrame, barcode_to_variant: pd.Series) -> pd.DataFrame:
    """Sum barcode counts per variant (rows of the result are variants)."""
    v = barcode_to_variant.reindex(counts.index)
    return counts.groupby(v.values).sum()

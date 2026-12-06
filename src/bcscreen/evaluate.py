"""Compare pipeline output with simulation ground truth (used by tests and examples/benchmark.py)."""

from __future__ import annotations

from collections import Counter

import numpy as np
import pandas as pd

from .correct import BarcodeCorrector


def sim_truth_key(read_name: str) -> int:
    """Index of the true barcode, parsed from a simulated read name ``<sample>:<n>:bc<index>:<umi>``."""
    return int(read_name.split(":")[2][2:])


def correction_accuracy(raw_truth: Counter, corrector: BarcodeCorrector, whitelist: list[str]) -> dict:
    """Read-level accuracy of barcode assignment.

    Reads are split into those whose extracted barcode equals the true one ("clean") and those carrying a
    sequencing error or indel ("erroneous"). For each group: share assigned to the right barcode, to a wrong
    barcode, ambiguous, or unassigned.
    """
    c = Counter()
    for (raw, idx), n in raw_truth.items():
        true = whitelist[idx]
        group = "clean" if raw == true else "erroneous"
        m = corrector.match(raw)
        if m.barcode is None:
            out = m.status
        elif m.barcode == true:
            out = "correct"
        else:
            out = "wrong"
        c[(group, out)] += n
    res = {}
    for g in ("clean", "erroneous"):
        tot = sum(v for (gg, _), v in c.items() if gg == g)
        res[f"{g}_reads"] = tot
        for o in ("correct", "wrong", "ambiguous", "unassigned"):
            res[f"{g}_{o}"] = c[(g, o)] / tot if tot else np.nan
    tot = sum(c.values())
    res["all_reads"] = tot
    res["all_correct"] = (c[("clean", "correct")] + c[("erroneous", "correct")]) / tot
    res["all_wrong"] = (c[("clean", "wrong")] + c[("erroneous", "wrong")]) / tot
    return res


def hit_metrics(table: pd.DataFrame, true_lfc: pd.Series) -> dict:
    """Precision / recall of hit calls against true non-zero effects, plus effect-size accuracy."""
    t = table.copy()
    t["true_lfc"] = true_lfc.reindex(t.index)
    is_true = t["true_lfc"] != 0
    called = t["hit"]
    sign_ok = np.sign(t["lfc"]) == np.sign(t["true_lfc"])
    tp = int((called & is_true & sign_ok).sum())
    fp = int((called & ~(is_true & sign_ok)).sum())
    fn = int((is_true & ~(called & sign_ok)).sum())
    scored = ~t["low_coverage"]
    nulls = scored & ~is_true
    res = {
        "n_true_effects": int(is_true.sum()), "n_called": int(called.sum()), "tp": tp, "fp": fp, "fn": fn,
        "precision": tp / (tp + fp) if tp + fp else np.nan,
        "recall": tp / (tp + fn) if tp + fn else np.nan,
        "null_fp_rate": float((called & nulls).sum() / nulls.sum()) if nulls.sum() else np.nan,
        "null_p_below_0.05": float((t.loc[nulls, "p"] < 0.05).mean()) if nulls.sum() else np.nan,
    }
    eff = scored & is_true
    if eff.sum() > 2:
        d = t.loc[eff, "lfc"] - t.loc[eff, "true_lfc"]
        res["effect_rmse"] = float(np.sqrt((d**2).mean()))
        res["effect_pearson"] = float(np.corrcoef(t.loc[eff, "lfc"], t.loc[eff, "true_lfc"])[0, 1])
    sc = t[scored]
    res["all_pearson"] = float(np.corrcoef(sc["lfc"], sc["true_lfc"])[0, 1])
    return res


def molecule_count_error(est: pd.DataFrame, truth: pd.DataFrame) -> dict:
    """Median absolute relative error of per-barcode counts vs the true number of sequenced molecules."""
    out = {}
    for c in est.columns:
        tr = truth[c].reindex(est.index).astype(float)
        ok = tr > 0
        rel = (est.loc[ok, c] - tr[ok]) / tr[ok]
        out[c] = {"median_abs_rel_error": float(rel.abs().median()), "total_ratio": float(est[c].sum() / tr.sum())}
    return out

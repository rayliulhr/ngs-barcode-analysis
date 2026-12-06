"""Library and run QC: coverage, skew, PCR jackpotting."""

from __future__ import annotations

import numpy as np
import pandas as pd


def gini(x) -> float:
    """Gini coefficient of non-negative counts (0 = perfectly even, (n-1)/n = all in one element)."""
    x = np.sort(np.asarray(x, dtype=float))
    n = x.size
    if n == 0 or x.sum() == 0:
        return float("nan")
    cum = np.cumsum(x)
    return float((n + 1 - 2 * (cum / cum[-1]).sum()) / n)


def ratio_90_10(x) -> float:
    """Ratio of the 90th to the 10th percentile of counts (a common library-skew measure); inf if p10 is 0."""
    x = np.asarray(x, dtype=float)
    if x.size == 0:
        return float("nan")
    p10, p90 = np.percentile(x, [10, 90])
    return float(p90 / p10) if p10 > 0 else float("inf")


def lorenz(x):
    """Lorenz curve: (fraction of elements, cumulative fraction of reads), least abundant first."""
    x = np.sort(np.asarray(x, dtype=float))
    cum = np.concatenate([[0.0], np.cumsum(x)])
    return np.linspace(0, 1, x.size + 1), cum / cum[-1] if cum[-1] > 0 else cum


def coverage_stats(counts, thresholds=(1, 10, 100)) -> dict:
    """Coverage of the designed library in one sample. ``counts`` must have one entry per designed element
    (zeros included), e.g. a count-matrix column reindexed to the whitelist."""
    vals = np.asarray(counts, dtype=float)
    d = {"library_size": int(vals.size), "total": float(vals.sum()),
         "mean_per_element": float(vals.mean()), "median_per_element": float(np.median(vals)),
         "gini": gini(vals), "ratio_90_10": ratio_90_10(vals)}
    for t in thresholds:
        d[f"frac_ge_{t}"] = float((vals >= t).mean())
    return d


def jackpots(reads: pd.Series, top_molecule_reads: pd.Series, molecules: pd.Series,
             min_reads: int = 50, min_share: float = 0.3) -> pd.DataFrame:
    """Barcodes where one molecule (UMI group) holds a large share of the reads.

    A barcode is flagged when it has at least ``min_reads`` reads, more than one molecule, and its largest UMI group
    holds at least ``min_share`` of its reads. In read counts that one molecule would look like many; molecule counts
    are not affected. Returns a table of flagged barcodes.
    """
    df = pd.DataFrame({"reads": reads, "molecules": molecules, "top_molecule_reads": top_molecule_reads}).fillna(0)
    df["top_share"] = df["top_molecule_reads"] / df["reads"].where(df["reads"] > 0)
    df["reads_per_molecule"] = df["reads"] / df["molecules"].where(df["molecules"] > 0)
    flag = (df["reads"] >= min_reads) & (df["molecules"] > 1) & (df["top_share"] >= min_share)
    return df[flag].sort_values("top_share", ascending=False)

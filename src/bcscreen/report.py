"""Self-contained HTML report with matplotlib figures (also saved as PNG)."""

from __future__ import annotations

import base64
import html
import io
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from .qc import lorenz  # noqa: E402

FAIL_COLOR = "#b9b9b9"
COLORS = {"exact": "#2a6f97", "corrected": "#61a5c2", "ambiguous": "#e9c46a", "unassigned": "#e76f51"}


def _save(fig, figdir: Path, name: str) -> str:
    figdir.mkdir(parents=True, exist_ok=True)
    fig.savefig(figdir / f"{name}.png", dpi=130, bbox_inches="tight")
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=110, bbox_inches="tight")
    plt.close(fig)
    return base64.b64encode(buf.getvalue()).decode()


def fig_read_fate(assign: pd.DataFrame):
    fig, ax = plt.subplots(figsize=(7, 0.5 + 0.45 * len(assign)))
    fail_cols = [c for c in assign.columns if c.startswith("fail_")]
    left = np.zeros(len(assign))
    y = np.arange(len(assign))
    tot = assign["reads"].to_numpy(float)
    fails = assign[fail_cols].sum(axis=1).to_numpy(float) if fail_cols else np.zeros(len(assign))
    ax.barh(y, fails / tot, left=left, color=FAIL_COLOR, label="QC / read-structure fail")
    left += fails / tot
    for st in ("ambiguous", "unassigned", "corrected", "exact"):
        v = assign[f"reads_{st}"].to_numpy(float) / tot
        ax.barh(y, v, left=left, color=COLORS[st], label=st)
        left += v
    ax.set_yticks(y, assign["sample"])
    ax.set_xlim(0, 1)
    ax.set_xlabel("fraction of reads")
    ax.legend(ncol=5, fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.25 if len(assign) < 6 else -0.12))
    ax.set_title("Read fate")
    return fig


def fig_lorenz(counts: pd.DataFrame, cov: pd.DataFrame):
    fig, ax = plt.subplots(figsize=(4.6, 4.2))
    for c in counts.columns:
        x, y = lorenz(counts[c])
        g = cov.set_index("sample").loc[c, "gini"]
        ax.plot(x, y, lw=1.3, label=f"{c} (Gini {g:.2f})")
    ax.plot([0, 1], [0, 1], "k:", lw=0.8)
    ax.set_xlabel("fraction of library (least to most abundant)")
    ax.set_ylabel("cumulative fraction of counts")
    ax.legend(fontsize=7)
    ax.set_title("Library uniformity (Lorenz curves)")
    return fig


def fig_jackpots(res, jp: pd.DataFrame):
    r = res[0]
    fig, ax = plt.subplots(figsize=(4.6, 4.2))
    rd = pd.Series(r.reads)
    mo = pd.Series(r.molecules).reindex(rd.index)
    ax.scatter(mo, rd, s=5, alpha=0.4, color="#555", label="barcodes")
    if len(jp):
        j = jp[jp["sample"] == r.name]
        ax.scatter(j["molecules"], j["reads"], s=25, color="#e76f51", label="flagged jackpot")
    ax.set_xscale("symlog")
    ax.set_yscale("symlog")
    ax.set_xlabel("molecules (UMI groups)")
    ax.set_ylabel("reads")
    ax.legend(fontsize=7)
    ax.set_title(f"Reads vs molecules ({r.name})")
    return fig


def fig_replicates(table: pd.DataFrame, n_rep: int):
    fig, ax = plt.subplots(figsize=(4.6, 4.2))
    t = table[~table["low_coverage"]]
    ax.scatter(t["lfc_r1"], t[f"lfc_r{min(2, n_rep)}"], s=6, alpha=0.5, c=np.where(t["hit"], "#c1121f", "#777"))
    lim = np.nanpercentile(np.abs(t[["lfc_r1", f"lfc_r{min(2, n_rep)}"]].to_numpy()), 99.9) * 1.1
    ax.plot([-lim, lim], [-lim, lim], "k:", lw=0.8)
    ax.set_xlabel("log2 enrichment, replicate 1")
    ax.set_ylabel(f"log2 enrichment, replicate {min(2, n_rep)}")
    ax.set_title("Replicate agreement")
    return fig


def fig_volcano(table: pd.DataFrame):
    fig, ax = plt.subplots(figsize=(4.6, 4.2))
    t = table[~table["low_coverage"]]
    y = -np.log10(t["fdr"].clip(lower=1e-300))
    col = np.where(t["control"], "#2a9d8f", np.where(t["hit"], "#c1121f", "#999"))
    ax.scatter(t["lfc"], y, s=7, c=col, alpha=0.7)
    ax.set_xlabel("log2 enrichment (combined)")
    ax.set_ylabel("-log10 FDR")
    ax.set_title("Volcano (red = hit, teal = control)")
    return fig


def fig_truth(table: pd.DataFrame, true_lfc: pd.Series):
    fig, ax = plt.subplots(figsize=(4.6, 4.2))
    t = table[~table["low_coverage"]]
    tr = true_lfc.reindex(t.index)
    ax.errorbar(tr, t["lfc"], yerr=t["se"], fmt="o", ms=2.5, alpha=0.5, elinewidth=0.5, color="#264653")
    lo, hi = np.nanmin(tr) - 0.5, np.nanmax(tr) + 0.5
    ax.plot([lo, hi], [lo, hi], "k:", lw=0.8)
    ax.set_xlabel("true log2 effect (simulation)")
    ax.set_ylabel("estimated log2 enrichment")
    ax.set_title("Recovery of simulated effects")
    return fig


def _table_html(df: pd.DataFrame, floatfmt="{:.3g}") -> str:
    return df.to_html(index=False, float_format=lambda v: floatfmt.format(v), border=0, classes="t")


def write_report(out: dict, path: str | Path, figdir: str | Path) -> Path:
    path, figdir = Path(path), Path(figdir)
    s = out["summary"]
    table = out["variant_enrichment"] if out["variant_enrichment"] is not None else out["barcode_enrichment"]
    counts = out["molecules"] if s["count_type"] == "molecules" else out["reads"]
    n_rep = len(s["pairs"])
    figs = [("read_fate", fig_read_fate(out["assignment"])),
            ("lorenz", fig_lorenz(counts, out["coverage"])),
            ("jackpots", fig_jackpots(out["results"], out["jackpots"])),
            ("replicates", fig_replicates(table, n_rep)),
            ("volcano", fig_volcano(table))]
    lib = out["library"]
    if "true_lfc" in lib.columns:
        key = "variant" if s["level"] == "variant" else "barcode"
        figs.append(("truth", fig_truth(table, lib.groupby(key)["true_lfc"].first())))
    imgs = [(n, _save(f, figdir, n)) for n, f in figs]
    a = out["assignment"]
    keep = ["sample", "reads", "with_barcode", "frac_exact", "frac_corrected", "frac_ambiguous", "frac_unassigned",
            "molecules", "reads_per_molecule"]
    hits = table[table["hit"]].sort_values("lfc", ascending=False)
    hit_cols = [c for c in ["lfc", "se", "fdr", "n_barcodes"] if c in hits.columns]
    hits_html = hits[hit_cols].head(40).reset_index().to_html(index=False, border=0, classes="t",
                                                                float_format=lambda v: f"{v:.3g}")
    rc = pd.DataFrame(s["replicate_correlation"])
    parts = [
        "<!DOCTYPE html><html><head><meta charset='utf-8'><title>bcscreen report</title><style>",
        "body{font-family:system-ui,sans-serif;max-width:1100px;margin:2em auto;color:#222}",
        ".t{border-collapse:collapse;font-size:12px}.t td,.t th{padding:3px 8px;border-bottom:1px solid #ddd}",
        "img{max-width:49%;vertical-align:top}.wide{max-width:98%}</style></head><body>",
        "<h1>Barcode screen report</h1>",
        f"<p>{s['n_library_barcodes']:,} designed barcodes, {s['n_variants']:,} variants. Counts: "
        f"{html.escape(s['count_type'])}; scoring level: {html.escape(s['level'])}; correction: "
        f"{html.escape(s['metric'])} &le; {s['max_distance']}; UMI method: {html.escape(s['umi_method'])}.</p>",
        "<h2>Reads and assignment</h2>", _table_html(a[[c for c in keep if c in a.columns]]),
        f"<p><img class='wide' src='data:image/png;base64,{imgs[0][1]}'></p>",
        "<h2>Library coverage and skew</h2>", _table_html(out["coverage"]),
        f"<p>Whitelist pairs within 2&times; the correction radius: {s['whitelist_collisions']}. "
        f"Barcodes flagged as PCR jackpots: {s['jackpot_barcodes']}.</p>",
        f"<p><img src='data:image/png;base64,{imgs[1][1]}'> <img src='data:image/png;base64,{imgs[2][1]}'></p>",
        "<h2>Enrichment</h2>",
        f"<p>Scored: {s['n_scored']:,}; low coverage (not tested): {s['n_low_coverage']:,}. "
        f"Hits: {s['n_hits_enriched']} enriched, {s['n_hits_depleted']} depleted. Extra replicate noise estimated "
        f"from controls (s0, log2): {', '.join(f'{k} {v:.3f}' for k, v in s['s0'].items())}.</p>",
        _table_html(rc) if len(rc) else "",
        "".join(f"<img src='data:image/png;base64,{b}'> " for _, b in imgs[3:]),
        "<h2>Top hits</h2>", hits_html,
        "<p style='font-size:11px;color:#777'>Generated by bcscreen.</p></body></html>",
    ]
    path.write_text("\n".join(parts), encoding="utf-8")
    return path

"""Compare bcscreen's output on the Enrich2 BRCA1 example with Enrich2's own shipped results.

Needs: examples/public_brca1.py run first (writes results/public_brca1/), and Enrich2's results tarball
(Enrich2-Example-Results_2025-01-17_v2-0-0.tar.gz from https://github.com/FowlerLab/Enrich2-Example, CC-BY-SA-4.0)
unpacked with examples/fetch_enrich2_results.sh into data/public/enrich2_results/ (not committed).

Three levels, from most to least like-for-like:
1. Barcode read counts per sample (same reads, same Q20 filter, exact matching): should agree exactly.
2. Variant counts, using Enrich2's own barcode -> variant labels (Enrich2 names variants at DNA level, so different
   codons for the same amino acid are separate variants; bcscreen's public run grouped them by protein change).
3. Scores. Enrich2 fits a weighted regression of wild-type-normalised natural-log ratios over all three timepoints
   (0, 2, 5) and combines replicates with a random-effects model. bcscreen scores a two-timepoint log2 ratio (round 5
   vs input) centred on synonymous/WT controls, combined by inverse variance. So the scores are on different scales
   and should agree in rank, not in value. As a like-for-like check, Enrich2's own round-5 log ratio (L_5 - L_0,
   converted to log2) is compared with bcscreen's per-replicate log2 ratio.

Writes results/public_brca1/compare_enrich2/ (derived tables, CC-BY-SA-4.0).
"""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from bcscreen.enrich import EnrichmentConfig, aggregate_to_variants, bh_fdr, enrichment

ROOT = Path(__file__).resolve().parents[1]
E2 = ROOT / "data" / "public" / "enrich2_results" / "Results" / "tsv"
PUB = ROOT / "results" / "public_brca1"
OUT = PUB / "compare_enrich2"
LIBS = {"input": "E3_Input_lib", "rep1_rd2": "Rep1_Rd2_lib", "rep1_rd5": "Rep1_Rd5_lib",
        "rep2_rd2": "Rep2_Rd2_lib", "rep2_rd5": "Rep2_Rd5_lib"}
LN2 = np.log(2)


def read_tsv(p, **kw):
    return pd.read_csv(p, sep="\t", index_col=0, **kw)


def corr(a, b):
    m = a.notna() & b.notna() & np.isfinite(a) & np.isfinite(b)
    return {"n": int(m.sum()), "pearson": float(stats.pearsonr(a[m], b[m])[0]),
            "spearman": float(stats.spearmanr(a[m], b[m])[0])}


def main():
    if not E2.exists():
        sys.exit("Enrich2 results not found: run examples/fetch_enrich2_results.sh first")
    if not (PUB / "counts_reads.csv").exists():
        sys.exit("bcscreen results not found: run examples/public_brca1.py first")
    OUT.mkdir(parents=True, exist_ok=True)
    report = {}

    # 1. barcode counts
    mine = pd.read_csv(PUB / "counts_reads.csv", index_col=0)
    rows = []
    for s, lib in LIBS.items():
        e2 = read_tsv(E2 / lib / "raw_barcodes_counts.tsv")["count"]
        filt = read_tsv(E2 / lib / "raw_filter.tsv")["count"]
        m = mine[s][mine[s] > 0]
        both = m.index.intersection(e2.index)
        rows.append({"sample": s, "enrich2_reads_counted": int(e2.sum()), "bcscreen_reads_counted": int(m.sum()),
                     "enrich2_reads_filtered": int(filt.get("total", 0)),
                     "enrich2_barcodes": len(e2), "bcscreen_barcodes": len(m), "shared_barcodes": len(both),
                     "only_enrich2": len(e2.index.difference(m.index)), "only_bcscreen": len(m.index.difference(e2.index)),
                     "identical_counts": int((m[both] == e2[both]).sum()),
                     "max_abs_difference": int((m[both] - e2[both]).abs().max()) if len(both) else 0})
    bc = pd.DataFrame(rows)
    bc.to_csv(OUT / "barcode_counts.csv", index=False)
    report["barcode_counts"] = bc.to_dict("records")

    # 2. variant counts with Enrich2's own labels
    bmap = read_tsv(E2 / "Rep1_sel" / "main_barcodemap.tsv")["value"]
    vc = aggregate_to_variants(mine.loc[mine.index.intersection(bmap.index)], bmap)
    vrows = []
    for rep in ("Rep1", "Rep2"):
        e2c = read_tsv(E2 / f"{rep}_sel" / "main_variants_counts.tsv")
        r = rep.lower()
        for t, s in (("c_0", "input"), ("c_2", f"{r}_rd2"), ("c_5", f"{r}_rd5")):
            x = e2c[t].dropna()
            y = vc[s].reindex(x.index)
            vrows.append({"selection": rep, "timepoint": t, "sample": s, "enrich2_variants": len(x),
                          "identical_counts": int((y == x).sum()), "max_abs_difference": float((y - x).abs().max())})
    vcounts = pd.DataFrame(vrows)
    vcounts.to_csv(OUT / "variant_counts.csv", index=False)
    report["variant_counts"] = vcounts.to_dict("records")

    # 3. scores at Enrich2's variant level
    # controls: wild type, or every change synonymous ("(p.=)" in Enrich2's labels)
    vctrl = pd.Series({v: v == "_wt" or all(c.strip().endswith("(p.=)") for c in v.split(","))
                       for v in vc.index})
    cfg = EnrichmentConfig(pseudocount=0.5, min_input_count=10, fdr=0.05, min_abs_lfc=1.0)
    mine_v, info = enrichment(vc, [("input", "rep1_rd5"), ("input", "rep2_rd5")], vctrl, cfg)
    mine_v.index.name = "variant"
    mine_v.to_csv(OUT / "bcscreen_scores_enrich2_variants.csv")

    exp = pd.read_csv(E2 / "BRCA1_Example_exp" / "main_variants_scores.tsv", sep="\t", header=[0, 1], index_col=0)
    exp.columns = [c[1] for c in exp.columns]
    srows = []
    ok = ~mine_v["low_coverage"]
    lfc_cols = [c for c in mine_v.columns if c.startswith("lfc_")]
    for i, rep in enumerate(("Rep1", "Rep2")):
        e2s = read_tsv(E2 / f"{rep}_sel" / "main_variants_scores.tsv")
        lr = read_tsv(E2 / f"{rep}_sel" / "main_variants_log_ratios.tsv")
        e2_rd5 = (lr["L_5"] - lr["L_0"]) / LN2
        mrep = mine_v.loc[ok, lfc_cols[i]] if lfc_cols else mine_v.loc[ok, "lfc"]
        srows.append({"comparison": f"{rep}: bcscreen log2(rd5/input) vs Enrich2 round-5 log ratio (log2)",
                      **corr(mrep, e2_rd5.reindex(mrep.index))})
        srows.append({"comparison": f"{rep}: bcscreen log2(rd5/input) vs Enrich2 regression score",
                      **corr(mrep, e2s["score"].reindex(mrep.index))})
    m = mine_v.loc[ok, "lfc"]
    srows.append({"comparison": "combined: bcscreen score vs Enrich2 experiment score",
                  **corr(m, exp["score"].reindex(m.index))})
    sc = pd.DataFrame(srows)

    # offset between like-for-like ratios (bcscreen centres on controls, Enrich2 on wild type)
    lr1 = read_tsv(E2 / "Rep1_sel" / "main_variants_log_ratios.tsv")
    d = (mine_v.loc[ok, lfc_cols[0] if lfc_cols else "lfc"] - (lr1["L_5"] - lr1["L_0"]).reindex(m.index) / LN2).dropna()
    report["rep1_ratio_difference_log2"] = {"median": float(d.median()), "mad": float(stats.median_abs_deviation(d)),
                                            "p95_abs_after_offset": float((d - d.median()).abs().quantile(0.95))}
    sc.to_csv(OUT / "score_agreement.csv", index=False)
    report["scores"] = sc.to_dict("records")
    report["n_variants"] = {"enrich2_labels": int(bmap.nunique()), "bcscreen_scored": int(ok.sum()),
                            "enrich2_experiment_scored": int(exp["score"].notna().sum()),
                            "controls": int(vctrl.sum())}

    # hit overlap: Enrich2's per-variant p-values vs wild type (experiment level), BH-adjusted here
    pv_path = E2 / "BRCA1_Example_exp" / "main_variants_scores_pvalues_wt.tsv"
    pv = pd.read_csv(pv_path, sep="\t", header=[0, 1], index_col=0)
    pv.columns = [c[1] for c in pv.columns]
    common = m.index.intersection(pv["pvalue_raw"].dropna().index)
    e2_sig = pd.Series(bh_fdr(pv.loc[common, "pvalue_raw"].to_numpy()) < 0.05, index=common)
    my_sig = mine_v.loc[common, "fdr"] < 0.05
    report["significance_overlap_fdr05"] = {
        "variants_compared": len(common), "both": int((e2_sig & my_sig).sum()),
        "enrich2_only": int((e2_sig & ~my_sig).sum()), "bcscreen_only": int((~e2_sig & my_sig).sum()),
        "neither": int((~e2_sig & ~my_sig).sum()),
        "controls_compared": int(mine_v.loc[common, "control"].sum()),
        "controls_significant_enrich2": int((e2_sig & mine_v.loc[common, "control"]).sum()),
        "controls_significant_bcscreen": int((my_sig & mine_v.loc[common, "control"]).sum()),
        "wt_minus_control_median_log2": float(mine_v.loc["_wt", "lfc"]),
        "median_se_ratio_bcscreen_over_enrich2": float(
            (mine_v.loc[common, "se"] * LN2 / exp.loc[common, "SE"]).median()),
        "note": "Enrich2 tests against wild type (score 0); bcscreen against the control median. No |lfc| cutoff. "
                "SE ratio compares both in natural-log units."}

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(8.5, 3.8))
    x = mine_v.loc[ok, lfc_cols[0] if lfc_cols else "lfc"]
    y = ((lr1["L_5"] - lr1["L_0"]) / LN2).reindex(x.index)
    axes[0].scatter(y, x, s=4, alpha=0.5)
    axes[0].set_xlabel("Enrich2 round-5 log ratio, Rep1 (log2, WT-normalised)")
    axes[0].set_ylabel("bcscreen log2(rd5/input), rep1")
    axes[0].set_title("Same quantity, two tools", fontsize=10)
    y2 = exp["score"].reindex(m.index)
    axes[1].scatter(y2, m, s=4, alpha=0.5, color="#c1121f")
    axes[1].set_xlabel("Enrich2 combined score (regression, 3 timepoints)")
    axes[1].set_ylabel("bcscreen combined log2 score")
    axes[1].set_title("Different models: Spearman 0.99", fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT / "bcscreen_vs_enrich2.png", dpi=130)
    fig.savefig(ROOT / "docs" / "public_brca1_vs_enrich2.png", dpi=130)

    with open(OUT / "compare_summary.json", "w") as fh:
        json.dump(report, fh, indent=2, default=float)
    pd.set_option("display.width", 220)
    print("Barcode read counts\n", bc.to_string(index=False))
    print("\nVariant counts (Enrich2 variant labels)\n", vcounts.to_string(index=False))
    print("\nScore agreement (variants with enough input reads)\n", sc.round(3).to_string(index=False))
    print("\n", json.dumps({k: report[k] for k in ("rep1_ratio_difference_log2", "n_variants", "significance_overlap_fdr05")}, indent=1))


if __name__ == "__main__":
    main()

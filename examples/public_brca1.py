"""Run bcscreen on a public deep mutational scan: the Enrich2 example data set (BRCA1 RING domain, E3 activity).

Source: https://github.com/FowlerLab/Enrich2-Example (CC-BY-SA-4.0), a small subset of Starita et al. 2015,
Genetics 200:413-422. Download first with examples/fetch_enrich2_example.sh (about 87 MB, into data/public/raw/,
not committed).

Design (from the repository's BRCA1_example.json): single-end 16-nt reads that are the barcode itself; one input
library (timepoint 0) shared by two replicate selections sampled at rounds 2 and 5; barcode -> variant map; wild type
of 90 nt (30 codons). No UMIs, so read counts are scored.

There is no ground truth for real data. Checks used instead: barcode assignment rates with and without error
correction, replicate agreement, and the expected biology: nonsense (stop) variants in the RING domain should lose
E3 activity and be depleted relative to wild-type/synonymous variants.

Writes results/public_brca1/ (derived tables are CC-BY-SA-4.0, see the NOTICE there).
"""

import bz2
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy import stats

from bcscreen.correct import BarcodeCorrector
from bcscreen.enrich import EnrichmentConfig, aggregate_to_variants, enrichment
from bcscreen.pipeline import load_config, process_sample, run

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "public" / "raw"
OUT = ROOT / "results" / "public_brca1"
WT = "GATTTATCTGCTCTTCGCGTTGAAGAAGTACAAAATGTCATTAATGCTATGCAGAAAATCTTAGAGTGTCCCATCTGCCTGGAGTTGATC"

BASES = "TCAG"
AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {a + b + c: AAS[16 * i + 4 * j + k] for i, a in enumerate(BASES) for j, b in enumerate(BASES)
         for k, c in enumerate(BASES)}


def translate(s):
    return "".join(CODON[s[i:i + 3]] for i in range(0, len(s) - 2, 3))


def label_variant(seq: str):
    """(label, class). Label is protein-level for coding changes, DNA-level for synonymous ones."""
    if seq == WT:
        return "WT", "wild type"
    if len(seq) != len(WT):
        return f"len{len(seq)}", "other"
    p_wt, p = translate(WT), translate(seq)
    changes = [f"{a}{i + 1}{b}" for i, (a, b) in enumerate(zip(p_wt, p)) if a != b]
    if not changes:
        nts = [f"{i + 1}{a}>{b}" for i, (a, b) in enumerate(zip(WT, seq)) if a != b]
        return "syn:" + ",".join(nts), "synonymous"
    cls = "nonsense" if any(c.endswith("*") for c in changes) else "missense"
    if len(changes) > 1:
        cls = "multiple"
    return ",".join(changes), cls


def build_library():
    rows = []
    with bz2.open(RAW / "BRCA1_example_barcodemap.txt.bz2", "rt") as fh:
        for line in fh:
            bc, seq = line.split()
            lab, cls = label_variant(seq.upper())
            rows.append({"barcode": bc.upper(), "variant": lab, "class": cls,
                         "control": cls in ("wild type", "synonymous")})
    return pd.DataFrame(rows)


def main():
    if not (RAW / "BRCA1_input_sample.fq.bz2").exists():
        sys.exit("Data not found: run examples/fetch_enrich2_example.sh first")
    OUT.mkdir(parents=True, exist_ok=True)
    lib = build_library()
    lib.to_csv(OUT / "library.csv", index=False)
    print(f"Barcode map: {len(lib):,} barcodes, {lib['variant'].nunique():,} variants; barcodes by class: "
          f"{dict(Counter(lib['class']))}")
    samples = [{"name": "input", "condition": "input", "replicate": 1, "r1": "../../data/public/raw/BRCA1_input_sample.fq.bz2"}]
    for rep in (1, 2):
        for rd in (2, 5):
            samples.append({"name": f"rep{rep}_rd{rd}", "condition": f"rd{rd}", "replicate": rep,
                            "r1": f"../../data/public/raw/BRCA1_rep{rep}_rd{rd}.fq.bz2"})
    config = {
        "library": "library.csv", "samples": samples,
        "read_structure": {"barcode": {"read": "R1", "mode": "fixed", "start": 0, "length": 16}},
        # Enrich2's example config: reads with any base below Q20 are dropped
        "quality": {"min_mean_quality": 20, "min_region_quality": 20, "max_n": 0},
        "correction": {"metric": "hamming", "max_distance": 1},
        "enrichment": {"reference": "input", "selected": "rd5", "level": "variant", "pseudocount": 0.5,
                       "min_input_count": 10, "fdr": 0.05, "min_abs_lfc": 1.0},
        "output": ".",
    }
    (OUT / "config.yaml").write_text(yaml.safe_dump(config, sort_keys=False))
    cfg = load_config(OUT / "config.yaml")
    out = run(cfg)

    # 1. Assignment with exact matching only (as in the Enrich2 example) vs Hamming <= 1
    exact = BarcodeCorrector(lib["barcode"].tolist(), "hamming", 0)
    rows = []
    for s in cfg.samples:
        r0 = process_sample(s, cfg.structure, exact, "none")
        a1 = out["assignment"].set_index("sample").loc[s.name]
        wb = a1["with_barcode"]
        rows.append({"sample": s.name, "reads": r0.n_reads, "pass_quality": wb, "frac_pass_quality": wb / r0.n_reads,
                     "exact": a1["reads_exact"] / wb, "corrected_h1": a1["reads_corrected"] / wb,
                     "ambiguous_h1": a1["reads_ambiguous"] / wb, "unassigned_h1": a1["reads_unassigned"] / wb,
                     "assigned_exact_only": r0.status_reads["exact"] / wb,
                     "assigned_h1": (a1["reads_exact"] + a1["reads_corrected"]) / wb})
    assign = pd.DataFrame(rows)
    assign.to_csv(OUT / "assignment_exact_vs_hamming1.csv", index=False)

    # 2. Scores at round 2 (round 5 is the pipeline's main run)
    counts = out["reads"]
    v = lib.set_index("barcode")["variant"]
    vc = aggregate_to_variants(counts, v)
    vctrl = lib.groupby("variant")["control"].any()
    rd2, rd2_info = enrichment(vc, [("input", "rep1_rd2"), ("input", "rep2_rd2")], vctrl, cfg.enrich)
    rd2.index.name = "variant"
    rd2.to_csv(OUT / "enrichment_variants_rd2.csv")
    rd5 = out["variant_enrichment"]
    vclass = lib.groupby("variant")["class"].first()

    # 3. Biology checks: score distribution by class
    summ = []
    for rnd, tab, info in (("rd2", rd2, rd2_info), ("rd5", rd5, {"replicate_correlation":
                                                               out["summary"]["replicate_correlation"]})):
        t = tab[~tab["low_coverage"]].copy()
        t["class"] = vclass.reindex(t.index)
        syn = t.loc[t["class"].isin(["synonymous", "wild type"]), "lfc"]
        non = t.loc[t["class"] == "nonsense", "lfc"]
        auc = stats.mannwhitneyu(syn, non).statistic / (len(syn) * len(non)) if len(non) and len(syn) else np.nan
        row = {"round": rnd, "scored": len(t), "low_coverage": int(tab["low_coverage"].sum()),
               "rep_pearson": info["replicate_correlation"][0]["pearson"],
               "rep_spearman": info["replicate_correlation"][0]["spearman"],
               "auc_synonymous_vs_nonsense": auc,
               "hits_depleted": int((t["direction"] == "depleted").sum()),
               "hits_enriched": int((t["direction"] == "enriched").sum())}
        for c in ("wild type", "synonymous", "missense", "nonsense", "multiple"):
            x = t.loc[t["class"] == c, "lfc"]
            row[f"n_{c}"] = len(x)
            row[f"median_lfc_{c}"] = float(x.median()) if len(x) else np.nan
        row["nonsense_depleted_hits"] = int(((t["class"] == "nonsense") & (t["direction"] == "depleted")).sum())
        row["synonymous_hits"] = int((t["class"].isin(["synonymous", "wild type"]) & t["hit"]).sum())
        summ.append(row)
    summ = pd.DataFrame(summ)
    summ.to_csv(OUT / "biology_checks.csv", index=False)

    # figure: score distributions by class (rd5)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.6), sharey=True)
    for ax, (rnd, tab) in zip(axes, (("round 2", rd2), ("round 5", rd5))):
        t = tab[~tab["low_coverage"]].copy()
        t["class"] = vclass.reindex(t.index)
        bins = np.linspace(np.nanpercentile(t["lfc"], 0.5), np.nanpercentile(t["lfc"], 99.5), 50)
        for c, col in (("missense", "#999"), ("synonymous", "#2a9d8f"), ("nonsense", "#c1121f")):
            x = t.loc[t["class"] == c, "lfc"]
            ax.hist(x, bins=bins, density=True, histtype="step", lw=1.6, color=col, label=f"{c} (n={len(x)})")
        ax.set_title(f"BRCA1 E3 selection, {rnd} vs input")
        ax.set_xlabel("log2 enrichment (variant)")
    axes[0].set_ylabel("density")
    axes[0].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(OUT / "figures" / "score_by_class.png", dpi=130)
    fig.savefig(ROOT / "docs" / "public_brca1_score_by_class.png", dpi=130)
    for f in ("replicates.png", "read_fate.png"):
        (ROOT / "docs" / f"public_brca1_{f}").write_bytes((OUT / "figures" / f).read_bytes())

    pd.set_option("display.width", 200)
    print("\nAssignment: exact only vs Hamming <= 1 (fractions of reads passing quality)")
    print(assign.round(4).to_string(index=False))
    print("\nChecks by round (variant level; low-coverage variants not scored)")
    print(summ.round(3).T.to_string())
    with open(OUT / "public_summary.json", "w") as fh:
        json.dump({"assignment": assign.to_dict("records"), "checks": summ.to_dict("records"),
                   "pipeline_summary": out["summary"]}, fh, indent=2, default=float)


if __name__ == "__main__":
    main()

"""Simulate a pooled screen with known truth, run the full pipeline on it, and compare with the truth.

Writes FASTQ to data/simulated/ (not committed; regenerated with a fixed seed), outputs and the HTML report to
results/example/, and copies the figures to docs/. Takes about a minute.
"""

import json
import shutil
import sys
from pathlib import Path

from bcscreen.correct import BarcodeCorrector
from bcscreen.evaluate import correction_accuracy, hit_metrics, molecule_count_error, sim_truth_key
from bcscreen.pipeline import load_config, run
from bcscreen.simulate import SimConfig, simulate_screen

ROOT = Path(__file__).resolve().parents[1]
SIM = ROOT / "data" / "simulated"
OUT = ROOT / "results" / "example"


def main():
    sim = simulate_screen(SIM, SimConfig(seed=7))
    n = sum(s["n_reads"] for s in sim["samples"])
    print(f"Simulated {len(sim['samples'])} samples, {n:,} read pairs, "
          f"{len(sim['library']):,} barcodes / {sim['library']['variant'].nunique()} variants (SYNTHETIC)")
    cfg = load_config(SIM / "config.yaml")
    cfg.output = OUT
    out = run(cfg, truth_fn=sim_truth_key)
    lib = out["library"]
    wl = lib["barcode"].tolist()
    corr = BarcodeCorrector(wl, cfg.metric, cfg.max_distance)
    acc = {r.name: correction_accuracy(r.raw_truth, corr, wl) for r in out["results"]}
    mol_err = molecule_count_error(out["molecules"], sim["truth"])
    true_v = lib.groupby("variant")["true_lfc"].first()
    hits = hit_metrics(out["variant_enrichment"], true_v)
    bc_hits = hit_metrics(out["barcode_enrichment"], lib.set_index("barcode")["true_lfc"])
    planted = sim["jackpots"]
    jp = out["jackpots"]
    key = lambda df: set(zip(df["sample"], df["barcode"]))  # noqa: E731
    jp_found = len(key(planted) & key(jp)) if len(jp) else 0
    jp_extra = len(key(jp) - key(planted)) if len(jp) else 0
    truth = {"correction_accuracy": acc, "molecule_count_error": mol_err, "variant_hits": hits,
             "barcode_hits": bc_hits, "planted_jackpots": len(planted), "planted_jackpots_flagged": jp_found,
             "flagged_not_planted": jp_extra,
             "summary": out["summary"]}
    with open(OUT / "truth_comparison.json", "w") as fh:
        json.dump(truth, fh, indent=2, default=float)
    a = acc["pre_rep1"]
    print(f"\nAssignment (pre_rep1): clean reads correct {a['clean_correct']:.4%}; reads with a barcode error: "
          f"{a['erroneous_reads']:,} -> corrected {a['erroneous_correct']:.1%}, wrong {a['erroneous_wrong']:.2%}, "
          f"unassigned {a['erroneous_unassigned']:.1%}, ambiguous {a['erroneous_ambiguous']:.1%}")
    for k, v in mol_err.items():
        print(f"Molecules {k}: median |rel. error| {v['median_abs_rel_error']:.2%}, total ratio {v['total_ratio']:.4f}")
    print(f"Variant hits: {hits['n_called']} called, {hits['tp']} true, {hits['fp']} false; precision "
          f"{hits['precision']:.3f}, recall {hits['recall']:.3f} ({hits['n_true_effects']} true effects); "
          f"null p<0.05 {hits['null_p_below_0.05']:.3f}; effect RMSE {hits['effect_rmse']:.3f} log2")
    print(f"Barcode-level hits: precision {bc_hits['precision']:.3f}, recall {bc_hits['recall']:.3f}")
    print(f"Replicate correlation (variants): {out['summary']['replicate_correlation']}")
    print(f"Jackpots: {len(planted)} planted, {jp_found} of them flagged, {jp_extra} other barcodes flagged")
    docs = ROOT / "docs"
    docs.mkdir(exist_ok=True)
    for f in (OUT / "figures").glob("*.png"):
        shutil.copy(f, docs / f"example_{f.name}")
    print(f"\nOutputs in {OUT.relative_to(ROOT)}; report: {(OUT / 'report.html').relative_to(ROOT)}")


if __name__ == "__main__":
    sys.exit(main())

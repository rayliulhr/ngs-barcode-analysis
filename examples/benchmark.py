"""Ground-truth benchmark on simulated screens (all data SYNTHETIC; fixed seeds).

A. Barcode error correction: no correction vs Hamming 1 vs Levenshtein 1 vs Levenshtein 2 (read-level accuracy).
B. Replicate simulations (5 seeds, default settings): hit precision/recall, null calibration with and without the
   control-derived noise term, molecule-count error for reads / unique UMIs / directional UMIs, and the effect of
   PCR jackpots when scoring reads instead of molecules.
C. Sequencing-depth sweep: precision/recall vs molecules per sample.
D. UMI deduplication when UMI errors get through: default QC vs no per-base QC on the UMI and barcode.
Writes results/benchmark_*.csv. Takes about 10 minutes.
"""

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

from bcscreen.correct import BarcodeCorrector
from bcscreen.enrich import EnrichmentConfig, enrichment
from bcscreen.evaluate import correction_accuracy, hit_metrics, molecule_count_error, sim_truth_key
from bcscreen.pipeline import load_config, process_sample, run
from bcscreen.simulate import SimConfig, simulate_screen
from bcscreen.umi import dedup_barcodes

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / "data" / "benchmark"
RES = ROOT / "results"
quiet = lambda *a: None  # noqa: E731


def part_a():
    d = WORK / "seed7"
    sim = simulate_screen(d, SimConfig(seed=7))
    cfg = load_config(d / "config.yaml")
    lib = pd.read_csv(d / "library.csv")
    wl = lib["barcode"].tolist()
    rows = []
    for metric, dist in (("hamming", 0), ("hamming", 1), ("levenshtein", 1), ("levenshtein", 2)):
        corr = BarcodeCorrector(wl, metric, dist)
        for s in cfg.samples[:2]:
            t0 = time.perf_counter()
            r = process_sample(s, cfg.structure, corr, "directional", sim_truth_key)
            acc = correction_accuracy(r.raw_truth, corr, wl)
            rows.append({"metric": metric if dist else "none", "max_distance": dist, "sample": s.name,
                         "seconds": time.perf_counter() - t0, **acc})
        print(f"A {metric} d={dist}: erroneous reads correct {np.mean([x['erroneous_correct'] for x in rows[-2:]]):.3f}")
    df = pd.DataFrame(rows)
    df.to_csv(RES / "benchmark_correction.csv", index=False)
    return df


def _score(out, lib, count_df, control_noise=True):
    pairs = out["summary"]["pairs"]
    v = lib.set_index("barcode")["variant"]
    vc = count_df.groupby(v.reindex(count_df.index).values).sum()
    ctrl = lib.groupby("variant")["control"].any()
    tab, _ = enrichment(vc, pairs, ctrl, EnrichmentConfig(control_noise=control_noise))
    return hit_metrics(tab, lib.groupby("variant")["true_lfc"].first())


def part_b(seeds=(1, 2, 3, 4, 5)):
    rows, mol_rows = [], []
    for seed in seeds:
        d = WORK / f"b_seed{seed}"
        sim = simulate_screen(d, SimConfig(seed=seed))
        cfg = load_config(d / "config.yaml")
        out = run(cfg, write=False, log=quiet)
        lib = out["library"]
        for label, counts, cn in (("molecules_directional", out["molecules"], True),
                                  ("molecules_directional_no_s0", out["molecules"], False),
                                  ("reads", out["reads"], True)):
            rows.append({"seed": seed, "scoring": label, **_score(out, lib, counts, cn)})
        uniq = {}
        for r in out["results"]:
            uniq[r.name] = dedup_barcodes(r.assigned, "unique")[0]
        uniq = pd.DataFrame(uniq).reindex(out["molecules"].index).fillna(0)
        rows.append({"seed": seed, "scoring": "molecules_unique", **_score(out, lib, uniq, True)})
        for label, est in (("reads", out["reads"]), ("unique", uniq), ("directional", out["molecules"])):
            for samp, v in molecule_count_error(est, sim["truth"]).items():
                mol_rows.append({"seed": seed, "method": label, "sample": samp, **v})
        print(f"B seed {seed}: " + ", ".join(f"{r['scoring']} P={r['precision']:.2f} R={r['recall']:.2f}"
                                             for r in rows[-4:]))
    df, mdf = pd.DataFrame(rows), pd.DataFrame(mol_rows)
    df.to_csv(RES / "benchmark_hits.csv", index=False)
    mdf.to_csv(RES / "benchmark_molecule_counts.csv", index=False)
    return df, mdf


def part_c(depths=(15_000, 30_000, 60_000, 120_000, 240_000), seed=21):
    rows = []
    for m in depths:
        d = WORK / f"c_{m}"
        simulate_screen(d, SimConfig(seed=seed, molecules_pre=m, molecules_post=m))
        cfg = load_config(d / "config.yaml")
        out = run(cfg, write=False, log=quiet)
        lib = out["library"]
        h = hit_metrics(out["variant_enrichment"], lib.groupby("variant")["true_lfc"].first())
        s = out["summary"]
        rows.append({"molecules_per_sample": m, "molecules_per_barcode": m / len(lib),
                     "n_low_coverage": s["n_low_coverage"],
                     "rep_pearson": s["replicate_correlation"][0]["pearson"], **h})
        print(f"C {m}: precision {h['precision']:.3f} recall {h['recall']:.3f} low-cov {s['n_low_coverage']}")
    df = pd.DataFrame(rows)
    df.to_csv(RES / "benchmark_depth.csv", index=False)
    return df


def part_d():
    from dataclasses import replace

    d = WORK / "seed7"
    sim = simulate_screen(d, SimConfig(seed=7))
    cfg = load_config(d / "config.yaml")
    lib = pd.read_csv(d / "library.csv")
    corr = BarcodeCorrector(lib["barcode"].tolist(), cfg.metric, cfg.max_distance)
    rows = []
    relaxed = replace(cfg.structure, quality=replace(cfg.structure.quality, min_mean_quality=0, min_region_quality=0))
    for label, st in (("default QC", cfg.structure), ("no quality filter", relaxed)):
        for s in cfg.samples[:2]:
            r = process_sample(s, st, corr, "directional")
            for method in ("unique", "directional"):
                est = pd.Series(dedup_barcodes(r.assigned, method)[0]).reindex(lib["barcode"]).fillna(0)
                e = molecule_count_error(est.to_frame(s.name), sim["truth"])[s.name]
                rows.append({"qc": label, "method": method, "sample": s.name, **e})
    df = pd.DataFrame(rows)
    df.to_csv(RES / "benchmark_umi_errors.csv", index=False)
    print(df.groupby(["qc", "method"])[["median_abs_rel_error", "total_ratio"]].mean())
    return df


def summarize(a, b, mdf, c, d):
    lines = ["# Benchmark summary (simulated data)", ""]
    g = a.groupby(["metric", "max_distance"])[["erroneous_correct", "erroneous_wrong", "erroneous_unassigned",
                                               "erroneous_ambiguous", "all_correct", "all_wrong",
                                               "seconds"]].mean()
    lines += ["## A. Error correction (mean of pre_rep1, post_rep1; seed 7)", g.to_string(), ""]
    gb = b.groupby("scoring")[["precision", "recall", "fp", "null_p_below_0.05", "effect_rmse"]].agg(["mean", "min", "max"])
    lines += ["## B. Hit calling, 5 seeds", gb.to_string(), ""]
    gm = mdf.groupby("method")[["median_abs_rel_error", "total_ratio"]].agg(["mean", "max"])
    lines += ["## B. Molecule counts vs truth (20 samples)", gm.to_string(), ""]
    lines += ["## C. Depth sweep (seed 21)", c.to_string(index=False), ""]
    gd = d.groupby(["qc", "method"])[["median_abs_rel_error", "total_ratio"]].mean()
    lines += ["## D. UMI errors (mean of pre_rep1, post_rep1; seed 7)", gd.to_string(), ""]
    txt = "\n".join(lines)
    (RES / "benchmark_summary.txt").write_text(txt)
    print(txt)


if __name__ == "__main__":
    t0 = time.perf_counter()
    RES.mkdir(exist_ok=True)
    a = part_a()
    b, mdf = part_b()
    c = part_c()
    d = part_d()
    summarize(a, b, mdf, c, d)
    print(f"done in {time.perf_counter() - t0:.0f} s")
    sys.exit(0)

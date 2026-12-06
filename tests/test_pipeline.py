import json

import numpy as np
import pandas as pd
import yaml

from bcscreen.__main__ import main
from bcscreen.correct import BarcodeCorrector
from bcscreen.evaluate import correction_accuracy, hit_metrics, molecule_count_error, sim_truth_key
from bcscreen.pipeline import load_config, replicate_pairs, run


def test_simulator_outputs(small_sim):
    d = small_sim["dir"]
    lib = pd.read_csv(d / "library.csv")
    assert len(lib) == 450 and lib["barcode"].is_unique
    assert (lib.loc[lib["control"], "true_lfc"] == 0).all()
    assert (d / "pre_rep1_R1.fastq.gz").exists() and (d / "config.yaml").exists()


def test_end_to_end_recovers_truth(small_sim, tmp_path):
    cfg = load_config(small_sim["dir"] / "config.yaml")
    cfg.output = tmp_path / "out"
    out = run(cfg, truth_fn=sim_truth_key, log=lambda *a: None)
    lib = out["library"]
    wl = lib["barcode"].tolist()

    # error correction: almost every read is assigned to its true barcode, very few to a wrong one
    corr = BarcodeCorrector(wl, cfg.metric, cfg.max_distance)
    acc = correction_accuracy(out["results"][0].raw_truth, corr, wl)
    assert acc["clean_correct"] > 0.999
    assert acc["erroneous_correct"] > 0.8
    assert acc["all_wrong"] < 0.001

    # UMI dedup: directional molecule counts are close to the true number of sequenced molecules
    err = molecule_count_error(out["molecules"], small_sim["truth"])
    assert all(v["median_abs_rel_error"] < 0.05 for v in err.values())

    # hits at variant level
    true = lib.groupby("variant")["true_lfc"].first()
    m = hit_metrics(out["variant_enrichment"], true)
    assert m["precision"] >= 0.9 and m["recall"] >= 0.7

    # planted PCR jackpots are found, with few false flags
    planted = set(zip(small_sim["jackpots"]["sample"], small_sim["jackpots"]["barcode"]))
    flagged = set(zip(out["jackpots"]["sample"], out["jackpots"]["barcode"]))
    assert len(planted & flagged) >= 0.8 * len(planted)
    assert len(flagged - planted) <= 2
    for f in ("counts_molecules.csv", "enrichment_variants.csv", "report.html", "summary.json",
              "figures/volcano.png", "figures/truth.png"):
        assert (cfg.output / f).exists(), f
    s = json.loads((cfg.output / "summary.json").read_text())
    assert s["pairs"] == [["pre_rep1", "post_rep1"], ["pre_rep2", "post_rep2"]]
    html = (cfg.output / "report.html").read_text()
    assert html.count("data:image/png;base64") >= 6


def test_reads_vs_molecules_jackpot_effect(small_sim, tmp_path):
    """Scoring raw read counts lets jackpots inflate enrichment; molecule counts do not."""
    cfg = load_config(small_sim["dir"] / "config.yaml")
    cfg.output = tmp_path / "o"
    cfg.level = "barcode"
    out = run(cfg, write=False, log=lambda *a: None)
    jp = out["jackpots"]
    post_jp = jp[jp["sample"].str.startswith("post")]["barcode"]
    from bcscreen.enrich import enrichment
    pairs = out["summary"]["pairs"]
    ctrl = out["library"].set_index("barcode")["control"]
    t_reads, _ = enrichment(out["reads"], pairs, ctrl)
    t_mols = out["barcode_enrichment"]
    assert (t_reads.loc[post_jp, "lfc"] - t_mols.loc[post_jp, "lfc"]).median() > 0.5


def test_single_end_without_umi(tmp_path):
    from bcscreen.fastq import Read, write_fastq
    wl = ["ACGTACGTAC", "TTGGCCAATT", "GATCGATCGA", "CCCCAAAAGG"]
    pd.DataFrame({"barcode": wl, "control": [True, True, False, False]}).to_csv(tmp_path / "lib.csv", index=False)
    rng = np.random.default_rng(0)
    for name, w in (("pre", [100, 100, 100, 100]), ("post", [100, 100, 400, 25])):
        reads = []
        for bc, n in zip(wl, w):
            for k in range(n):
                s = "TT" + bc + "GGGG"
                if k % 10 == 0:  # one substitution
                    i = 2 + int(rng.integers(0, 10))
                    s = s[:i] + ("A" if s[i] != "A" else "C") + s[i + 1:]
                reads.append(Read(f"{name}{bc}{k}", s, "I" * len(s)))
        write_fastq(tmp_path / f"{name}.fq.gz", reads)
    cfg = {"library": "lib.csv",
           "samples": [{"name": "pre", "condition": "pre", "r1": "pre.fq.gz"},
                       {"name": "post", "condition": "post", "r1": "post.fq.gz"}],
           "read_structure": {"barcode": {"mode": "fixed", "start": 2, "length": 10}},
           "correction": {"metric": "hamming", "max_distance": 1},
           "enrichment": {"min_input_count": 5}, "output": "out"}
    (tmp_path / "c.yaml").write_text(yaml.safe_dump(cfg))
    assert main(["run", str(tmp_path / "c.yaml"), "--no-report"]) == 0
    reads = pd.read_csv(tmp_path / "out" / "counts_reads.csv", index_col=0)
    assert reads["post"].tolist() == [100, 100, 400, 25]
    e = pd.read_csv(tmp_path / "out" / "enrichment_barcodes.csv", index_col=0)
    assert e.loc["GATCGATCGA", "lfc"] > 1.9 and e.loc["CCCCAAAAGG", "lfc"] < -1.9
    # no UMIs: no jackpot calls and no molecule table
    assert len(pd.read_csv(tmp_path / "out" / "jackpots.csv")) == 0
    assert not (tmp_path / "out" / "counts_molecules.csv").exists()


def test_replicate_pairs():
    from bcscreen.pipeline import Sample
    s = [Sample("i", "pre", 1, None), Sample("a", "post", 1, None), Sample("b", "post", 2, None)]
    assert replicate_pairs(s, "pre", "post") == [("i", "a"), ("i", "b")]

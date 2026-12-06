"""Command line: ``python -m bcscreen run config.yaml`` or ``python -m bcscreen simulate OUTDIR``."""

from __future__ import annotations

import argparse
import sys


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="bcscreen", description="Barcode/UMI counting and enrichment for pooled screens")
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="run the pipeline from a YAML config")
    r.add_argument("config")
    r.add_argument("-o", "--output", help="output folder (overrides the config)")
    r.add_argument("--no-report", action="store_true", help="skip the HTML report")
    s = sub.add_parser("simulate", help="write a simulated screen (FASTQ, library, config) with known truth")
    s.add_argument("outdir")
    s.add_argument("--seed", type=int, default=7)
    s.add_argument("--variants", type=int, default=600)
    s.add_argument("--molecules", type=int, default=120_000, help="molecules per sample")
    a = ap.parse_args(argv)
    if a.cmd == "run":
        from pathlib import Path

        from .pipeline import load_config, run
        cfg = load_config(a.config)
        if a.output:
            cfg.output = Path(a.output)
        out = run(cfg, report=not a.no_report)
        s_ = out["summary"]
        print(f"hits: {s_['n_hits_enriched']} enriched, {s_['n_hits_depleted']} depleted; outputs in {cfg.output}")
    else:
        from .simulate import SimConfig, simulate_screen
        cfg = SimConfig(seed=a.seed, n_variants=a.variants, molecules_pre=a.molecules, molecules_post=a.molecules,
                        n_control_variants=max(10, a.variants // 10))
        sim = simulate_screen(a.outdir, cfg)
        n = sum(x["n_reads"] for x in sim["samples"])
        print(f"wrote {len(sim['samples'])} samples ({n:,} read pairs) to {a.outdir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

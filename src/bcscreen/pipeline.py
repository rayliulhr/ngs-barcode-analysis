"""End-to-end pipeline: FASTQ -> barcode/UMI extraction -> correction -> dedup -> counts -> enrichment -> QC."""

from __future__ import annotations

import json
import time
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from .correct import BarcodeCorrector, whitelist_collisions
from .enrich import EnrichmentConfig, aggregate_to_variants, enrichment
from .extract import Element, ReadStructure
from .fastq import QualityFilter, read_fastq, read_pairs
from .qc import coverage_stats, jackpots
from .umi import dedup_barcodes

STATUSES = ("exact", "corrected", "ambiguous", "unassigned")


@dataclass
class Sample:
    name: str
    condition: str
    replicate: int
    r1: Path
    r2: Path | None = None


@dataclass
class Config:
    library: Path
    samples: list[Sample]
    structure: ReadStructure
    metric: str = "hamming"
    max_distance: int = 1
    umi_method: str = "directional"
    reference: str = "pre"
    selected: str = "post"
    count_type: str = "molecules"
    level: str = "barcode"
    enrich: EnrichmentConfig = field(default_factory=EnrichmentConfig)
    output: Path = Path("results")
    jackpot_min_reads: int = 50
    jackpot_min_share: float = 0.3


def load_config(path: str | Path) -> Config:
    path = Path(path)
    with open(path) as fh:
        raw = yaml.safe_load(fh)
    base = path.parent

    def p(x):
        if x is None:
            return None
        x = Path(x)
        return x if x.is_absolute() else base / x

    rs = raw["read_structure"]
    structure = ReadStructure(
        barcode=Element(**rs["barcode"]),
        umi=Element(**rs["umi"]) if rs.get("umi") else None,
        quality=QualityFilter(**raw.get("quality", {})),
    )
    samples = [Sample(s["name"], s["condition"], int(s.get("replicate", 1)), p(s["r1"]), p(s.get("r2")))
               for s in raw["samples"]]
    corr = raw.get("correction", {})
    en = dict(raw.get("enrichment", {}))
    ecfg = EnrichmentConfig(**{k: en.pop(k) for k in list(en) if k in EnrichmentConfig.__dataclass_fields__})
    umi_method = raw.get("umi", {}).get("method", "directional") if structure.umi else "none"
    cfg = Config(
        library=p(raw["library"]), samples=samples, structure=structure,
        metric=corr.get("metric", "hamming"), max_distance=int(corr.get("max_distance", 1)),
        umi_method=umi_method, reference=en.get("reference", "pre"), selected=en.get("selected", "post"),
        count_type=en.get("count_type", "molecules") if structure.umi else "reads",
        level=en.get("level", "barcode"), enrich=ecfg, output=p(raw.get("output", "results")),
    )
    qc = raw.get("qc", {})
    cfg.jackpot_min_reads = int(qc.get("jackpot_min_reads", cfg.jackpot_min_reads))
    cfg.jackpot_min_share = float(qc.get("jackpot_min_share", cfg.jackpot_min_share))
    return cfg


def load_library(path: str | Path) -> pd.DataFrame:
    lib = pd.read_csv(path)
    if "barcode" not in lib.columns:
        raise ValueError("library file needs a 'barcode' column")
    lib["barcode"] = lib["barcode"].str.upper().str.strip()
    if lib["barcode"].duplicated().any():
        dup = lib.loc[lib["barcode"].duplicated(), "barcode"].iloc[0]
        raise ValueError(f"duplicate barcode in library: {dup}")
    if "variant" not in lib.columns:
        lib["variant"] = lib["barcode"]
    if "control" not in lib.columns:
        lib["control"] = False
    lib["control"] = lib["control"].astype(str).str.lower().isin(["true", "1", "yes", "y"])
    return lib


@dataclass
class SampleResult:
    name: str
    n_reads: int
    failures: Counter
    status_reads: Counter
    status_unique: Counter
    molecules: dict
    reads: dict
    top_molecule_reads: dict
    raw_truth: Counter | None = None   # (raw barcode, truth key) -> reads, only when truth_fn is given
    seconds: float = 0.0
    assigned: Counter | None = None    # (whitelist barcode, UMI) -> reads


def process_sample(sample: Sample, structure: ReadStructure, corrector: BarcodeCorrector,
                   umi_method: str = "directional", truth_fn=None) -> SampleResult:
    t0 = time.perf_counter()
    if sample.r2 is not None:
        it = read_pairs(sample.r1, sample.r2)
    else:
        it = ((r, None) for r in read_fastq(sample.r1))
    failures: Counter = Counter()
    raw: Counter = Counter()
    raw_truth: Counter | None = Counter() if truth_fn else None
    n = 0
    for r1, r2 in it:
        n += 1
        bc, umi, why = structure.extract(r1, r2)
        if why:
            failures[why] += 1
            continue
        raw[(bc, umi)] += 1
        if raw_truth is not None:
            raw_truth[(bc, truth_fn(r1.name))] += 1
    status_reads: Counter = Counter()
    status_unique: Counter = Counter()
    assigned: Counter = Counter()
    for (bc, umi), c in raw.items():
        m = corrector.match(bc)
        status_reads[m.status] += c
        if m.barcode is not None:
            assigned[(m.barcode, umi)] += c
    for bc in {b for b, _ in raw}:
        status_unique[corrector.match(bc).status] += 1
    mol, reads, top = dedup_barcodes(assigned, umi_method if structure.umi else "none")
    return SampleResult(sample.name, n, failures, status_reads, status_unique, mol, reads, top, raw_truth,
                        time.perf_counter() - t0, assigned)


def replicate_pairs(samples: list[Sample], reference: str, selected: str) -> list[tuple[str, str]]:
    pre = {s.replicate: s.name for s in samples if s.condition == reference}
    post = {s.replicate: s.name for s in samples if s.condition == selected}
    if not pre or not post:
        raise ValueError(f"need samples with condition '{reference}' and '{selected}'")
    if len(pre) == 1:
        only = next(iter(pre.values()))
        return [(only, post[r]) for r in sorted(post)]
    missing = sorted(set(post) - set(pre))
    if missing:
        raise ValueError(f"no '{reference}' sample for replicate(s) {missing}")
    return [(pre[r], post[r]) for r in sorted(post)]


def run(cfg: Config, write: bool = True, report: bool = True, truth_fn=None, log=print) -> dict:
    lib = load_library(cfg.library)
    wl = lib["barcode"].tolist()
    corrector = BarcodeCorrector(wl, metric=cfg.metric, max_distance=cfg.max_distance)
    results: list[SampleResult] = []
    for s in cfg.samples:
        r = process_sample(s, cfg.structure, corrector, cfg.umi_method, truth_fn)
        log(f"{s.name}: {r.n_reads:,} reads, {sum(r.status_reads.values()):,} with barcode, "
            f"{r.status_reads['exact'] + r.status_reads['corrected']:,} assigned ({r.seconds:.1f} s)")
        results.append(r)
    names = [r.name for r in results]
    reads = pd.DataFrame({r.name: pd.Series(r.reads, dtype=float) for r in results}).reindex(wl).fillna(0)
    mols = pd.DataFrame({r.name: pd.Series(r.molecules, dtype=float) for r in results}).reindex(wl).fillna(0)
    reads, mols = reads[names].astype(int), mols[names].astype(int)
    reads.index.name = mols.index.name = "barcode"

    # assignment / read-structure summary
    rows = []
    for r in results:
        row = {"sample": r.name, "reads": r.n_reads}
        row.update({f"fail_{k}": v for k, v in sorted(r.failures.items())})
        with_bc = sum(r.status_reads.values())
        row["with_barcode"] = with_bc
        for st in STATUSES:
            row[f"reads_{st}"] = r.status_reads[st]
            row[f"frac_{st}"] = r.status_reads[st] / with_bc if with_bc else np.nan
        for st in STATUSES:
            row[f"unique_{st}"] = r.status_unique[st]
        row["molecules"] = int(mols[r.name].sum())
        row["reads_per_molecule"] = reads[r.name].sum() / max(mols[r.name].sum(), 1)
        rows.append(row)
    assignment = pd.DataFrame(rows).fillna(0)

    counts = mols if cfg.count_type == "molecules" else reads
    cov = pd.DataFrame([{"sample": c, "count_type": cfg.count_type, **coverage_stats(counts[c])} for c in names])
    jp = []
    # jackpots need UMIs: without them a barcode's reads cannot be split into molecules
    for r in (results if cfg.structure.umi is not None else []):
        j = jackpots(pd.Series(r.reads), pd.Series(r.top_molecule_reads), pd.Series(r.molecules),
                     cfg.jackpot_min_reads, cfg.jackpot_min_share)
        j.insert(0, "sample", r.name)
        jp.append(j.rename_axis("barcode").reset_index())
    jp = pd.concat(jp, ignore_index=True) if jp else pd.DataFrame(
        columns=["sample", "barcode", "reads", "molecules", "top_molecule_reads", "top_share", "reads_per_molecule"])
    coll = pd.DataFrame(whitelist_collisions(wl, cfg.metric, cfg.max_distance),
                        columns=["barcode_a", "barcode_b", "distance"])

    pairs = replicate_pairs(cfg.samples, cfg.reference, cfg.selected)
    bc_controls = pd.Series(lib["control"].to_numpy(), index=lib["barcode"])
    bc_enrich, bc_info = enrichment(counts, pairs, bc_controls, cfg.enrich)
    bc_enrich.insert(0, "variant", lib.set_index("barcode")["variant"].reindex(bc_enrich.index))
    var_enrich, var_info = None, None
    if cfg.level == "variant":
        vcounts = aggregate_to_variants(counts, lib.set_index("barcode")["variant"])
        vctrl = lib.groupby("variant")["control"].any()
        var_enrich, var_info = enrichment(vcounts, pairs, vctrl, cfg.enrich)
        var_enrich["n_barcodes"] = lib.groupby("variant").size().reindex(var_enrich.index)
        var_enrich.index.name = "variant"
    main, main_info = (var_enrich, var_info) if var_enrich is not None else (bc_enrich, bc_info)
    summary = {
        "n_library_barcodes": len(wl), "n_variants": int(lib["variant"].nunique()),
        "count_type": cfg.count_type, "level": cfg.level, "metric": cfg.metric,
        "max_distance": cfg.max_distance, "umi_method": cfg.umi_method, "pairs": pairs,
        "s0": main_info["s0"], "replicate_correlation": main_info["replicate_correlation"],
        "n_scored": int((~main["low_coverage"]).sum()), "n_low_coverage": int(main["low_coverage"].sum()),
        "n_hits_enriched": int((main["direction"] == "enriched").sum()),
        "n_hits_depleted": int((main["direction"] == "depleted").sum()),
        "whitelist_collisions": len(coll), "jackpot_barcodes": len(jp),
    }
    out = {"library": lib, "reads": reads, "molecules": mols, "assignment": assignment, "coverage": cov,
           "jackpots": jp, "collisions": coll, "barcode_enrichment": bc_enrich, "variant_enrichment": var_enrich,
           "summary": summary, "results": results, "config": cfg}
    if write:
        o = Path(cfg.output)
        o.mkdir(parents=True, exist_ok=True)
        reads.to_csv(o / "counts_reads.csv")
        if cfg.structure.umi is not None:
            mols.to_csv(o / "counts_molecules.csv")
        assignment.to_csv(o / "assignment_qc.csv", index=False)
        cov.to_csv(o / "coverage_qc.csv", index=False)
        jp.to_csv(o / "jackpots.csv", index=False)
        coll.to_csv(o / "whitelist_collisions.csv", index=False)
        bc_enrich.to_csv(o / "enrichment_barcodes.csv")
        if var_enrich is not None:
            var_enrich.to_csv(o / "enrichment_variants.csv")
        with open(o / "summary.json", "w") as fh:
            json.dump(summary, fh, indent=2)
        if report:
            from .report import write_report
            write_report(out, o / "report.html", o / "figures")
    return out

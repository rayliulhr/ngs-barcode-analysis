"""Simulate a barcoded pooled selection with known ground truth.

What is simulated (all of it SYNTHETIC):

* A library of variants, each tagged by several random DNA barcodes; some variants are controls (synonymous /
  wild-type, true log2 effect 0), a fraction are enriched or depleted by a known log2 effect.
* Uneven (log-normal) library abundance, so coverage and skew QC have something to measure.
* Pre- and post-selection samples per replicate. Post-selection frequency = abundance x 2^true_lfc x replicate
  noise. Molecules are drawn multinomially and each gets a random UMI.
* PCR: reads per molecule are negative-binomial; a few molecules per sample are planted PCR jackpots.
* Sequencing (paired-end): R1 carries a 0-3 nt stagger, a left flank, the barcode and a right flank; R2 starts
  with the UMI. Per-base Phred qualities fall along the read and a share of reads are low quality; substitution
  errors follow the qualities; barcode indels occur at a set rate; a share of R1 reads have no construct at all
  (read-structure failures).

Read names carry the truth (``<sample>:<n>:bc<index>:<true UMI>``) so tests can measure error-correction accuracy.
"""

from __future__ import annotations

import gzip
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

BASES = np.frombuffer(b"ACGT", dtype=np.uint8)
LEFT_FLANK = "GACTACGTAGCA"
RIGHT_FLANK = "TCGAGCTAGGCT"
R2_CONSTANT = "GATCAGTCAGCTTGCAGTCCATGC"


@dataclass
class SimConfig:
    n_variants: int = 600
    barcodes_per_variant: int = 3
    n_control_variants: int = 60
    frac_enriched: float = 0.05
    frac_depleted: float = 0.05
    lfc_range: tuple[float, float] = (1.0, 3.0)
    barcode_length: int = 18
    umi_length: int = 10
    min_barcode_distance: int = 3       # rejection-sample barcodes closer than this (Hamming)
    abundance_sd: float = 0.6           # log-normal sigma of library abundance
    replicate_noise_sd: float = 0.15    # log2 SD of per-replicate, per-barcode selection noise
    n_replicates: int = 2
    molecules_pre: int = 120_000
    molecules_post: int = 120_000
    reads_per_molecule: float = 2.5
    pcr_dispersion: float = 2.0         # NB shape; smaller = more uneven amplification
    jackpots_per_sample: int = 5
    jackpot_reads: int = 300
    r1_length: int = 60
    r2_length: int = 30
    low_quality_read_frac: float = 0.04
    indel_rate: float = 0.0005          # per barcode base, per read
    structure_failure_frac: float = 0.02
    seed: int = 7
    samples: list = field(default_factory=list)


class _CloseIndex:
    """Incremental pigeonhole index for rejection sampling of barcodes (Hamming)."""

    def reset(self, radius: int):
        self.radius = radius
        self.items: list[str] = []
        self.index: dict = {}

    def _keys(self, s):
        L, k = len(s), self.radius + 1
        b = [round(i * L / k) for i in range(k + 1)]
        return [(j, s[b[j]:b[j + 1]]) for j in range(k)]

    def add(self, s):
        i = len(self.items)
        self.items.append(s)
        for key in self._keys(s):
            self.index.setdefault(key, []).append(i)

    def has_close(self, s):
        for key in self._keys(s):
            for i in self.index.get(key, ()):
                if sum(a != b for a, b in zip(s, self.items[i])) <= self.radius:
                    return True
        return False


def random_barcodes(n: int, length: int, min_distance: int, rng) -> list[str]:
    """Random barcodes; any closer than ``min_distance`` (Hamming) to an accepted one are rejected."""
    idx = _CloseIndex()
    idx.reset(max(min_distance - 1, 0))
    out: list[str] = []
    seen = set()
    while len(out) < n:
        for row in rng.integers(0, 4, size=(2 * (n - len(out)) + 10, length)):
            s = BASES[row].tobytes().decode()
            if s in seen or (min_distance > 1 and idx.has_close(s)):
                continue
            seen.add(s)
            idx.add(s)
            out.append(s)
            if len(out) == n:
                break
    return out


def make_library(cfg: SimConfig, rng) -> pd.DataFrame:
    nb = cfg.n_variants * cfg.barcodes_per_variant
    bcs = random_barcodes(nb, cfg.barcode_length, cfg.min_barcode_distance, rng)
    variants = [f"V{i:04d}" for i in range(cfg.n_variants)]
    lfc = np.zeros(cfg.n_variants)
    control = np.zeros(cfg.n_variants, dtype=bool)
    control[: cfg.n_control_variants] = True
    others = np.arange(cfg.n_control_variants, cfg.n_variants)
    rng.shuffle(others)
    n_up = int(round(cfg.frac_enriched * cfg.n_variants))
    n_dn = int(round(cfg.frac_depleted * cfg.n_variants))
    lo, hi = cfg.lfc_range
    lfc[others[:n_up]] = rng.uniform(lo, hi, n_up)
    lfc[others[n_up:n_up + n_dn]] = -rng.uniform(lo, hi, n_dn)
    lib = pd.DataFrame({
        "barcode": bcs,
        "variant": np.repeat(variants, cfg.barcodes_per_variant),
        "control": np.repeat(control, cfg.barcodes_per_variant),
        "true_lfc": np.repeat(lfc, cfg.barcodes_per_variant),
    })
    lib["abundance"] = rng.lognormal(0.0, cfg.abundance_sd, nb)
    return lib


def _qualities(n, length, low_frac, rng):
    pos = np.arange(length)
    base = 37 - 8 * (pos / max(length - 1, 1)) ** 2
    q = base[None, :] + rng.normal(0, 2.5, size=(n, length))
    bad = rng.random(n) < low_frac
    q[bad] -= rng.uniform(15, 25, size=(bad.sum(), 1))
    return np.clip(np.rint(q), 2, 41).astype(np.int16)


def _apply_errors(seqs: np.ndarray, q: np.ndarray, rng) -> np.ndarray:
    p = 10.0 ** (-q / 10.0)
    err = rng.random(q.shape) < p
    shift = rng.integers(1, 4, size=q.shape).astype(np.uint8)
    idx = np.searchsorted(BASES, seqs)  # 0..3
    new = BASES[(idx + shift) % 4]
    return np.where(err, new, seqs)


def _to_matrix(strings: list[str], length: int) -> np.ndarray:
    buf = "".join(s[:length].ljust(length, "A") for s in strings).encode()
    return np.frombuffer(buf, dtype=np.uint8).reshape(len(strings), length).copy()


def simulate_sample(lib: pd.DataFrame, freq: np.ndarray, n_molecules: int, cfg: SimConfig, rng, name: str):
    """Return (read names, (R1 seqs, quals), (R2 seqs, quals), true molecules per barcode, jackpot barcodes)."""
    nb = len(lib)
    mol_bc = rng.choice(nb, size=n_molecules, p=freq / freq.sum())
    umis = rng.integers(0, 4, size=(n_molecules, cfg.umi_length))
    umi_str = [BASES[u].tobytes().decode() for u in umis]
    # PCR: negative-binomial reads per molecule (mean reads_per_molecule)
    r = cfg.pcr_dispersion
    p = r / (r + cfg.reads_per_molecule)
    reads_per = rng.negative_binomial(r, p, size=n_molecules)
    jp = np.array([], dtype=int)
    if cfg.jackpots_per_sample:
        jp = rng.choice(n_molecules, size=cfg.jackpots_per_sample, replace=False)
        reads_per[jp] = cfg.jackpot_reads
    observed = reads_per > 0
    true_mol = np.bincount(mol_bc[observed], minlength=nb)
    read_mol = np.repeat(np.arange(n_molecules), reads_per)
    rng.shuffle(read_mol)
    n = read_mol.size
    bcs = lib["barcode"].to_numpy()
    stagger = rng.integers(0, 4, size=n)
    fail = rng.random(n) < cfg.structure_failure_frac
    indel = rng.random(n) < cfg.indel_rate * cfg.barcode_length
    r1, names = [], []
    for k in range(n):
        m = read_mol[k]
        bi = mol_bc[m]
        names.append(f"{name}:{k}:bc{bi}:{umi_str[m]}")
        if fail[k]:
            r1.append(BASES[rng.integers(0, 4, cfg.r1_length)].tobytes().decode())
            continue
        bc = bcs[bi]
        if indel[k]:
            pos = int(rng.integers(1, len(bc) - 1))
            if rng.random() < 0.5:
                bc = bc[:pos] + bc[pos + 1:]
            else:
                bc = bc[:pos] + "ACGT"[int(rng.integers(0, 4))] + bc[pos:]
        tail = BASES[rng.integers(0, 4, 24)].tobytes().decode()
        r1.append("ACGT"[: stagger[k]] + LEFT_FLANK + bc + RIGHT_FLANK + tail)
    s1 = _to_matrix(r1, cfg.r1_length)
    s2 = _to_matrix([umi_str[m] + R2_CONSTANT for m in read_mol], cfg.r2_length)
    q1 = _qualities(n, cfg.r1_length, cfg.low_quality_read_frac, rng)
    q2 = _qualities(n, cfg.r2_length, cfg.low_quality_read_frac, rng)
    s1, s2 = _apply_errors(s1, q1, rng), _apply_errors(s2, q2, rng)
    qs1 = (q1 + 33).astype(np.uint8)
    qs2 = (q2 + 33).astype(np.uint8)
    return names, (s1, qs1), (s2, qs2), true_mol, bcs[mol_bc[jp]].tolist()


def _write(path, names, seqs, quals, suffix):
    with gzip.open(path, "wb", compresslevel=1) as fh:
        L = seqs.shape[1]
        sb, qb = seqs.tobytes(), quals.tobytes()
        parts = []
        for i, nm in enumerate(names):
            parts.append(b"@" + nm.encode() + suffix + b"\n" + sb[i * L:(i + 1) * L] + b"\n+\n"
                         + qb[i * L:(i + 1) * L] + b"\n")
        fh.write(b"".join(parts))


def simulate_screen(outdir: str | Path, cfg: SimConfig | None = None) -> dict:
    """Write library.csv, truth_molecules.csv, paired FASTQ.gz per sample and config.yaml to ``outdir``."""
    import yaml

    cfg = cfg or SimConfig()
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(cfg.seed)
    lib = make_library(cfg, rng)
    lib[["barcode", "variant", "control", "true_lfc"]].to_csv(outdir / "library.csv", index=False)
    truth = pd.DataFrame(index=lib["barcode"])
    samples, planted = [], []
    ab = lib["abundance"].to_numpy()
    eff = 2.0 ** lib["true_lfc"].to_numpy()
    for rep in range(1, cfg.n_replicates + 1):
        for cond, nmol in (("pre", cfg.molecules_pre), ("post", cfg.molecules_post)):
            name = f"{cond}_rep{rep}"
            noise = 2.0 ** rng.normal(0, cfg.replicate_noise_sd, len(lib))
            freq = ab * noise * (eff if cond == "post" else 1.0)
            names, (s1, q1), (s2, q2), true_mol, jp_bcs = simulate_sample(lib, freq, nmol, cfg, rng, name)
            planted += [{"sample": name, "barcode": b} for b in jp_bcs]
            p1, p2 = outdir / f"{name}_R1.fastq.gz", outdir / f"{name}_R2.fastq.gz"
            _write(p1, names, s1, q1, b" 1:N:0")
            _write(p2, names, s2, q2, b" 2:N:0")
            truth[name] = true_mol
            samples.append({"name": name, "condition": cond, "replicate": rep,
                            "r1": p1.name, "r2": p2.name, "n_reads": len(names)})
    truth.to_csv(outdir / "truth_molecules.csv")
    planted = pd.DataFrame(planted, columns=["sample", "barcode"])
    planted.to_csv(outdir / "truth_jackpots.csv", index=False)
    config = {
        "library": "library.csv",
        "samples": [{k: s[k] for k in ("name", "condition", "replicate", "r1", "r2")} for s in samples],
        "read_structure": {
            "barcode": {"read": "R1", "mode": "flank", "left_flank": LEFT_FLANK, "right_flank": RIGHT_FLANK,
                        "length": cfg.barcode_length, "flank_mismatches": 1},
            "umi": {"read": "R2", "mode": "fixed", "start": 0, "length": cfg.umi_length},
        },
        "quality": {"min_mean_quality": 20, "min_region_quality": 10, "max_n": 0},
        "correction": {"metric": "levenshtein", "max_distance": 1},
        "umi": {"method": "directional"},
        "enrichment": {"reference": "pre", "selected": "post", "count_type": "molecules",
                       "level": "variant", "pseudocount": 0.5, "min_input_count": 10, "fdr": 0.05,
                       "min_abs_lfc": 1.0},
        "output": "results",
    }
    with open(outdir / "config.yaml", "w") as fh:
        yaml.safe_dump(config, fh, sort_keys=False)
    return {"library": lib, "truth": truth, "samples": samples, "config": config, "jackpots": planted}


__all__ = ["SimConfig", "simulate_screen", "make_library", "random_barcodes"]

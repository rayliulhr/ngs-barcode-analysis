# NGS Barcode Analysis for Pooled Screens

[![tests](https://github.com/rayliulhr/ngs-barcode-analysis/actions/workflows/tests.yml/badge.svg)](https://github.com/rayliulhr/ngs-barcode-analysis/actions/workflows/tests.yml)

**[Try the interactive demo on Hugging Face](https://huggingface.co/spaces/rayliulhr/omics-counts?project=ngs-barcode-analysis).** Add copies of one molecule and compare its share of reads with its share of unique labels. [Project on my website](https://hongruiliu.org/code.html#barcodes)

`bcscreen` is a small, tested Python package and command-line tool for the counting side of pooled NGS screens with DNA-barcoded libraries, such as variant libraries, deep mutational scans or barcoded protein libraries. It turns FASTQ files into barcode and UMI counts, corrects sequencing errors against the library design, removes PCR duplicates, scores enrichment between pre- and post-selection samples, and writes QC tables and an HTML report.

> **Data:** the validation uses **synthetic** reads from the simulator in `bcscreen.simulate`, which knows the true barcode, UMI, molecule count and effect behind every read. One public data set (the Enrich2 example subset of a BRCA1 deep mutational scan, CC-BY-SA-4.0) is also analysed; it is downloaded by a script and not redistributed (see [Public data check](#public-data-check-brca1-deep-mutational-scan)). No laboratory data of the author are used. Simulated numbers show how the software behaves on simulated screens, not results of a real selection.
>
> **AI assistance:** the code was written with AI assistance (Claude). It is checked by 36 pytest tests, including a brute-force reference for the error-correction index and end-to-end recovery of simulated ground truth, and by the benchmark below.

![recovery of simulated effects](docs/example_truth.png)

## Why

In a pooled screen the readout is a table of counts. How well that table is built (barcode extraction, error correction, PCR-duplicate removal, coverage checks) decides what the enrichment scores can say. This repository builds that step from the FASTQ up, tests each part against a known answer, and shows where it fails.

## What it does

| Step | Method (module) |
|---|---|
| Read | Streaming FASTQ, FASTQ.gz or FASTQ.bz2, single- or paired-end, gzip detected from the file. Paired files are checked for read-name sync. Reads fail if mean Phred < 20, or if the barcode or UMI holds an N or a base below Q10 (all settable) (`fastq`) |
| Extract | Read structure from YAML. Each element (barcode, UMI) sits on R1 or R2 and is placed either at a fixed offset or between constant flanking sequences, which are found with up to one mismatch. With both flanks, insertions and deletions in the barcode are kept as a length change so they can be corrected. Reasons for failure are counted (`extract`) |
| Correct | Map to the library whitelist by Hamming or Levenshtein distance up to a set radius. A pigeonhole index (radius + 1 exact segments, shifted by up to the radius) limits the comparisons. Each barcode is called exact, corrected, ambiguous (tie for closest) or unassigned. Whitelist pairs within twice the radius are reported as collision risks (`correct`) |
| Deduplicate | UMI deduplication per barcode: `unique`, or `directional` (a simplified version of the UMI-tools rule: UMI *a* absorbs a one-mismatch neighbour *b* if count(a) ≥ 2·count(b) − 1) (`umi`) |
| Count | Read and molecule count matrices (barcodes × samples), and variant-level sums when several barcodes tag one variant (`pipeline`) |
| Enrichment | Frequencies with a pseudocount; log2 ratio post/pre per replicate, centred on the median of control (synonymous or wild-type) elements; Poisson sampling variance plus an extra replicate-noise term estimated from the controls; inverse-variance combination of replicates; z-test, Benjamini-Hochberg FDR; low-input elements flagged and not tested; replicate Pearson and Spearman (`enrich`) |
| QC | Read fate per sample; library coverage (share of designed elements with ≥ 1, 10, 100 counts), Gini coefficient, 90/10 ratio, Lorenz curves; PCR jackpots (one UMI group holding ≥ 30 % of a barcode's ≥ 50 reads); whitelist collisions (`qc`) |
| Report | Count tables, enrichment tables, QC tables, `summary.json` and a self-contained HTML report with figures (`report`) |
| Simulate | Barcoded library with known effects, uneven abundance, replicate noise, UMIs, negative-binomial PCR with planted jackpots, quality-dependent substitutions, barcode indels, staggered reads and read-structure failures (`simulate`) |

## Quick start

```bash
pip install -e ".[test]"
pytest                               # 36 tests, about 15 s
python examples/run_example.py       # simulate 1.2 M read pairs, run the pipeline, compare with truth (~30 s)
python examples/benchmark.py         # ground-truth benchmark (~10 min)
```

Command line:

```bash
python -m bcscreen simulate data/sim              # writes FASTQ.gz, library.csv and config.yaml
python -m bcscreen run data/sim/config.yaml       # count tables, enrichment, QC, report.html
```

A config for your own data (paths are relative to the config file):

```yaml
library: library.csv          # columns: barcode, variant (optional), control (optional, true/false)
samples:
  - {name: pre_rep1,  condition: pre,  replicate: 1, r1: pre1_R1.fastq.gz,  r2: pre1_R2.fastq.gz}
  - {name: post_rep1, condition: post, replicate: 1, r1: post1_R1.fastq.gz, r2: post1_R2.fastq.gz}
read_structure:
  barcode: {read: R1, mode: flank, left_flank: GACTACGTAGCA, right_flank: TCGAGCTAGGCT, length: 18, flank_mismatches: 1}
  umi:     {read: R2, mode: fixed, start: 0, length: 10}     # leave out if there is no UMI: reads are counted
quality: {min_mean_quality: 20, min_region_quality: 10, max_n: 0}
correction: {metric: levenshtein, max_distance: 1}           # or hamming
umi: {method: directional}                                   # or unique
enrichment: {reference: pre, selected: post, level: variant, pseudocount: 0.5, min_input_count: 10,
             fdr: 0.05, min_abs_lfc: 1.0}
output: results
```

From Python:

```python
from bcscreen import load_config, run
out = run(load_config("config.yaml"))
out["variant_enrichment"].query("hit").sort_values("lfc")
```

## Example run (simulated)

`examples/run_example.py`, seed 7: 600 variants with 3 barcodes each (1,800 barcodes), 60 control variants, 30 enriched and 30 depleted variants (true log2 effect ±1 to ±3), 2 replicates, 4 samples, 1,207,804 read pairs. Output in [`results/example/`](results/example/) (open `report.html`), console log in [`results/example_stdout.txt`](results/example_stdout.txt).

- **Reads:** about 10 % of reads fail QC or have no construct (planted low-quality reads and read-structure failures). Of reads with a barcode, 98.5 % match the whitelist exactly and 1.5 % are corrected.
- **Error correction** (`pre_rep1`, Levenshtein ≤ 1): every read with an error-free barcode was assigned correctly. Of the 3,998 reads whose barcode carried a substitution or indel, 99.6 % were corrected to the true barcode, 0.4 % left unassigned and none assigned to a wrong barcode.
- **UMI deduplication:** directional molecule counts were within 2.4-2.7 % (median per barcode) of the true number of molecules that produced reads. The total is 3 % low, mostly because molecules sequenced only once or twice are lost when those reads fail QC.
- **Hits** (variant level, FDR < 0.05 and |log2| ≥ 1): 58 called, all 58 true, 0 false (precision 1.00, recall 0.97 of 60 true effects). RMSE of the estimated effect for true hits: 0.18 log2. Replicate Pearson r = 0.90 over all 600 variants (Spearman is low, 0.20, because 90 % of variants have no effect and differ only by noise).
- **Jackpots:** 18 of the 20 planted PCR jackpots were flagged, plus 1 other barcode.

| | |
|---|---|
| ![read fate](docs/example_read_fate.png) | ![reads vs molecules](docs/example_jackpots.png) |
| ![volcano](docs/example_volcano.png) | ![Lorenz](docs/example_lorenz.png) |

## Benchmark against ground truth (simulated)

All numbers come from `examples/benchmark.py` (fixed seeds; CSVs and a text summary in [`results/`](results/), see [`results/benchmark_summary.txt`](results/benchmark_summary.txt)). Simulated screens use the default design above unless stated.

**A. Error correction** (read level, `pre_rep1` and `post_rep1`, seed 7; whitelist barcodes are at least 3 substitutions apart by design):

| correction | reads with a barcode error: assigned correctly | left unassigned | assigned to a wrong barcode | all reads with a barcode: correct |
|---|---|---|---|---|
| none | 0 % | 100 % | 0 % | 98.52 % |
| Hamming ≤ 1 | 38.7 % | 61.3 % | 0 % | 99.09 % |
| Levenshtein ≤ 1 | 99.7 % | 0.3 % | 0 % | 99.995 % |
| Levenshtein ≤ 2 | 100 % | 0 % | 0 % | 100 % |

Most barcode errors that pass the quality filter in this simulation are insertions or deletions (simulated at 0.05 % per base, against quality-dependent substitutions), so Hamming distance cannot fix them; extracting the barcode between two flanks and matching by edit distance can. How large that gap is in real data depends on the sequencer's indel rate. Ambiguous reads were 0 % here because the designed barcodes are well separated. The pigeonhole index returns the same answer as a brute-force search in the tests, including ties.

**B. Hit calling across 5 simulated screens** (seeds 1-5; variant level; 60 true effects per screen, |log2| 1-3):

| counts scored | precision | recall (mean, range) | null variants with p < 0.05 | effect RMSE (log2) |
|---|---|---|---|---|
| molecules, directional UMI | 1.00 | 0.96 (0.93-0.98) | 5.7 % | 0.19 |
| same, without the control noise term | 1.00 | 0.96 (0.95-0.98) | 12.0 % | 0.19 |
| molecules, unique UMI | 1.00 | 0.96 (0.93-0.98) | 5.9 % | 0.19 |
| reads (no deduplication) | 1.00 | 0.95 (0.93-0.97) | 9.1 % | 0.25 |

- Precision is 1.00 in every run, but this is an easy case: simulated effects are either 0 or at least 1 log2 unit, and hits need |log2| ≥ 1. Real screens have a continuum of small effects.
- The control-derived noise term matters for calibration. With counting error alone, 12 % of null variants have p < 0.05 (nominal 5 %), because replicate-level noise is ignored. With the term the rate is 5.7 %.
- Scoring raw reads inflates the error: PCR amplification noise and jackpots add variance that molecule counts remove (null p < 0.05 rate 9.1 %, effect RMSE 0.25 vs 0.19 log2). At barcode level a test confirms that planted jackpots in post-selection samples raise read-based enrichment by more than 0.5 log2 (median) relative to molecule-based enrichment.
- Molecule counts against truth (20 samples): directional 2.5 % median per-barcode error, unique 2.2 %, reads 180 % (2.8 reads per molecule on average).

**C. Sequencing depth** (seed 21; molecules per sample):

| molecules per barcode | variants with too little input (not tested) | replicate Pearson r | recall | precision |
|---|---|---|---|---|
| 8 | 84 / 600 | 0.64 | 0.72 | 1.00 |
| 17 | 4 / 600 | 0.73 | 0.90 | 1.00 |
| 33 | 0 | 0.82 | 0.98 | 1.00 |
| 67 | 0 | 0.88 | 0.97 | 1.00 |
| 133 | 0 | 0.92 | 0.98 | 1.00 |

Recall levels off at about 30 molecules per barcode (about 100 per variant) in this design. Below that, low input coverage removes variants from testing.

**D. UMI errors** (seed 7, mean of 2 samples; median per-barcode error of molecule counts against truth):

| quality filter | unique UMIs | directional |
|---|---|---|
| default (mean Q ≥ 20, UMI and barcode bases ≥ Q10) | 2.3 % (total 0.977× truth) | 2.6 % (0.970×) |
| none | 2.6 % (1.026×) | 0.0 % (0.995×) |

With the default filter almost no UMI errors get through, so directional clustering has nothing to fix and slightly undercounts (it can merge two real UMIs one mismatch apart), and filtered reads take some single-read molecules with them. Without the filter, sequencing errors in UMIs make `unique` overcount, and directional clustering removes them and keeps nearly every molecule. So directional deduplication lets a pipeline keep more reads instead of filtering hard.

## Public data check: BRCA1 deep mutational scan

`examples/fetch_enrich2_example.sh` downloads the [Enrich2 example data set](https://github.com/FowlerLab/Enrich2-Example) (about 87 MB, SHA-256 checked) into `data/public/raw/`; `examples/public_brca1.py` runs the pipeline on it (about 2 minutes). The data are a small subset of a deep mutational scan of the BRCA1 RING domain selected for E3 ubiquitin ligase activity (Starita et al., *Genetics* 2015), distributed by the Fowler lab under CC-BY-SA-4.0. The raw reads are not redistributed here. The derived tables in [`results/public_brca1/`](results/public_brca1/) carry the same license (see the NOTICE file there). The barcode-level enrichment table (4.6 MB) is not committed; the script regenerates it.

Design, taken from the repository's Enrich2 configuration: single-end 16-nt reads that are the barcode itself; one input library shared by two replicate selections, sampled at rounds 2 and 5; a map of 20,909 barcodes to 90-nt variant sequences (30 codons); reads with any base below Q20 dropped. There are no UMIs, so read counts are scored. Variants were labelled by translating against the wild type: 663 variants (546 missense, 29 nonsense, 87 synonymous, wild type). Wild type and synonymous variants are the controls.

Real data have no ground truth, so the checks are internal ones ([`results/public_brca1_stdout.txt`](results/public_brca1_stdout.txt), [`biology_checks.csv`](results/public_brca1/biology_checks.csv)):

| | round 2 vs input | round 5 vs input |
|---|---|---|
| reads (input 3,858,865) | 714,108 + 399,255 | 1,229,953 + 659,729 |
| median log2 score: synonymous / missense / nonsense | −0.03 / −0.75 / −1.65 | 0.02 / −1.71 / −3.23 |
| nonsense vs synonymous separation (AUC) | 0.84 | 0.89 |
| replicate Pearson / Spearman (663 variants) | 0.85 / 0.89 | 0.81 / 0.87 |
| depleted / enriched hits (FDR < 0.05, \|log2\| ≥ 1) | 102 / 7 | 158 / 5 |
| nonsense variants called depleted (of 29) | 11 | 19 |
| synonymous variants called as hits | 14 | 11 |

![BRCA1 scores by variant class](docs/public_brca1_score_by_class.png)

What this shows and what it does not:
- The scores behave as expected for a loss-of-function selection. Stop codons in the RING domain are depleted, more so at round 5 than at round 2, and missense variants fall in between.
- 94 % of input reads (89-90 % of selected reads) passed the Q20 filter. Every read that passed matched a map barcode exactly. Even with no quality filter, all reads checked (`rep2_rd2`, 399,255) were in the map. So this subset appears to contain only mapped barcodes, and it says nothing about error correction.
- 11 synonymous variants pass the hit thresholds at round 5. Most rest on 1-12 barcodes and are depleted in both replicates (for example 355 input reads → 1 and 0 selected reads). Because the replicates share one input sample, an input-side problem (such as a mislinked barcode) looks the same in both replicates. The pipeline cannot tell that apart from a real effect. The control-derived noise term is large here (1.7 log2 per replicate), so scores are conservative overall, but it does not remove these cases.
- Barcode QC found 122 pairs of map barcodes within 2 substitutions of each other. Hamming ≤ 1 correction could split a read between such a pair (it would be called ambiguous), so for this map exact matching or a radius of 1 with ambiguity reporting is the safe choice.
- The replicate correlations are inflated by the shared input, because input noise is common to both replicates.

### Comparison with Enrich2's own results

The Enrich2 repository also ships its own results for this data set (16.9 MB tarball, CC-BY-SA-4.0). `examples/fetch_enrich2_results.sh` downloads it (SHA-256 checked, not committed) and `examples/compare_enrich2.py` compares it with bcscreen's output ([`results/public_brca1_vs_enrich2_stdout.txt`](results/public_brca1_vs_enrich2_stdout.txt), [`results/public_brca1/compare_enrich2/`](results/public_brca1/compare_enrich2/)). Enrich2 names variants at DNA level, so this comparison uses Enrich2's barcode → variant labels (1,963 variants) instead of the protein-level grouping above.

| level | result |
|---|---|
| Barcode read counts (5 samples, Q20, exact match) | identical for every barcode (20,325 input barcodes; same reads kept and dropped) |
| Variant read counts (Enrich2's labels) | identical (1,441 Rep1 and 1,374 Rep2 variants) |
| Round-5 log ratio, per replicate (same quantity in both tools) | Pearson 1.000; values differ only by a constant 0.86 log2, because Enrich2 normalises to wild type and bcscreen to the median of synonymous controls |
| bcscreen score vs Enrich2 per-replicate regression score (3 timepoints) | Pearson 0.98 / 0.98, Spearman 0.99 / 0.98 |
| bcscreen combined score vs Enrich2 combined score | Pearson 0.99, Spearman 0.99 (1,288 variants) |

![bcscreen vs Enrich2](docs/public_brca1_vs_enrich2.png)

How to read this: identical counts confirm that reading, quality filtering, barcode matching and aggregation agree with an established tool on real reads. The perfect per-replicate ratio correlation follows from identical counts and the same pseudocount (0.5); it checks the arithmetic, not the model. The scores rank variants almost the same way even though Enrich2 fits all three timepoints and bcscreen uses only round 5 vs input.

The significance calls differ a lot. At 5 % FDR (BH on Enrich2's p-values against wild type; no fold-change cutoff for either tool), of 1,287 variants both tools call 308, Enrich2 alone calls 705 and bcscreen alone 4. Two reasons, both measured:
- **Reference.** Wild type sits 0.86 log2 above the median synonymous variant. Enrich2 tests against wild type, so 53 of 76 synonymous variants are significant there; bcscreen tests against the control median and calls 9 of 76.
- **Error model.** bcscreen's standard errors are a median 2.9 times Enrich2's, because its control-derived noise term is large on this data set (1.7 log2 per replicate).

Neither set of calls is ground truth. bcscreen is the more conservative of the two here; with only two replicates sharing one input, neither tool's error estimate can be checked from these data alone.

## Limitations

- **Validation is mostly on simulated data.** Real data have error profiles, chimeras (template switching during PCR), index hopping and adapter structures the simulator does not model. The one public data set used has no UMIs, no flanking sequence and no unmapped reads, so it tests counting and scoring on real reads (counts match Enrich2's exactly) but not extraction, error correction or UMI deduplication.
- Shared input samples are not modelled: when replicates share one input library (as in the public example), input-side artefacts appear in every replicate and the replicate-noise term cannot catch them.
- The library design file (barcode → variant) is taken as given. Building it, usually from long reads that link barcode to variant, is not covered.
- The enrichment model is a log-ratio with a control-derived noise term, not a negative-binomial GLM (DESeq2, edgeR or MAGeCK style). It handles two-timepoint designs (pre vs post) with paired replicates; it does not fit time series or multiple selection rounds. The noise term relies on enough well-covered controls; with few controls it is estimated loosely (in the example one replicate's term was 0.16 and the other's 0).
- Directional UMI clustering follows the UMI-tools rule in a simplified form (one-mismatch edges only, no UMI-tools "adjacency" or "cluster" variants). UMIs are taken from a fixed position; there is no UMI-on-barcode-read trimming beyond the read structure.
- Pure Python. About 90,000 read pairs per second on a laptop (one core). That is fine for screens of a few million reads per sample; large runs need parallel processing or a compiled extractor.
- Variable-length barcodes are only supported in flank mode with both flanks.

## Layout

```
src/bcscreen/   fastq, extract, correct, umi, enrich, qc, pipeline, report, simulate, evaluate, CLI (__main__)
tests/          36 pytest tests (brute-force reference for correction, UMI rules, enrichment calibration, end to end)
examples/       run_example.py, benchmark.py, fetch_enrich2_example.sh, public_brca1.py,
                fetch_enrich2_results.sh, compare_enrich2.py
results/        example outputs (count tables, enrichment, QC, report.html) and benchmark CSVs
docs/           figures
```

Simulated FASTQ files are written to `data/` and not committed; the scripts regenerate them with fixed seeds.

## References

- Smith T, Heger A, Sudbery I. UMI-tools: modeling sequencing errors in Unique Molecular Identifiers to improve quantification accuracy. *Genome Res.* 2017, 27, 491-499.
- Rubin AF, et al. A statistical framework for analyzing deep mutational scanning data. *Genome Biol.* 2017, 18, 150 (Enrich2).
- Fowler DM, Fields S. Deep mutational scanning: a new style of protein science. *Nat. Methods* 2014, 11, 801-807.
- Benjamini Y, Hochberg Y. Controlling the false discovery rate. *J. R. Stat. Soc. B* 1995, 57, 289-300.

## License

MIT. See [LICENSE](LICENSE).

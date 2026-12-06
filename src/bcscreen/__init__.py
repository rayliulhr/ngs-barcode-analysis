"""bcscreen: barcode/UMI counting, error correction, enrichment and QC for pooled NGS screens."""

from .correct import BarcodeCorrector, hamming, levenshtein, whitelist_collisions
from .enrich import EnrichmentConfig, bh_fdr, enrichment
from .extract import Element, ReadStructure
from .fastq import QualityFilter, Read, read_fastq, read_pairs
from .pipeline import load_config, run
from .qc import coverage_stats, gini, ratio_90_10
from .umi import count_molecules, dedup_barcodes, directional_groups

__version__ = "0.1.0"

__all__ = [
    "BarcodeCorrector", "hamming", "levenshtein", "whitelist_collisions", "EnrichmentConfig", "bh_fdr",
    "enrichment", "Element", "ReadStructure", "QualityFilter", "Read", "read_fastq", "read_pairs", "load_config",
    "run", "coverage_stats", "gini", "ratio_90_10", "count_molecules", "dedup_barcodes", "directional_groups",
]

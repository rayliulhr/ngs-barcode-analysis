#!/usr/bin/env bash
# Download Enrich2's own results for its example data set (CC-BY-SA-4.0; 16.9 MB) and unpack the TSV tables into
# data/public/enrich2_results/ (not committed). Used by examples/compare_enrich2.py.
# Source: https://github.com/FowlerLab/Enrich2-Example. Checksum is that of the file used (downloaded 2026-12-06).
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p data/public/enrich2_results
cd data/public/enrich2_results
F=Enrich2-Example-Results_2025-01-17_v2-0-0.tar.gz
[ -f results.tar.gz ] || curl -sSfL -o results.tar.gz "https://raw.githubusercontent.com/FowlerLab/Enrich2-Example/main/$F"
echo "63b9f791a2701870a6fec1cf4b5428da9997626577e62a547f7524bb2492c36f  results.tar.gz" > SHA256SUMS
if command -v sha256sum >/dev/null; then sha256sum -c SHA256SUMS; else shasum -a 256 -c SHA256SUMS; fi
tar -xzf results.tar.gz 'Results/tsv'

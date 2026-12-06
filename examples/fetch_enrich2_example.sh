#!/usr/bin/env bash
# Download the Enrich2 example data set (BRCA1 DMS subset; CC-BY-SA-4.0) into data/public/raw/ (about 87 MB).
# Source: https://github.com/FowlerLab/Enrich2-Example (Data/ folder). Checksums are those of the files used for
# results/public_brca1/ (downloaded 2026-12-06).
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p data/public/raw
cd data/public/raw
BASE=https://raw.githubusercontent.com/FowlerLab/Enrich2-Example/main/Data
for f in BRCA1_example_barcodemap.txt.bz2 BRCA1_input_sample.fq.bz2 BRCA1_rep1_rd2.fq.bz2 \
         BRCA1_rep1_rd5.fq.bz2 BRCA1_rep2_rd2.fq.bz2 BRCA1_rep2_rd5.fq.bz2; do
  [ -f "$f" ] || curl -sSfL -o "$f" "$BASE/$f"
done
cat > SHA256SUMS <<'SUMS'
fff9b7141d99d4e2fa99bf9586cd531416362698039f65ca42edfae59019cc63  BRCA1_example_barcodemap.txt.bz2
685c34d7af56bb2a2810345a8e8b12d01d3481c761239bc9943a2e3d0b3d4d30  BRCA1_input_sample.fq.bz2
d884100b2dc468388a7ef2e7663df2eb5cb9b0d606e05cc0f309bb17fb4f07ad  BRCA1_rep1_rd2.fq.bz2
b9a5a31a911cad40227267d61e964f754a6e39c310bc0b2ff17483ebdba98bd3  BRCA1_rep1_rd5.fq.bz2
ea6d5c84dcb6d7862e652a8e752e6a4bba2992d4f9f7bf3e6b3edab047929c61  BRCA1_rep2_rd2.fq.bz2
daa9293f4604661013ef76475c0e2b9478f137f819f8368be0c369dbdccf9473  BRCA1_rep2_rd5.fq.bz2
SUMS
if command -v sha256sum >/dev/null; then sha256sum -c SHA256SUMS; else shasum -a 256 -c SHA256SUMS; fi

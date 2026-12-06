# Source and license of the files in this folder

The tables and figures in this folder are derived from the Enrich2 example data set:
https://github.com/FowlerLab/Enrich2-Example (Data/ folder, downloaded 2026-12-06; checksums in
examples/fetch_enrich2_example.sh). That data set is a subset of the BRCA1 deep mutational scan of
Starita LM et al., Massively parallel functional analysis of BRCA1 RING domain variants, Genetics 2015, 200:413-422.

The source data are licensed under the Creative Commons Attribution-ShareAlike 4.0 International license
(CC-BY-SA-4.0). The derived files in this folder are shared under the same license. Changes made: reads were
counted, barcodes were mapped to variants, variants were labelled by translation against the wild type, and
enrichment scores were computed with bcscreen. The rest of this repository (code) is MIT-licensed.

The files in `compare_enrich2/` also use Enrich2's own results for this data set
(Enrich2-Example-Results_2025-01-17_v2-0-0.tar.gz from the same repository, CC-BY-SA-4.0; checksum in
examples/fetch_enrich2_results.sh): its barcode -> variant labels, counts and scores were compared with bcscreen's.

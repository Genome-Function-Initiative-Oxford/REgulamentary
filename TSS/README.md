# TSS annotations

Used for the position-based `TSS_RE` annotation: regions overlapping a TSS are labelled Promoter.

| file | source |
|---|---|
| `TSS_hg38_strict.bed`, `TSS_mm39_strict.bed` | TSS sets distributed with REgulamentary since v1 (refTSS-based clusters) |
| `TSS_hg19_refGene.bed`, `TSS_mm10_refGene.bed`, `TSS_mm9_refGene.bed`, `TSS_dm6_refGene.bed`, `TSS_dm3_refGene.bed`, `TSS_ce11_refGene.bed`, `TSS_ce10_refGene.bed` | UCSC `refGene` tables (`https://hgdownload.soe.ucsc.edu/goldenPath/<genome>/database/refGene.txt.gz`), downloaded 2026-12-09 |

The refGene files are 1 bp BED6 (chrom, TSS, TSS+1, gene, 0, strand). The TSS is `txStart` on the + strand and `txEnd - 1` on the - strand. Only contigs without `_` are kept, and duplicate positions are removed.

Note that RefSeq has fewer TSSs than refTSS. `TSS_RE` therefore calls fewer Promoters on the refGene-based genomes than on hg38/mm39.

For any other genome, set `genome.tss` in the config to a BED file with TSS positions (only the first three columns are used).

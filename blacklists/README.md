# Blacklists

BED3 files (chrom, start, end) used to remove problematic regions from the candidate regions.

| file | source |
|---|---|
| `hg38.bed`, `hg19.bed`, `mm10.bed`, `dm6.bed`, `dm3.bed`, `ce11.bed`, `ce10.bed` | ENCODE Blacklist v2, https://github.com/Boyle-Lab/Blacklist/tree/master/lists (Amemiya et al., Sci Rep 2019) |
| `mm9.bed` | ENCODE Blacklist v1, https://github.com/Boyle-Lab/Blacklist/tree/master/lists/Blacklist_v1 |
| `mm39.bed` | mm39 exclusion list already distributed with REgulamentary (no official ENCODE v2 list exists for mm39) |

The v2 files were reduced to their first three columns (the fourth column holds the reason, e.g. "High Signal Region").

For any other genome, set `genome.blacklist` in the config to your own BED file, or to `"none"` to skip blacklist filtering.

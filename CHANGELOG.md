# Changelog

## 1.1.0 (2026-12-08)

- Named options for input and output (`-i`, `-s`, `-t`, `-o`), with the positional form of 1.0 still accepted.
- Detailed help with examples for every command (`-h`), and `--version`.
- `--trio` for single trios on the command line, and `--outgroup` and `--ignore-group` to rename the special groups.
- Standard error options: blocks by records, usable sites or CHROM (`--block-by`), and the chunk estimator of Dsuite DtriosCombine (`--se chunks`). A new `SE` column.
- p value correction for the number of trios (`--adjust bonferroni|holm|fdr`).
- f4-ratio averaged over several random splits of P3 (`--f4-reps`, `--seed`), with its standard deviation.
- Genotypes of any ploidy are read as allele proportions.
- Hybrid index: nearly fixed markers (`--min-diff`), choice of reported groups, and a list of the markers (`--sites-out`).
- Forest plots of D and triangle plots, directly (`-p`) or from saved tables (`plot-dstats`, `plot-triangle`), with control of fonts, sizes, colors, labels in italics and styles.
- Simulated test data with known answers, a test suite and scripts that rebuild every figure.

## 1.0.0 (2026-12-07)

- First version: `dtrios` (Patterson's D, block jackknife Z and p, f4-ratio, reproducing Dsuite Dtrios) and `hybrid-index`.

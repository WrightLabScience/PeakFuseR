# Worked example

Eight injections from a direct-infusion FT-MS exometabolomics experiment: two *Streptomyces*
strains at three replicate injections each, plus two medium blanks.

```sh
Rscript examples/run_example.R            # outputs to a temporary directory
Rscript examples/run_example.R ./out      # or somewhere you choose
```

## The data

`inst/extdata/aed_subset/` holds eight gzipped peaklists and the sample map, 5.4 MB in all.
Each file has been **trimmed to m/z 70-450**, the first two SIM windows of the original
acquisition, which is about 18% of each spectrum. That is what keeps the example small
enough to ship and quick enough to run; the two windows overlap by 20 Da exactly as in the
full data, so the overlap handling is still exercised. These are real measurements, not
simulated ones.

| file | contents |
|---|---|
| `strainA_rep1..3.csv.gz` | three replicate injections of one strain |
| `strainB_rep1..3.csv.gz` | three replicate injections of a second strain |
| `blank1..2.csv.gz` | two medium blanks |
| `sample_ids.RDS` | the sample map: strain labels, file stems as row names, blanks `-1` |

## What to expect

About **two minutes** end to end on a modern laptop, most of it Step 1.

```
Step 1: 1,449 - 2,346 peaks per file
Step 2: 8 of 8 files passed QC
        ppm shifts: -0.06, -0.12, +0.38, -0.04, +0.14, -0.03, -0.27, -0.16
Step 3: 3 rows x 5,061 features       (two strains and the blank row)
Step 4: 2 rows x 2,571 features       (blank row consumed, ~49% removed as background)
```

Step 1 caches its output, so re-running skips files that are already done. Delete the output
directory to start over.

## Two things you will see

**`min_peaks = 1000`.** Step 2's QC gate rejects files with too few peaks, and its default of
5000 suits a full twelve-window acquisition. Two things push this subset below that: it spans
two windows rather than twelve, and the scan occurrence filter (`min_fraction = 0.15`, on by
default) keeps only clusters that recur across a window's replicate scans, which is most of
the reduction from the raw peak count. Every file here lands between 1,449 and 2,346 peaks, so
the default gate would reject all eight. This is the one parameter the example overrides; do
not carry it into a real analysis.

**`No clean cross-sample groups found`.** Step 3 estimates cross-sample mass dispersion from
features that appear in several samples. Two strains do not give it much to work with, so it
falls back to a default. Harmless here, and it does not appear on a full dataset.

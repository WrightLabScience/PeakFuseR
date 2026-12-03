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

About **two and a half minutes** end to end on a modern laptop, most of it Step 1.

```
Step 1: 7,164 - 8,745 peaks per file
Step 2: 8 of 8 files passed QC
        ppm shifts: +0.01, -0.02, +0.41, +0.03, +0.19, +0.03, -0.22, -0.05
Step 3: 3 rows x 24,988 features      (two strains and the blank row)
Step 4: 2 rows x 14,773 features      (blank row consumed, ~41% removed as background)
```

Step 1 caches its output, so re-running skips files that are already done. Delete the output
directory to start over.

## Two things you will see

**`min_peaks = 2000`.** Step 2's QC gate rejects files with too few peaks. The default, 5000,
suits a full twelve-window acquisition; this subset spans two windows and would fail on peak
count alone. Do not carry this value into a real analysis.

**`No clean cross-sample groups found`.** Step 3 estimates cross-sample mass dispersion from
features that appear in several samples. Two strains do not give it much to work with, so it
falls back to a default. Harmless here, and it does not appear on a full dataset.

# Worked example

Twenty injections from a direct-infusion FT-MS exometabolomics experiment: six *Streptomyces*
strains at three replicate injections each, plus two medium blanks.

```sh
Rscript examples/run_example.R            # outputs to a temporary directory
Rscript examples/run_example.R ./out      # or somewhere you choose
```

## The data

`inst/extdata/aed_subset/` holds twenty gzipped peaklists and the sample map, 14 MB in all.
Each file has been **trimmed to m/z 70-450**, the first two SIM windows of the original
acquisition, which is about 12% of each spectrum. That is what keeps the example small
enough to ship; the two windows overlap by 20 Da exactly as in the full data, so the overlap
handling is still exercised. These are real measurements, not simulated ones.

| file | contents |
|---|---|
| `strainA..F_rep1..3.csv.gz` | three replicate injections of each of six strains |
| `blank1..2.csv.gz` | two medium blanks |
| `sample_ids.RDS` | the sample map: strain labels, file stems as row names, blanks `-1` |

**Six strains rather than two.** Step 3 estimates cross-sample m/z dispersion from features
that recur across samples, and it needs a window of sorted m/z holding at least
`max(3, ceiling(n_groups / 2))` distinct groups. With two samples that floor can never be
met, so the estimate always fell back to a default. Six groups puts the floor at three, which
features seen in any three of the six satisfy.

## What to expect

About **five minutes** end to end on a modern laptop, most of it Step 1.

```
Step 1: 1,602 - 2,570 peaks per file
Step 2: 20 of 20 files passed QC
Step 3: cross-sample m/z dispersion estimated from the data: 3.61 ppm
        7 rows x 7,989 features     (six strains and the blank row)
Step 4: 6 rows x 5,591 features     (blank row consumed, ~30% removed as background)
```

Step 1 caches its output, so re-running skips files that are already done. Delete the output
directory to start over.

## Three things you will see

**`min_peaks = 1000`.** Step 2's QC gate rejects files with too few peaks, and its default of
5000 suits a full twelve-window acquisition. Two things push this subset below that: it spans
two windows rather than twelve, and the scan occurrence filter (`min_fraction = 0.15`, on by
default) keeps only clusters that recur across a window's replicate scans. Every file here
lands between 1,602 and 2,570 peaks, so the default gate would reject all twenty. This is the
one parameter the example overrides; do not carry it into a real analysis.

**`No clean cross-sample groups found`, once.** The six strain joins each have three
replicates and estimate their own m/z dispersion. The blank join has two, which is below the
floor described above, so it falls back to a default. A third blank would remove this.

**Background removal here is conservative.** The rule keeps a feature when the samples'
interval clears the blanks', and the blanks' bound is `xbar + z * sigma / sqrt(k)`. With two
blanks that is `xbar + 1.39 * sigma`, against `xbar + 0.80 * sigma` at six, so a feature must
separate from the background by about 47% more to survive. Features absent from the blanks
are unaffected. The ~30% removed above is therefore an upper bound on what a run with more
blanks would remove, not a typical figure.

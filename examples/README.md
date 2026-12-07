# Worked example

20 replicate files from a direct-infusion FT-MS exometabolomics experiment: six *Streptomyces*
strains at three replicate injections each, plus two medium blanks.

```sh
Rscript examples/run_example.R # outputs to a temporary directory
Rscript examples/run_example.R ./out # outputs to a user-selected directory
```

## Input data

`inst/extdata/aed_subset/` contains 20 input files and the sample map.
Each file has been **truncated to m/z 70-450**, the first two SIM windows of the original
data acquisition. This ensures a quick run of the example files: the two windows overlap by 20 Da exactly as in the full data,
so the overlap handling is still executed by the pipeline.

| file | contents |
|---|---|
| `strainA..F_rep1..3.csv.gz` | three replicate injections of each of six strains |
| `blank1..2.csv.gz` | two medium blanks |
| `sample_ids.RDS` | the sample map: strain labels, file prefixes as row names, blanks `-1` |

## PeakFuseR run

The examples should take about **5 minutes** to run end to end.

```
Step 1: 1,602 - 2,570 peaks per file
Step 2: 20 of 20 files passed QC
Step 3: cross-sample m/z dispersion estimated from the data: 3.61 ppm
        7 rows x 7,989 features (6 strains and the blank row)
Step 4: 6 rows x 5,591 features (blank row used for background removal, ~30% removed as background)
```

Step 1 caches its output, so re-running skips files that are already done. Delete the output
directory to start over.

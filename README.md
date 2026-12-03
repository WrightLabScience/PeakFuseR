# PeakFuseR

PeakFuseR is a data-adaptive feature detection workflow for direct-infusion FT-MS metabolomics using Gaussian model-based clustering.

A DIMS spectrum measures the same ion many times across replicate scans. Rather
than clustering these measurements with a fixed ppm threshold, PeakFuseR models each ion as a
two-dimensional Gaussian in m/z and log signal-to-noise, and lets an information criterion
decide cluster assignments.

## Installation

```r
# install.packages("remotes")
remotes::install_github("nishantp28/PeakFuseR")
```

Depends on `data.table` and `Matrix`.

## Worked example

The example demonstrates a workflow involving eight raw input peaklists processed into a background-filtered feature matrix.

```sh
Rscript examples/run_example.R
```

## The four steps

| step | function | takes | produces |
|---|---|---|---|
| 1 | `call_peaks()` | one file's peaklist | a per-file peak list |
| 2 | `calibrate_files()` | all Step 1 outputs | per-file ppm offsets, QC verdicts |
| 3 | `build_feature_matrix()` | Step 2's QC table | a sample-by-feature matrix |
| 4 | `filter_feature_matrix()` | Step 3's matrix | the matrix, background removed |

Each step reads what the previous step wrote and the workflow is run sequentially. 

**Step 2's sample map is a two-column matrix of sample labels whose row names are the
  file stems**, with blank files labelled `-1`. Files are matched to samples by these row names.

## Citation

A manuscript describing the method is in preparation.

## License

MIT. See [LICENSE](LICENSE).

# PeakFuseR

PeakFuseR is a data-adaptive direct-infusion MS data processing pipeline using Gaussian model-based clustering.

A direct-infusion mass spectrum measures the same ion many times across replicate scans. Rather
than clustering these measurements with a fixed ppm threshold, PeakFuseR models each ion as a
two-dimensionally Gaussian distributed in m/z and log SNR, and lets an information criterion
decide cluster assignments.

## Installation

```r
# install.packages("remotes")
remotes::install_github("WrightLabScience/PeakFuseR")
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
| 2 | `calibrate_files()` | all Step 1 outputs | per-file ppm offsets in a QC table |
| 3 | `build_feature_matrix()` | Step 2's QC table | a sample-by-feature matrix |
| 4 | `filter_feature_matrix()` | Step 3's matrices | the sample-by-feature value matrix, background removed |

Each step reads the previous step's output and the workflow is run sequentially.

**Step 2's sample map is a two-column matrix of sample labels whose row names are the
  file stems**, with blank files labelled `-1`. Files are matched to samples by these row names.

## Citation

A manuscript describing the method is in preparation.

## License

MIT. See [LICENSE](LICENSE).

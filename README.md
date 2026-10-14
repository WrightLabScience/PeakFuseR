# PeakFuseR

Feature detection for direct-infusion FT-MS metabolomics, built on Gaussian model-based
clustering rather than fixed mass-tolerance thresholds.

A direct-infusion spectrum measures the same ion many times across replicate scans. Rather
than grouping those measurements with a fixed ppm window, PeakFuseR models each ion as a
two-dimensional Gaussian in m/z and log signal-to-noise, and lets an information criterion
decide how many ions a region contains. The mass dispersion is modelled as proportional to
mass and the lnSNR dispersion as constant, so the grouping adapts to the spectrum instead of
being imposed on it.

## Installation

```r
# install.packages("remotes")
remotes::install_github("<user>/PeakFuseR")
```

Depends on `data.table` and `Matrix`.

## Worked example

Eight injections, raw peaklists to a background-filtered feature matrix, in about two
minutes:

```sh
Rscript examples/run_example.R
```

The data ship with the package, so the script also runs from an installed copy. See
[examples/README.md](examples/README.md) for what it does and what to expect.

## The four steps

| step | function | takes | produces |
|---|---|---|---|
| 1 | `call_peaks()` | one file's peaklist | a per-file peak list |
| 2 | `calibrate_files()` | all Step 1 outputs | per-file ppm offsets, QC verdicts |
| 3 | `build_feature_matrix()` | Step 2's QC table | a sample-by-feature matrix |
| 4 | `filter_feature_matrix()` | Step 3's matrix | the matrix, background removed |

Each step reads what the previous step wrote, so they run in order. Three connections are
easy to miss and are worth stating plainly:

- **Step 2's sample map is a two-column matrix of strain labels whose row names are the
  file stems**, with blanks labelled `-1`. Files are matched to samples by those row names.
- **Blanks are passed to Step 2 separately**, via `blanks_dir`, so that it emits blank QC
  rows for Step 3 to measure the background from.
- **Step 3 writes a replicate-by-feature matrix beside its main output**, which Step 4's
  default `pooled_censored` rule needs.

## Citation

A manuscript describing the method is in preparation.

## License

MIT. See [LICENSE](LICENSE).

<img src="inst/PeakFuseR_logo.png" align="right" height="150" alt="PeakFuseR logo" />

# PeakFuseR

PeakFuseR is a data-adaptive direct-infusion MS data processing pipeline using Gaussian model-based clustering.

A direct-infusion mass spectrum measures the same ion many times across replicate scans. Rather
than clustering these measurements with a fixed ppm threshold, PeakFuseR models each ion as
two-dimensionally Gaussian distributed in m/z and log SNR, and uses an information criterion
to determine cluster assignments.

## Installation

```r
# install.packages("remotes")
remotes::install_github("WrightLabScience/PeakFuseR")
```

Depends on `data.table` and `Matrix`.

## Worked example

`examples/walkthrough.Rmd` includes a full walkthrough on how to run PeakFuseR, using a subset of
the exometabolomics dataset used in the associated publication. Here, 20 direct-infusion peak lists
representing the exometabolomes of six strains (labelled A through F) are processed into a 
background-filtered sample-by-feature matrix, running each of the four functions at
their defaults and showing what each step returns. The walkthrough also covers how to go from instrument-associated
`.raw` files to the centroided input peaklists the package expects.

**[Read the rendered walkthrough](https://htmlpreview.github.io/?https://github.com/WrightLabScience/PeakFuseR/blob/main/examples/walkthrough.html)**
— no installation needed. GitHub serves `.html` as source text, so the link goes through
htmlpreview, which returns the same file as a web page.

To render it yourself:

```sh
Rscript -e 'rmarkdown::render("examples/walkthrough.Rmd")'
```

## The four steps

| step | function | takes | produces |
|---|---|---|---|
| 1 | `call_peaks()` | one file's peaklist | a per-file clustered peaklist |
| 2 | `calibrate_files()` | all Step 1 outputs | per-file ppm offsets in a QC table |
| 3 | `build_feature_matrix()` | Step 2's QC table | a sample-by-feature value matrix, a sample-by-feature replicate count matrix, and a replicate-by-feature value matrix |
| 4 | `filter_feature_matrix()` | Step 3's matrices | the processed sample-by-feature value matrix, background removed |

Each step reads the previous step's output and the workflow is run sequentially.

**Step 2's sample map is a two-column matrix of sample labels whose row names are the
  file stems**, with blank files labelled `-1`. Files are matched to samples by these row names.

## Citation

A manuscript describing the method is in preparation.

## License

MIT. See [LICENSE](LICENSE).

# Synthetic Data R Analysis Demonstration

An R coding showcase adapted from the author's MSc statistical genetics/proteomics analysis workflow. This folder is **separate** from [the original dissertation code](../thesis_code/) and [the later AI-assisted pipeline](../pipeline/).

The purpose is to show how missingness QC, Spearman screening, multiple testing correction, covariate-adjusted linear models, sensitivity analysis, exploratory plots, and enrichment can be organised in R Markdown. **All data and findings described here are synthetic.** The simulation contains deliberately planted PRS–protein signals and is not evidence of actual biological associations.

## Files

- [analysis.Rmd](analysis.Rmd) — R Markdown analysis source with readable code and annotations.
- [check_synthetic.R](check_synthetic.R) — local validation/smoke-test script for the local synthetic dataset.
- [.gitignore](.gitignore) — prevents accidental inclusion of local datasets and generated artifacts.

## Run locally

1. In an **approved local environment**, put the local synthetic file named `synthetic_UKB_sensitivity_v3_49239x765.csv` beside `analysis.Rmd`.
2. Open `analysis.Rmd` in RStudio and choose **Knit to HTML**.
3. Required packages: `rmarkdown`, `knitr`, `ggplot2`. Optional enrichment sections require `clusterProfiler`, `org.Hs.eg.db`, and `enrichplot`. KEGG queries are off by default because they require network access.

**The CSV is not in this repository.** The actual data-generation process was not completely reconciled with the older `generate_synthetic_ukb.R` draft, which does **not** reproduce the tested dataset exactly. Therefore the demonstration's full data-generation process is **not yet independently reproducible**. The source was cleaned from a previously tested local workflow, but this committed copy has not itself been Knit-tested against the local CSV.

The local `index.html` file on the author's Mac is also **not** included here; a `file:///Users/...` address is not a public webpage.

## Methodological differences and limitations

- The sensitivity analysis restricts the synthetic subset to `anyMentalIllness == 0` and excludes missing statuses; the dissertation's original handling differs.
- Categorical recoding of current/non-current alcohol and smoking status is applied before the extended models.
- The GO analysis uses a background consisting of proteins passing missingness QC; the original script did not explicitly specify that universe.
- The simulated Age and Townsend variables show accumulation near boundary values.
- The simulated protein signals, selections, p-values and enrichment are **not UK Biobank research findings**.

No genuine participant-level UK Biobank data, original participant IDs or unpublished dissertation results are included. Do not commit the local CSV or restricted-data-derived parameters.

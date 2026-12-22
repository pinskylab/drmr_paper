## `drmr`: A Bayesian approach to Dynamic Range Models in R

[![DOI](https://zenodo.org/badge/github/956235822.svg)](https://doi.org/10.5281/zenodo.25540962)

This repository provides the R code and data to reproduce the results for the
paper, "`drmr`: A Bayesian approach to Dynamic Range Models in R."


### Installation

Before running any analysis, please follow these steps to set up the required
environment.

> Windows users must install
> [Rtools](https://cran.r-project.org/bin/windows/Rtools/rtools45/rtools.html)
> before running `renv::restore`.

1. **Restore R Dependencies (Stage 1 — excluding `drmr`)**: This repository uses
   `renv` to manage R package dependencies (including the `drmr` tarball in
   `pkg/`). Because `drmr` pre-compiles its Stan models during package
   installation using `instantiate` and `CmdStan`, restore all other packages
   first (including `cmdstanr` and `instantiate`). Open this project in R and
   run:
   ```r
   renv::restore(exclude = "drmr")
   ```

2. **Install `CmdStan` (\>= 2.36)**: This project depends on `CmdStan` (version
   \>= 2.36). With `cmdstanr` installed in the `renv` library, verify your C++
   toolchain and install `CmdStan` (for example, version `2.38.0`, which is
   tested in CI; see the
   [official `cmdstanr` instructions](https://mc-stan.org/cmdstanr/articles/cmdstanr.html)
   if you need platform-specific details):
   ```r
   cmdstanr::check_cmdstan_toolchain(fix = TRUE)
   cmdstanr::install_cmdstan(version = "2.38.0") 
   ```

3. **Install `drmr` (Stage 2)**: Once `CmdStan` is installed, install `drmr`
   so `instantiate` pre-compiles all Stan executables during setup:
   ```r
   Sys.setenv(RENV_CONFIG_INSTALL_TRANSACTIONAL = FALSE)
   renv::restore(packages = "drmr")
   ```

4. **Verify Environment (Optional)**: To confirm `renv`, `CmdStan`, spatial
   dependencies, and pre-compiled `drmr` Stan models are working, run:
   ```r
   source("tests/verify-env.R")
   ```

5. **System Dependencies (Optional)**: If you wish to regenerate the raw
   environmental data for the red-bellied woodpecker case study, you must also
   have the `bash` interface to [GDAL](https://gdal.org/en/stable/) set up in
   your system. This is not required if you use the provided, pre-processed
   data.


### Reproducing the Results

The analyses for the two case studies can be run using the scripts in the
`code/` directory.

#### Case Study 1: Summer Flounder

To reproduce the full analysis for the summer flounder, run the
`code/01-summer-flounder.R` script.


#### Case Study 2: Red-bellied Woodpecker

For convenience, the final processed dataset for this study is already provided
at `data/birds/processed.rds`.

  * **To run the analysis using the provided data**, execute the `code/04-rbw.R`
    script.
  
  * **(Optional) To regenerate the processed data from raw sources**, run the
    following scripts in order:
    1.  `code/02-download-bbs.R`: Downloads Breeding Bird Survey (BBS) data via
        the [`bbsBayes2` package](https://github.com/bbsBayes/bbsBayes2).
    2.  `chelsa-download.sh`: A `bash` script to download and crop
        [CHELSA](https://chelsa-climate.org/) air temperature data.
    3.  `code/03-chelsa-env4bbs.R`: Aggregates the temperature data and creates
        the final `processed.rds` file.

    These optional scripts need packages that are not in the `renv` lockfile:
    `bbsBayes2`, `nngeo`, `rnaturalearth`, `rnaturalearthhires`, and `terra`.


### Notes on Reproducibility

Please be aware that results from `CmdStan` may vary slightly across different
operating systems and hardware platforms due to minor differences in random
number generator implementations. Full reproducibility is only guaranteed when
using an identical computational environment.

#### System information

The analyses were conducted on a macOS machine with the following specifications:

  * **Processor**: Apple M3 Pro
  * **Memory**: 18GB RAM

The R session information is provided below for full reproducibility.
```
> sessionInfo()
#> R version 4.6.1 (2026-06-24)
#> Platform: aarch64-apple-darwin23
#> Running under: macOS Tahoe 26.6.2
#>
#> Matrix products: default
#> BLAS:   /System/Library/Frameworks/Accelerate.framework/Versions/A/Frameworks/vecLib.framework/Versions/A/libBLAS.dylib
#> LAPACK: /Library/Frameworks/R.framework/Versions/4.6/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.1
```

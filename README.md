# Code for: "Even better? How community structure matters for ecosystem functioning"

This repository contains the original analysis code for the following
manuscript:

> Even better? How community structure matters for ecosystem functioning\
> Joe Wan, Jasper van Ruijven, Iris Hordijk\
> Preprint (bioRxiv). DOI: [10.64898/2026.12.16.772532](https://www.biorxiv.org/content/10.64898/2026.12.16.772532v1)


## File Structure
The entire analysis is in this base directory, and should be run with this directory as the working directory. To run all analyses, execute the helper script from this directory (e.g., `bash 00_run_all.sh`). 

There are three main scripts, each implementing a different quantitative analysis:
- `01_literature_reanalysis.R` analyzes the literature results dataset, generating main text Figs. 2a–f as well as Supplementary Fig. S2.1 and Table S2.1.
- `02_resource_competition.R` simulates the resource competition model from Wan et al. (2025; DOI: [10.1002/ecm.70033](https://doi.org/10.1002/ecm.70033)), generating main text Figs. 4b and 5, plus Supplementary Fig. S3.1. By default, caches and uses the pseudorandom trait values in the file `inputs/02_random_traits.R`; invoke the script with the flag `--recalculate` to regenerate this file.
- `03_wageningen_reanalysis.R` reanalyzes the Wageningen biodiversity experiment results, generating main text Fig. 6a–c and Supplementary Figs. S4.1–S4.3. By default, uses precalculated evenness/productivity values, monoculture information, and competition coefficients; invoke the script with the flag `--recalculate` to recalculate these values from the raw data (available on request from Jasper van Ruijven: [jasper.vanruijven@wur.nl](mailto:jasper.vanruijven@wur.nl)).

Code files prefixed with 00 are shared helpers:
- `00_run_all.sh` runs all scripts in the repository.
- `00_evenness_calculations.R` contains functions for calculating the evenness metrics in Appendix S1.
- `00_resource_competition_helpers.R` contains code from Wan et al. (2025) for simulating the resource competition model. The [original repository](https://github.com/joe-wan/functional-coexistence-code/) from which this code is derived is archived on Zenodo as [10.5281/zenodo.16423509](https://doi.org/10.5281/zenodo.16423509).
- `00_plot_settings.R` defines shared colors, themes, and figure export settings.

Two subdirectories are used for data files:
- `inputs/` contains the raw data and parameter files used in the analyses.
    - `01_studies.csv` contains information on studies and their outcomes for the literature reanalysis.
    - `01_studies_nonempirical.csv` contains information, in the same format, on non-empirical studies (not used in the analysis).
    - `01_studies.md` describes the format and fields of the `01_studies.csv` and `01_studies_nonempirical.csv` files.
    - `02_random_traits.R` contains the pseudorandom trait values used in the resource competition simulations.
    - `03_wageningen_coefficients.csv` contains the coefficients of competition models fit to the Wageningen data.
    - `03_wageningen_evenness_productivity.csv` contains evenness and productivity values calculated from the Wageningen data.
    - `03_wageningen_monocultures.csv` contains yearly average monoculture yields for the Wageningen data.
    - `03_wageningen.md` describes the format and fields of data files from the Wageningen reanalysis.
- `outputs/` contains the exported figures, tables, and other final results from the analyses. We also provide the printed output of the analysis scripts (`outputs/*.log`).


## Software
The results in the manuscript and the intermediate/output files in this repository were generated using R 4.4.0 and the following packages:

- [broom](https://broom.tidymodels.org/) (v1.0.5)
- [car](https://cran.r-project.org/package=car) (v3.1-2)
- [cowplot](https://wilkelab.org/cowplot/) (v1.1.3)
- [deSolve](https://cran.r-project.org/package=deSolve) (v1.40)
- [dplyr](https://dplyr.tidyverse.org/) (v1.1.4)
- [ggh4x](https://teunbrand.github.io/ggh4x/) (v0.3.1)
- [ggplot2](https://ggplot2.tidyverse.org/) (v4.0.0)
- [multcomp](https://cran.r-project.org/package=multcomp) (v1.4-32)
- [scales](https://scales.r-lib.org/) (v1.4.0)
- [stringr](https://stringr.tidyverse.org/) (v1.5.1)
- [tibble](https://tibble.tidyverse.org/) (v3.2.1)
- [tidyr](https://tidyr.tidyverse.org/) (v1.3.0)


## Author Contributions
JW wrote all code and documentation in this repository with input from all authors. IH and JW compiled the literature study dataset, and IH coded an initial version of its analysis. JvR generated and shared the Wageningen biodiversity experiment data.


## Funding
JW is supported by a postdoctoral subsidy from the NTU Office of Research and Development (114L4000-1) and an FWF ESPRIT Fellowship.
This research was funded in whole or in part by the Austrian Science Fund (FWF) [10.55776/ESP4321625](https://doi.org/10.55776/ESP4321625).


## License
Except where otherwise noted, this repository is licensed under the
[Creative Commons Attribution 4.0 International License](https://creativecommons.org/licenses/by/4.0/).
# Data description: Wageningen biodiversity experiment reanalysis
This file describes the input data for the reanalysis of the Wageningen biodiversity experiment data in the following manuscript:

> Even better? How community structure matters for ecosystem functioning\
> Joe Wan, Jasper van Ruijven, Iris Hordijk\
> Preprint (bioRxiv). DOI: [10.64898/2026.12.16.772532](https://www.biorxiv.org/content/10.64898/2026.12.16.772532v1)

The experiment design is described in van Ruijven & Berendse ([2003](https://doi.org/10.1046/j.1461-0248.2003.00427.x), [2005](https://doi.org/10.1073/pnas.0407524102)); biomass results were published in van Ruijven & Berendse ([2009](https://doi.org/10.1111/j.1600-0706.2008.17119.x); eight annual harvests, 2000–2007) and van Ruijven et al. ([2020](https://doi.org/10.1111/1365-2745.13388)).

The order, abbreviations, and full species names of the eight species used in the experiment are as follows:

|   |    | Species name                |
|---|----| --------------------------- |
| 1 |`Ac`| *Agrostis capillaris* L.    |
| 2 |`Ao`| *Anthoxanthum odoratum* L.  |
| 3 |`Cj`| *Centaurea jacea* L.        |
| 4 |`Fr`| *Festuca rubra* L.          |
| 5 |`Hl`| *Holcus lanatus* L.         |
| 6 |`Lv`| *Leucanthemum vulgare* Lam. |
| 7 |`Pl`| *Plantago lanceolata* L.    |
| 8 |`Ra`| *Rumex acetosa* L.          |

## Raw data
Raw data is available upon request from Jasper van Ruijven ([jasper.vanruijven@wur.nl](mailto:jasper.vanruijven@wur.nl)).
If using raw data, the code expects the file `03_wageningen_raw_biomass.csv`, which contains the following columns:

| Fields | Description |
| --- | --- |
| `block`, `plot` | Together, these two columns identify each experimental plot. |
| `richness` | The number of species planted at experiment establishment (corresponding to non-missing biomass values; see below). |
| `year` | The year of the harvest (taken at the end of the growing season, in August). |
| `Ac`,... | Harvested biomass for each planted species according to the two-letter abbreviations. The value 0.00 is used for planted species absent from the harvest, while non-planted species are left blank. Biomass is in grams for the harvested plot area (0.6 × 0.6 m = 0.36 m²). Note our analysis recalculates these in standardized g/m² units. |
| `total.biomass` | The total harvest biomass across all species (included for completeness; our analysis recalculates this sum). |

## Intermediate data files

The file `03_wageningen_evenness_productivity.csv` contains the calculated evenness and productivity values for each plot and year:

| Fields | Description |
| --- | --- |
| `block`, `plot` | Together, these two columns identify each experimental plot. |
| `year` | The year of the harvest (taken at the end of the growing season, in August). |
| `composition` | A comma-separated list of the species planted in the plot, using the two-letter abbreviations. |
| `productivity` | Total harvested biomass across all species (in g/m²). |
| `bulla.evenness`,... | Calculated evenness indices; see Appendix S1 for naming and formulae and S4 for additional details. |

The file `03_wageningen_monocultures.csv` contains the average monoculture biomass for each species and year:

| Fields | Description |
| --- | --- |
| `year` | The year of the harvest (taken at the end of the growing season, in August). |
| `species` | The two-letter abbreviation of the monoculture species. |
| `biomass` | The average harvested biomass for the monoculture species (in g/m²). |
| `n.plots` | The number of monoculture plots used to calculate the average biomass. |

The file `03_wageningen_coefficients.csv` contains the fitted growth rates and competition coefficients for each species:

| Fields | Description |
| --- | --- |
| `species` | Two-letter abbreviation of the focal species. |
| `constrained.fit` | Whether the growth rate and competition coefficients were fitted directly to rates (FALSE) or constrained using the final monoculture biomass (TRUE); see Appendix S4 for details. |
| `r` | The fitted growth rate for the species: a non-dimensional quantity giving the log-transformed intrinsic per-capita growth between years. |
| `Ac`,... | Sensitivity of the focal species to competition from biomass of each species, given as a two-letter abbreviation in the column name. Units are inverse abundance (g⁻¹ m²). See Appendix S4 for details. |

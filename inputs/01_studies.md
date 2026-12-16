# Data description: literature reanalysis
This file describes the input data format for the literature reanalysis in the following manuscript:

> Even better? How community structure matters for ecosystem functioning\
> Joe Wan, Jasper van Ruijven, Iris Hordijk\
> Preprint (bioRxiv). DOI: [10.64898/2026.12.16.772532](https://www.biorxiv.org/content/10.64898/2026.12.16.772532v1)

## Files
We separate the selected empirical studies from non-empirical studies (not used in the main analysis) into two separate CSV files, with the same column structure:
- `01_studies.csv`: Empirical studies used in the main-text analysis.
- `01_studies_nonempirical.csv`: Non-empirical studies reproduced in Appendix S2, but not used for quantitative analyses.

## Data fields
Both CSVs contain the following columns. Study information fields are associated with `*.quote` and `*.notes` columns, giving text supporting the assignment and any additional considerations. More detailed notes on coding of studies are provided in the extended methods in Appendix S2.

| Fields | Description |
| --- | --- |
| `id` | Sequential index, matching the row numbers from Appendix S2, Tables S2.2 and S2.3. |
| `key` | Unique citation key, based on study author, title, and year. |
| `title`, `journal`, `doi` | Bibliographic information for each study. |
| `sources` | Comma-separated list of source(s) through which the study was found; `search` for direct Google Scholar query (see methods in Appendix S2), or a citation key for studies found via the citations of meta-analyses/reviews (`hillebrand_consequences_2008`, `lewandowska_influence_2016`, `rohr_persist_2016`). |
| `study.type` | In the empirical dataset, this is `experimental` (artificial communities or manipulated natural communities) or `observational` (natural communities without community manipulation, potentially including experimental assays of function). For non-empirical, this is `metaanalysis`, `review`, `theoretical`, or `conceptual`. |
| `study.setting`, `study.setting.quote`, `study.setting.notes` | Values are `field` (natural outdoor environment), `greenhouse` (semi-controlled plant growth facility), or `laboratory`. |
| `organism`, `organism.group`, `organism.quote`, `organism.notes` | A description of the focal taxonomic group (`organism`), then aggregated (`organism.group`) to the following groups: `plants`, `phytoplankton`, `animals`, `bacteria`, `fungi`, `lichens`, `macroalgae`, or `multiple`. |
| `ecosystem.type`, `ecosystem.quote`, `ecosystem.notes` | The ecosystem type (`terrestrial` or `aquatic`). |
| `study.length`, `n.measurements`, `study.length.quote`, `study.length.notes` | Study length (in days) and the number of repeated measurements; see Appendix S2 for more details on coding. |
| `richness.maximum`, `richness.species.pool`, `richness.quote`, `richness.notes` | The maximum number of species present in any community (`richness.maximum`) or across all communities (`richness.species.pool`). For a few studies, we retained the original taxonomic resolution even when it was not at the species level (e.g., morphotypes, genera, strains, operational taxonomic units, or functional types). |
| `evenness.treatment`, `evenness.treatment.quote`, `evenness.treatment.notes` | For experimental studies, `direct` indicates that species' relative abundances were manipulated to achieve different levels of evenness and `indirect` indicates some other manipulation with effects on evenness. |
| `evenness.index`, `evenness.index.formula`, `evenness.index.quote`, `evenness.index.notes` | Comma-separated list giving evenness index or indices quantified, recorded according to the standardized nomenclature in Appendix S1 (`Berger-Parker`, `Bulla`, `Camargo`, `Eq`, `Evar`, `Gini`, `Heip`, `Hill`, `Kirwan`, `PIE`, `Pielou`, `Simpson`, `Simpson-Stevens`, `Whittaker`, `functional`, `proportion`, or `rank-abundance`). |
| `function.measure`, `function.measure.quote`, `function.measure.notes` | Comma-separated list of functional outcome(s) measured in the study: productivity and related outcomes, which were analyzed together (`productivity`, `standing biomass`, `secondary production`, `resource use efficiency`; see Appendix S2 for definitions), additional groups of measures (`nutrient cycling`, `decomposition`, `respiration`, `other carbon cycling`, `temporal stability`, `multifunctionality`), and several open-ended other descriptions.  |
| `relationship`, `relationship.quote`, `relationship.notes` | The evenness–functioning relationship reported in the study (`positive`, `negative`, `neutral`, `variable`, or `species-dependent`; see Appendix S2 for definitions). |
| `proposed.mechanism`, `proposed.mechanism.quote`, `proposed.mechanism.notes` | Comma-separated list of explanations proposed for the observed evenness–functioning relationship (`selection`, `complementarity`, `mass-ratio`, `sampling`, `identity of the dominant species`, `niche differentiation`, `facilitation`, `functional redundancy`, `dominance-resistance`). |
| `latitude`, `longitude`, `location.quote`, `location.notes` | Latitude and longitude of the study site or region, in original coordinate format (i.e., decimal degrees or degrees–minutes–seconds, delimited with spaces and appended with °, ', and ", plus N/S or E/W). For studies with multiple sites, records the rounded midpoint of the longitude and latitude ranges (but original coordinates are provided in the `location.quote` or `location.notes` columns). |
| `notes` | Any additional notes on the study not captured in other columns. |

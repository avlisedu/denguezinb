# Climate, seasonality and excess zeros in dengue incidence: evidence from Pernambuco, Brazil

**Eduardo da Silva**<sup>1,\*</sup> [![ORCID](https://img.shields.io/badge/ORCID-0000--0002--2455--2294-A6CE39?logo=orcid&logoColor=white)](https://orcid.org/0000-0002-2455-2294)
and **Maisa Mendonça Silva**<sup>1</sup> [![ORCID](https://img.shields.io/badge/ORCID-0000--0003--4223--2769-A6CE39?logo=orcid&logoColor=white)](https://orcid.org/0000-0003-4223-2769)

<sup>1</sup> Department of Production Engineering, Federal University of Pernambuco, Recife, Brazil

<sup>\*</sup> Corresponding author: eduardo.es@ufpe.br

Manuscript submitted to the *International Journal of Biometeorology*.

## Abstract

Dengue incidence in Pernambuco, north-eastern Brazil, is highly heterogeneous: in a given month, many municipalities report no confirmed cases while others record hundreds. We analysed monthly confirmed cases in 107 municipalities from January 2020 to June 2023 (3,445 municipality-months; 59.9% zeros) with a zero-inflated negative binomial (ZINB) model including municipality- and observation-level random intercepts, a population offset, mesoregion-specific calendar-month effects and year effects. The count component included station-based maximum and minimum temperature, previous-month precipitation and gridded relative humidity (TerraClimate); sanitation indicators and population size entered the zero-inflation component. The ZINB had the lowest AIC among Poisson, negative binomial, zero-inflated Poisson and hurdle alternatives, with adequate residual diagnostics. Relative humidity was the most consistent climatic correlate of incidence (incidence rate ratio 1.66 per 10 percentage points; 95% CI 1.33–2.06) and remained positive in all sensitivity analyses. The negative association between maximum temperature and incidence observed without seasonal adjustment reflected seasonal confounding, because the hottest months are the driest; after adjustment, maximum temperature and precipitation were not associated with incidence, and minimum temperature only weakly and inconsistently. In the zero-inflation component, higher water supply coverage (odds ratio 0.65 per 10 percentage points; 0.55–0.78) and larger population were associated with a lower probability of excess zeros, which we interpret as markers of urbanization and surveillance capacity rather than as protective effects. Most zero counts were consistent with low expected incidence in small municipalities. Accounting for seasonality and for the origin of zero counts is essential when interpreting climate–dengue associations estimated from surveillance data.

**Keywords:** Dengue; Zero-inflated negative binomial; Relative humidity; Seasonal confounding; Sanitation; Surveillance data.

## How to cite

The data and code are available for academic and non-commercial use. If you use them, please cite the article. The full reference will be added here after publication.

## About this repository

This repository contains the data and R code that reproduce every table, figure and number reported in the article and in its supplementary material (Online Resource 1).

### Structure

```
denguezinb/
├── run_all.R              runs every step in order
├── code/
│   ├── setup.R            paths, constants and the model-fitting helper
│   ├── style.R            figure style
│   └── 01_ ... 12_*.R     analysis steps (see below)
├── data/
│   ├── raw/               municipal panel and station temperatures
│   ├── geo/               municipal and state boundaries
│   ├── terraclimate/      TerraClimate subsets for Pernambuco, 2019–2023
│   └── processed/         files written by steps 1–3
└── results/
    ├── tables/            every table and every number reported in the article
    ├── figures/           Figs. 1–7 (SVG, PNG 300 dpi, TIFF 600 dpi)
    ├── models/            fitted final model (fit_final.rds)
    └── logs/              console output of each step and sessionInfo
```

### How to run

Install R (version 4.5.1 was used) and the packages:

```r
install.packages(c("glmmTMB", "DHARMa", "car", "dplyr", "tidyr", "readxl", "sf", "spdep", "spData", "terra",
                   "ggplot2", "patchwork", "ggrepel", "ggspatial", "scales", "svglite", "ragg"))
```

Then run the whole analysis from the repository root:

```sh
Rscript run_all.R
```

The run takes about 9 minutes on a laptop (Apple M2).

Each step can also be run on its own, for example `Rscript code/04_final_model.R`, once the steps before it have been run.

### Data

| File | Content | Source |
|---|---|---|
| `data/raw/dataset_dengue.xlsx` (sheet `panel`) | Municipal monthly panel, 185 municipalities × 42 months: confirmed dengue cases, population, station temperature, humidity and precipitation, solid waste per 1,000 inhabitants, sanitation indicators | SINAN/DATASUS (cases); IBGE (population); APAC (climate); CPRH (solid waste); SNIS (sanitation) |
| `data/raw/station_temperature.csv` | Monthly highest and lowest temperature of each APAC/INMET station, 2019–2023 | APAC monthly bulletins, https://www.apac.pe.gov.br/boletins |
| `data/geo/pe_munis.rds`, `br_states.rds` | Municipal boundaries of Pernambuco and state boundaries of Brazil | IBGE, through the geobr R package (version 1.9.1) |
| `data/terraclimate/*.nc` | Monthly precipitation, maximum and minimum temperature and vapour pressure, 1/24°, for Pernambuco | TerraClimate (Abatzoglou et al. 2018, https://www.climatologylab.org/terraclimate.html). `01_climate_gridded.R` downloads the files if they are missing |

In the panel, `region` is the IBGE mesoregion:

- 1 = Sertão
- 2 = São Francisco
- 3 = Agreste
- 4 = Zona da Mata
- 5 = Metropolitan Recife
- 0 = Fernando de Noronha, which is recoded to 5

The coverage variables (`water_coverage`, `sewage_coverage`, `waste_collection`) are proportions. `basic_sanitation_plan` is 1 if the municipality has a sanitation plan.

The station humidity series (`humidity`) is mostly a placeholder value of 10 and is not used. Relative humidity comes from TerraClimate.

### Analysis steps

| Step | Script | What it does | Main outputs |
|---|---|---|---|
| 1 | `01_climate_gridded.R` | TerraClimate municipal means and relative humidity; comparison with the station data | `T_climate_validation.csv`, `T_precipitation_zero_audit.csv` |
| 2 | `02_station_temperature.R` | Quality control of the station temperatures and municipal temperature series | `T_station_qc_flags.csv` |
| 3 | `03_prepare_panel.R` | Precipitation records stored as 0 mm filled from TerraClimate; lags; neighbours' incidence; analytic sample | `T_sample_flow.csv`, `T_included_vs_excluded*.csv` |
| 4 | `04_final_model.R` | Final model; comparison of count models; residual diagnostics; sensitivity analyses; VIF | `T_final_*.csv`, `fit_final.rds` |
| 5 | `05_regional_slopes.R` | Mesoregion-specific rate ratios and likelihood-ratio test | `T_final_mesoregion_slopes.csv`, `T_final_mesoregion_LRT.csv` |
| 6 | `06_specification_path.R` | Climate rate ratios from the original to the final specification | `T_final_spec_path.csv`, `T_final_zero_part_logpop.csv` |
| 7 | `07_hurdle_check.R` | Hurdle models with climate, seasonal and year terms in the binary part | `T_hurdle_check.csv` |
| 8 | `08_climate_lags.R` | Lags of 0–3 months of each climate variable | `T_lags_single.csv`, `T_lags_distributed.csv`, `T_lags_best.csv` |
| 9 | `09_seasonality_nonlinearity.R` | Seasonal profile by mesoregion; spline tests for humidity and maximum temperature | `T_seasonal_correlations.csv`, `T_nonlinear_humidity_tmax_seasonal.csv` |
| 10 | `10_text_numbers.R` | Numbers quoted in the text that are not in another table | `T_text_numbers.csv` |
| 11 | `11_figures_descriptive.R` | Figs. 1–5 | `results/figures/Fig1`–`Fig5` |
| 12 | `12_figures_model.R` | Figs. 6–7 | `results/figures/Fig6`, `Fig7`, `T_municipal_estimates.csv` |

### Where each result is

| Article | File in `results/tables/` |
|---|---|
| Table 2 (model comparison) | `T_final_model_comparison.csv`, `T_final_LRT_ZINB_vs_NB.csv` |
| Table 3 (final model) | `T_final_coefficients.csv`, `T_final_fit.csv` |
| Residual diagnostics (Section 3.5) | `T_final_diagnostics.csv` |
| Table S1 (included and excluded municipalities) | `T_included_vs_excluded.csv`, `T_included_vs_excluded_tests.csv`, `T_included_by_region.csv` |
| Table S2 (VIF) | `T_final_VIF.csv` |
| Table S3 (sensitivity analyses) | `T_final_sensitivity.csv` |
| Table S4 (mesoregion-specific rate ratios) | `T_final_mesoregion_slopes.csv`, `T_final_mesoregion_LRT.csv` |
| Table S5 (from the original to the final model) | `T_final_spec_path.csv` |
| Tables S6–S8 (lags) | `T_lags_single.csv`, `T_lags_distributed.csv`, `T_lags_best.csv` |
| Other numbers in the text | `T_text_numbers.csv`, `T_seasonal_correlations.csv`, `T_nonlinear_humidity_tmax_seasonal.csv`, `T_hurdle_check.csv`, `T_final_zero_part_logpop.csv`, `T_final_zprob_water_IQR.csv` |

### Reproducibility

The simulation-based diagnostics (DHARMa) use `set.seed(2026)`, so repeated runs give the same results.

On 4 December 2026, `run_all.R` was run on an empty `results/` folder. Every table and figure matched the version reported in the article.

The analysis was run with R 4.5.1 and these package versions:

- **Modelling:** glmmTMB 1.1.13, TMB 1.9.19, DHARMa 0.4.7, car 3.1.3.
- **Data and spatial:** dplyr 1.2.1, tidyr 1.3.1, readxl 1.4.5, sf 1.0.21, spdep 1.4.2, spData 2.3.5, terra 1.9.50.
- **Figures:** ggplot2 4.0.0, patchwork 1.3.2, ggrepel 0.9.6, ggspatial 1.1.10, scales 1.4.0, svglite 2.2.2, ragg 1.5.0.

Other versions of glmmTMB or TMB may change the last digits of the estimates. `results/logs/sessionInfo.txt` lists the full session.

# Realised relatedness drives fine-scaled variation in prosocial behaviour

Code for the statistical analyses of the manuscript *Freudiger A, Jovanovic VM, Kulik L, Frommen JG, Snyder-Mackler N, Ruiz-Lambides AV, ... & Widdig A (2026). Realised relatedness drives fine-scaled variation in prosocial behaviour. EcoEvoRxiv. https://doi.org/10.32942/X2CH7V*.

The analyses test how well two measures of relatedness, genomic relatedness (r<sub>IBD</sub>) and pedigree relatedness (r<sub>PED</sub>), cause (1) directed grooming and (2) spatial proximity between dyads. All models are Bayesian Poisson models fitted with `ulam()` from the `rethinking` package (Stan).

## Models

| Model | Outcome | Structure |
|-------|---------|-----------|
| **GRO1** | directed grooming counts | slopes of r<sub>IBD</sub> and r<sub>PED</sub>, kinline intercept, random effects of year, groomer, groomee and dyad, random slopes within groomer |
| **PRO1** | shared proximity counts | slopes of r<sub>IBD</sub> and r<sub>PED</sub>, kinline intercept, random effects of year, dyad and individual (symmetric), random slopes within individual |
| **GRO2 / PRO2** | as GRO1 / PRO1 | intercepts and slopes stratified by kinline |
| **GRO3 / PRO3** | as GRO1 / PRO1 | intercepts and slopes stratified by dyad sex combination, plus intercepts for the sex of both members of the dyad |
| **GRO1 additions** | directed grooming counts | additional GRO1 models |

All models use the log of the observation hours during which both individuals were present as an offset.

### Prior sensitivity

The slopes of r<sub>IBD</sub> and r<sub>PED</sub> (`b_ibd`, `b_ped`) are fitted under four prior specifications:

| Name | Prior |
|------|-------|
| `default` | normal(0, 0.5) |
| `wide` | normal(0, 5) |
| `pos` | normal(1, 1) |
| `neg` | normal(-1, 1) |

The `default` fit is the main model. The others are used for the sensitivity analysis.

## Repository structure

The code is organised so that each model has **one data prep file** and **one model script**. The data prep file defines a function that returns the list of data for `ulam()`. The model script defines the model once as a function, `fit_<model>(dat, priors)`, and loops over the prior specifications. The prior values are passed to Stan as data (`prior_b_mu`, `prior_b_sd`), so the model code is not duplicated.

| Step | File | Content |
|------|------|---------|
| Prior predictive checks | `00_PriorPredictiveSimulations.R` | prior predictive simulation for GRO1 and PRO1 |
| Data prep | `01A_GRO1_DataPrep.R`, `01C_PRO1_DataPrep.R` | `prepare_groom_data()`, `prepare_prox_data()` for GRO1 and PRO1 |
| | `02A_GRO2_DataPrep.R`, `02C_PRO2_DataPrep.R` | data prep for GRO2 and PRO2 |
| | `03A_GRO3_DataPrep.R`, `03C_PRO3_DataPrep.R` | data prep for GRO3 and PRO3 |
| Main models | `01A_GRO1_ModelCode.R`, `01D_PRO1_ModelCode.R`, `02B_GRO2_ModelCode.R`, `02D_PRO2_ModelCode.R`, `03B_GRO3_ModelCode.R`, `03D_PRO2_ModelCode.R` | GRO1, PRO1, GRO2, PRO2, GRO3, PRO3 |
| Supplementary models | `01G_GRO1_CrossValdiation.R`, `01H_GRO1_ExtendedPedigree.R`, `01I_GRO1_CentredIBD.R`, `01J_GRO1_InteractionIBD-PED.R` | GRO1 cross validation, GRO1 with extended r_PED, GRO1 with centred IBD, GRO1 with interacxtion r_IBD*r_PED |
| Prior sensitivity and contrasts | `01E_GRO1-PRO1_PriorSensitivity-Contrasts.R`, `02E_GRO2-PRO2_PriorSensitivity-Contrasts.R`, `03E_GRO3-PRO3_PriorSensitivity-Contrasts.R` | sensitivity plots and contrast plots, one script per model pair (GRO1/PRO1, GRO2/PRO2, GRO3/PRO3) |
| Results plotting | `01F_GRO1-PRO1_ResultsPlot.R`, | predicted counts across the r<sub>IBD</sub> and r<sub>PED</sub> space for GRO1 and PRO1 |

> The data prep files of different models define functions with the same name (for example `prepare_groom_data()`). Run each model script in a fresh R session, or do not source several of them in the same session.

## Data

The scripts expect the following files in the working directory.

| File | Used by |
|------|---------|
| `GroomDir_AllCertain.RDATA` | GRO1, GRO3, GRO1 (extended pedigree), results plotting |
| `Proximity_AllCertain.RDATA` | PRO1, PRO3, results plotting |
| `GroomDir_MatPatFullCertain.RDATA` | GRO2 |
| `Proximity_MatPatFullCertain.RDATA` | PRO2 |
| `IBD_PED_ALL.csv` | results plotting (range of r<sub>IBD</sub> within each r<sub>PED</sub> value) |
| `Pedigree_ALL_3Generations.txt` | results plotting (selection of dyads with certain r<sub>PED</sub>) |

Each `.RDATA` file contains a data frame called `data`.

## Requirements

- R 4.5.0
- `rethinking` 2.44 (with a working Stan installation, see <https://github.com/rmcelreath/rethinking>)
- `scico` 1.5.0 and `data.table` 1.18.2.1 (results plotting only)

## How to run

1. Place the data files in the working directory (see above).
2. Run the model scripts. Each script fits one model under all four prior specifications and writes to `output/`:
   - `output/<MODEL>_<prior>.rds`: the fitted model, for example `GRO1_default.rds`
   - `output/traces_<MODEL>_<prior>.pdf`: trace plots
   - a summary table (`precis()`) is printed to the console
3. Run the prior sensitivity and contrast scripts. They read the `.rds` files from `output/`, so all four prior specifications of a model must be fitted first.
4. Run the results plotting script. It reads `output/GRO1_default.rds` and `output/PRO1_default.rds`.

Each model uses 4 chains and 4 cores, with 2000 iterations (3000 for PRO3). Fitting all models can take several hours. To test a script quickly, use for example:

```r
fit <- fit_gro1(dat, prior_specs[["default"]], chains = 1, cores = 1, iter = 200)
```

### Notes

- `prior_specs` is defined in each model script and in each sensitivity script. If you change a prior, change it in **all** of them, otherwise the sensitivity figures show priors that differ from the ones used for fitting.
- The fits are saved with `saveRDS()` and can be loaded with `fit <- readRDS("output/GRO1_default.rds")`.
- The `set.seed()` calls in the plotting scripts only make the sampled priors, jitter and outlier offsets in the figures reproducible. Stan sampling is not seeded by default. Pass `seed = ...` to `fit_*()` for exactly reproducible fits (only possible for models whose `fit_*()` function passes `...` on to `ulam()`).

## Figures

Figures were created with these scripts and the labels were edited afterwards in Inkscape.

## Contact

Annika Freudiger (annika_freudiger@eva.mpg.de)

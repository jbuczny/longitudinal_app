# EventScope: longitudinal models of life-event effects

A teaching and demonstration **R Shiny** app that compares observed-variable
longitudinal models of how a life event changes an outcome. All data are simulated
from a data-generating process (DGP) you control, so every model can be checked against
the truth.

## Run it locally

```r
install.packages(c("shiny", "bslib", "ggplot2", "plotly", "DT", "nlme", "mgcv", "scales"))
shiny::runApp("path/to/longitudinal-app")
```

Tested with R 4.3, shiny 1.8, bslib 0.6, nlme 3.1-164 and mgcv 1.9-1. It also runs with newer versions.

## Deploy on Posit Connect Cloud

The app deploys straight from this GitHub repository to
[Posit Connect Cloud](https://connect.posit.cloud/). Connect Cloud reads the package list
from `manifest.json`, which sits next to `app.R`.

1. Create or refresh `manifest.json` from this folder in R (do this again whenever you add a package):

   ```r
   install.packages("rsconnect")
   rsconnect::writeManifest(
     appDir        = ".",
     appFiles      = c("app.R", list.files("R", full.names = TRUE)),
     appPrimaryDoc = "app.R"
   )
   ```

2. Commit `manifest.json` together with the code and push to GitHub.
3. In Connect Cloud: **Publish** > **Shiny** > pick this repository > branch `main` >
   primary file `app.R` > **Publish**.

On the free Connect Cloud plan the repository must be public. With
*Automatically publish on push* turned on, every push to `main` redeploys the app.

## Models

| Model | Fixed part (all add `age`) | Engine |
|---|---|---|
| M0 No effect | `age` | `nlme::lme` |
| M1 Sudden shift | `+ post` | `nlme::lme` |
| M2 Gradual change | `+ time_since` | `nlme::lme` |
| M3 Shift + change | `+ post + time_since` | `nlme::lme` |
| M4s Spline | `+ s(time_since, by = post)` | `mgcv::gamm` |
| M4e Exponential | `+ post * (c + a * exp(-k * time_since))` | `nlme::nlme` |
| M5 Moderated | M3 `+ post:event_age + time_since:event_age` | `nlme::lme` |

Every model has random intercepts plus (optionally) random age slopes and AR(1) residuals.
All are fitted by **ML**, so AIC, BIC and likelihood-ratio tests are comparable.
An optional anticipation term (`pre` = the year before the event) can be added to M1 to M5.

## Outcomes

* **Conscientiousness (HEXACO, 1–5)** with *becoming a parent*: small shift plus slow maturation.
* **SES (T-score)** with *job loss*: a sharp drop that partly recovers (half-life 1.5 years),
  larger for later job loss, with anticipation and negative selection.
* **Adult height (cm)**: a **negative control**. All true effects are 0. It is also refitted
  automatically for the same people in the *Robustness & sanity* tab.

## Tabs

* **Overview**: true vs. model-implied effect trajectories with CIs, plus a within-person
  event-study benchmark, key numbers and model support.
* **Data & time coding**: trajectories, raw event-time means, event-age distribution and
  each person's `age_c / pre / post / time_since / event_age_c` coding. Includes a CSV download.
* **Model comparison**: equations, AIC/BIC with Akaike weights, and LRTs for nested models.
* **Parameter recovery**: coefficients against DGP values, and effects at chosen times with
  error and CI coverage.
* **Diagnostics**: residuals binned by event time, which reveal a wrongly shaped effect, plus
  residuals vs. fitted values, Q–Q plots and person-level fitted trajectories.
* **Robustness & sanity**: the negative-control outcome, pooled OLS vs. RE vs. FE vs.
  hybrid/Mundlak estimators (selection bias), and fake-timing and fake-treatment placebo tests.
* **Simulation study**: Monte Carlo bias, empirical vs. model SE, coverage, power or
  Type-I error, and how often AIC and BIC pick each model.
* **Learn**: within vs. between, random effects, time coding, piecewise/discontinuity and
  non-linear change, how age and time since the event are identified, model comparison,
  and placebo tests.

## Code layout

```
app.R            UI (bslib) + server
manifest.json    package list for Posit Connect Cloud (made by rsconnect::writeManifest)
R/simulate.R     DGP, outcome presets, true effect curve
R/models.R       model fitting, comparison, effect curves (delta method), event study,
                 estimator comparison, placebo tests, Monte Carlo
R/plots.R        ggplot2 / plotly figures and theme
R/explainers.R   teaching texts
```

The functions in `R/` work without Shiny, for example:

```r
source("R/simulate.R"); source("R/models.R")
d    <- simulate_panel(truth = outcome_presets$ses, seed = 1)
fits <- fit_all_models(d)
compare_models(fits, nrow(d))
```

# =============================================================================
# explainers.R -- short teaching texts shown in the app
# =============================================================================

md <- function(...) shiny::markdown(paste0(...))

explain_within_between <- md("
Longitudinal data have **two sources of variation**. *Between-person* variation is
how people differ from one another on average (Anna is more conscientious than
Ben). *Within-person* variation is how a person fluctuates or changes around their
own average over time (Anna after becoming a parent vs. Anna before).

The **intraclass correlation (ICC)** is the share of total variance that is
between-person. Questions about *the effect of an event on a person* are
within-person questions: we compare the same person before and after. Between-person
comparisons (people with vs. without the event) are vulnerable to **selection**:
people who experience the event may have differed from the start.
")

explain_random_effects <- md("
A **mixed (multilevel) model** lets every person have their own intercept
(u<sub>0i</sub>) and, optionally, their own age slope (u<sub>1i</sub>). These *random effects*
are assumed to be normally distributed around the average (fixed) intercept and
slope. They do three jobs:

1. they make standard errors honest, because repeated measures of one person are
   not independent;
2. they separate stable person differences from change;
3. they *partially pool* each person's trajectory toward the average, which
   stabilises estimates for people with few waves.

The key assumption of random intercepts is that they are **uncorrelated with the
predictors**. If people who experience the event have systematically different
levels (selection), the RE estimate can be biased; the *fixed-effects* (within)
and *hybrid/Mundlak* estimators relax this assumption (see the Robustness tab).
")

explain_time_coding <- md("
How we **code time** determines what each coefficient means:

| Variable | Coding | Meaning of its coefficient |
|---|---|---|
| `age_c` | (age − 50) / 10 | normative change per decade, shared by everyone |
| `post` | 0 before, 1 from the event on | an immediate, lasting **shift** (discontinuity) |
| `time_since` | 0 before, years since event after | extra change **per year** after the event |
| `pre` | 1 in the year before the event | **anticipation** (change before the event) |
| `event_age_c` | (age at event − 45) / 10 | moderation: does the reaction depend on *when in life* it happens? |

Because `time_since` is 0 for everyone before the event, the post-event trajectory
is *added* to the ongoing age trend. Centring age and event age makes the intercept
and main effects interpretable (at age 50 and event age 45).
")

explain_piecewise <- md("
**Piecewise / discontinuity models** split the trajectory at the event. M1 lets the
level jump (an intercept change), M2 lets the slope change (a kink), M3 allows both.
M4 relaxes the straight-line assumption: a **penalised spline** (`mgcv`) lets the
data decide the shape, while the **exponential model** (`nlme::nlme`) describes an
effect that *fades* (*a* and *c* with the same sign: a big initial reaction that shrinks
towards a long-run level *c*) or *builds up* (opposite signs). Its half-life
ln(2) / *k* is the time until half of the transient part has gone. M5 lets the
jump and slope depend on age at the event.

**Set-point / adaptation** theories in personality and well-being research predict
exactly these fading shapes, which is why it is worth fitting more than straight lines.
")

explain_identification <- md("
**Age, time and time-since-event are entangled.** Within one person, age and
calendar time increase in lock-step, and after the event so does `time_since`.
The age effect is identified mainly from (a) people who *never* experience the event
and (b) the fact that people experience it *at different ages* (staggered timing).

Try this in the sidebar: set *share experiencing the event* to 100% and watch the
confidence intervals for the age and `time_since` effects widen. Without a control
group, normative ageing and post-event change can only be separated through the timing
differences.
")

explain_comparison <- md("
**Comparing models.** All models are estimated with full **maximum likelihood (ML)**,
not REML, because REML likelihoods are not comparable across models with different
fixed effects.

* **AIC** favours predictive accuracy; differences > 2 are noticeable, > 10 decisive.
  **Akaike weights** translate ΔAIC into the relative support for each model.
* **BIC** penalises parameters more (by ln *N* per parameter) and favours parsimonious models in
  large samples.
* The **likelihood-ratio test (LRT)** compares *nested* models (e.g. M1 inside M3).
  For the exponential model the null (*a* = 0) sits where *k* is unidentified, so
  its LRT p-value is only approximate.
* Information criteria say which model fits *relatively* better, not whether any model is
  correct. Always look at the implied trajectories and residuals as well.
")

explain_placebo <- md("
**Placebo and negative-control checks** ask: *would my analysis find an effect
where there cannot be one?*

* **Fake timing:** pretend the event happened two years earlier and analyse only the
  true pre-event years. An effect here points to anticipation or pre-existing trends.
* **Fake treatment:** give never-treated people random fake events. An effect here points
  to a mis-specified age trend or other artefacts.
* **Negative-control outcome:** adult height cannot change because of a job loss or
  becoming a parent. Every model is fitted to height for the same people; a sound
  pipeline should prefer M0 and find intervals that cover zero.
")

explain_mc <- md("
One simulated sample can be lucky or unlucky. The **simulation study** repeats
*simulate → fit* many times with the current settings and reports
**bias** (average error), **empirical SE** (spread of the estimates),
**coverage** of the 95% CIs (should be close to 95%), the **rejection rate**
(power if the true effect is non-zero, Type-I error if it is zero), and how often AIC
and BIC pick each model. This is how you would plan the sample size of a real panel study.
")

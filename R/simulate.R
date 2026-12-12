# =============================================================================
# simulate.R -- data-generating process (DGP) for an event study in panel data
# =============================================================================
#
# Every person i is observed at waves t = 0, 1, ..., T-1 (years since baseline).
# A share of people experience a life event at a (continuous) time E_i. The
# outcome follows
#
#   y_it = mu + u0_i + (b_age + u1_i) * age_c_it                (normative ageing)
#        + post_it * (delta + g_delta * ea_c_i + v_i            (permanent shift)
#                     + A * exp(-k * ts_it))                    (transient part)
#        + ts_it * (beta + g_beta * ea_c_i)                     (gradual change)
#        + phi_pre * pre_it                                     (anticipation)
#        + e_it,         e_it = rho * e_i,t-1 + innovation      (AR(1) residual)
#
# with age_c = (age - 50) / 10 (decades), ts = years since the event (0 before),
# ea_c = (age at event - 45) / 10, k = log(2) / half-life, and v_i a person-
# specific deviation in the reaction to the event. Selection into the event can
# depend on the person's stable level u0_i (a between-person confounder).
# -----------------------------------------------------------------------------

AGE_CENTER <- 50   # age_c = (age - 50) / 10
EVENT_AGE_CENTER <- 45   # ea_c = (event_age - 45) / 10

#' Outcome presets: realistic scales and sensible default "true" effects.
#' Effects are in raw outcome units; age effects per decade; slopes per year.
outcome_presets <- list(
  consc = list(
    label = "Conscientiousness (HEXACO, 1–5)",
    short = "Conscientiousness",
    event = "Becoming a parent",
    unit  = "scale points",
    mu = 3.50, sd_int = 0.55, sd_age = 0.06, sd_eps = 0.28,
    age_slope = 0.06, jump = 0.06, slope = 0.025,
    transient = 0, half_life = 2, mod_jump = 0, mod_slope = -0.01,
    anticip = 0, sd_effect = 0.05, selection = 0.3
  ),
  ses = list(
    label = "Socio-economic status (index, T-score)",
    short = "SES",
    event = "Job loss",
    unit  = "T-score points",
    mu = 50, sd_int = 8, sd_age = 1, sd_eps = 2.5,
    age_slope = 1.5, jump = -2, slope = 0,
    transient = -4, half_life = 1.5, mod_jump = -1, mod_slope = 0,
    anticip = -0.8, sd_effect = 1, selection = -0.5
  ),
  height = list(
    label = "Adult height, cm (negative control)",
    short = "Height",
    event = "Any life event (placebo)",
    unit  = "cm",
    mu = 172, sd_int = 9, sd_age = 0, sd_eps = 0.8,
    age_slope = 0, jump = 0, slope = 0,
    transient = 0, half_life = 2, mod_jump = 0, mod_slope = 0,
    anticip = 0, sd_effect = 0, selection = 0.4
  )
)

#' Slider ranges for effect parameters, as multiples of the outcome's
#' between-person SD (so the same UI works for every outcome scale).
effect_slider_spec <- list(
  age_slope = c(-0.5, 0.5), jump = c(-1, 1), slope = c(-0.15, 0.15),
  transient = c(-1, 1), mod_jump = c(-0.5, 0.5), mod_slope = c(-0.08, 0.08),
  anticip = c(-0.5, 0.5), sd_effect = c(0, 0.5)
)

#' Bundle a parameter list in a validated, fully specified form.
make_truth <- function(p) {
  stopifnot(p$half_life > 0)
  p$k <- log(2) / p$half_life
  p
}

#' True average effect of the event at time `ts` relative to the event.
#' Negative `ts` (before the event) returns the anticipation effect in the
#' final year before the event and 0 earlier.
#' @param ts numeric vector of time since event (years; may be negative)
#' @param ea_c event-age (centred, decades) at which to evaluate
true_effect <- function(truth, ts, ea_c = 0) {
  post <- as.numeric(ts > 0)
  tpos <- pmax(ts, 0)
  pre  <- as.numeric(ts > -1 & ts <= 0)
  post * (truth$jump + truth$mod_jump * ea_c + truth$transient * exp(-truth$k * tpos)) +
    tpos * (truth$slope + truth$mod_slope * ea_c) +
    truth$anticip * pre
}

#' Simulate a balanced panel with staggered event timing.
#'
#' @param n_persons number of people
#' @param n_waves number of annual waves
#' @param age_range range of baseline ages
#' @param p_event share of people who experience the event (before selection)
#' @param rho AR(1) autocorrelation of within-person residuals
#' @param truth list of DGP parameters (see `outcome_presets`)
#' @param seed RNG seed (reproducibility)
#' @return a data.frame in long format, one row per person-wave, with the
#'   time codings used by all models and a negative-control outcome `y_nc`.
simulate_panel <- function(n_persons = 300, n_waves = 8, age_range = c(20, 65),
                           p_event = 0.6, rho = 0, truth, seed = 1) {
  stopifnot(n_waves >= 4, n_persons >= 20, p_event > 0, p_event <= 1,
            abs(rho) < 1)
  set.seed(seed)
  truth <- make_truth(truth)

  # ---- person level --------------------------------------------------------
  id   <- seq_len(n_persons)
  age0 <- runif(n_persons, age_range[1], age_range[2])
  u0   <- rnorm(n_persons, 0, truth$sd_int)
  u1   <- rnorm(n_persons, 0, truth$sd_age)
  v    <- rnorm(n_persons, 0, truth$sd_effect)

  # selection on the stable level: logit P(event) shifts by `selection` per SD
  z      <- if (truth$sd_int > 0) u0 / truth$sd_int else 0
  lp     <- if (p_event >= 1) rep(Inf, n_persons) else qlogis(p_event) + truth$selection * z
  treat  <- rbinom(n_persons, 1, plogis(lp)) == 1

  # event times: strictly inside the observation window so that every treated
  # person has >= 1 pre-event and >= 1 post-event wave
  E <- ifelse(treat, runif(n_persons, 0.5, n_waves - 1.5), NA_real_)

  # ---- person-wave level ---------------------------------------------------
  d <- expand.grid(wave = seq_len(n_waves) - 1, id = id)[, c("id", "wave")]
  i <- d$id
  d$age        <- age0[i] + d$wave
  d$age_c      <- (d$age - AGE_CENTER) / 10
  d$treated    <- treat[i]
  d$event_time <- ifelse(treat[i], d$wave - E[i], NA_real_)   # time relative to event
  d$post       <- as.integer(treat[i] & d$wave >= E[i])
  d$time_since <- ifelse(d$post == 1, d$wave - E[i], 0)
  d$pre        <- as.integer(treat[i] & d$event_time > -1 & d$event_time < 0)
  d$event_age  <- ifelse(treat[i], age0[i] + E[i], NA_real_)
  d$event_age_c <- ifelse(treat[i], (d$event_age - EVENT_AGE_CENTER) / 10, 0)

  # AR(1) residuals with stationary variance sd_eps^2
  eps <- numeric(nrow(d))
  innov <- rnorm(nrow(d), 0, truth$sd_eps)
  first <- d$wave == 0
  eps[first] <- innov[first]
  for (w in seq_len(n_waves - 1)) {
    cur  <- d$wave == w
    prev <- d$wave == w - 1
    eps[cur] <- rho * eps[prev] + sqrt(1 - rho^2) * innov[cur]
  }

  eff <- d$post * (truth$jump + truth$mod_jump * d$event_age_c + v[i] +
                     truth$transient * exp(-truth$k * d$time_since)) +
    d$time_since * (truth$slope + truth$mod_slope * d$event_age_c) +
    truth$anticip * d$pre

  d$y_true <- truth$mu + u0[i] + (truth$age_slope + u1[i]) * d$age_c + eff
  d$y      <- d$y_true + eps

  # negative control outcome (height): stable trait + measurement error only,
  # for the very same people and event timing
  nc <- outcome_presets$height
  d$y_nc <- nc$mu + rnorm(n_persons, 0, nc$sd_int)[i] + rnorm(nrow(d), 0, nc$sd_eps)

  d$id <- factor(d$id)
  attr(d, "truth") <- truth
  attr(d, "design") <- list(n_persons = n_persons, n_waves = n_waves,
                            age_range = age_range, p_event = p_event, rho = rho,
                            seed = seed)
  d
}

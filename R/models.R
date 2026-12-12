# =============================================================================
# models.R -- fitting, comparing and summarising the candidate models
# =============================================================================
#
# All models are fitted by maximum likelihood (ML, not REML) with the same
# random-effects structure and residual correlation, so that their
# log-likelihoods, AIC/BIC and likelihood-ratio tests are comparable:
#   * linear mixed models  -> nlme::lme
#   * spline of time since -> mgcv::gamm (lme engine; smooth = extra variance)
#   * exponential decay    -> nlme::nlme
# -----------------------------------------------------------------------------

#' Model catalogue: one row per model, used throughout the UI.
model_info <- data.frame(
  model = c("M0", "M1", "M2", "M3", "M4s", "M4e", "M5"),
  name  = c("No effect", "Sudden shift", "Gradual change", "Shift + change",
            "Spline of time since", "Exponential decay", "Moderated by event age"),
  rhs   = c("age",
            "age + post",
            "age + time_since",
            "age + post + time_since",
            "age + s(time_since, by = post)",
            "age + post × (c + a·exp(−k·time_since))",
            "age + (post + time_since) × event_age"),
  colour = c("#8C8C8C", "#257DE0", "#F47230", "#00B894",
             "#6A4CE2", "#EE7FAC", "#EC4647"),
  stringsAsFactors = FALSE
)
model_colours <- setNames(model_info$colour, model_info$model)
model_labels  <- setNames(paste0(model_info$model, " · ", model_info$name),
                          model_info$model)

#' Fixed-effect formulas of the linear models.
linear_formulas <- function(anticipation = FALSE) {
  f <- list(
    M0 = y ~ age_c,
    M1 = y ~ age_c + post,
    M2 = y ~ age_c + time_since,
    M3 = y ~ age_c + post + time_since,
    M5 = y ~ age_c + post + time_since + post:event_age_c + time_since:event_age_c
  )
  if (anticipation) f[-1] <- lapply(f[-1], function(x) update(x, . ~ . + pre))
  f
}

#' Common control settings
.lme_ctrl  <- function() nlme::lmeControl(opt = "optim", maxIter = 200, msMaxIter = 200,
                                          returnObject = TRUE)

.random_formula <- function(random_slope) if (random_slope) ~ 1 + age_c | id else ~ 1 | id
.cor_struct     <- function(ar1) if (ar1) nlme::corAR1(form = ~ wave | id) else NULL

#' Fit one linear mixed model; returns NULL (with a message attribute) on error.
fit_lme <- function(formula, data, random_slope = TRUE, ar1 = FALSE) {
  tryCatch(
    nlme::lme(formula, data = data, random = .random_formula(random_slope),
              correlation = .cor_struct(ar1), method = "ML", control = .lme_ctrl(),
              na.action = na.omit),
    error = function(e) structure(list(), class = "fit_error", msg = conditionMessage(e))
  )
}

#' M4 (spline): penalised spline of time since the event, switched on by post.
#' `by = post` with a numeric 0/1 variable gives a *non-centred* smooth f(ts)
#' that is 0 before the event and f(ts) afterwards, so f(0) is the jump.
fit_spline <- function(data, k = 6, random_slope = TRUE, ar1 = FALSE,
                       anticipation = FALSE) {
  f <- y ~ age_c + s(time_since, by = post, k = k, bs = "cr")
  if (anticipation) f <- update(f, . ~ . + pre)
  rnd <- if (random_slope) list(id = ~ 1 + age_c) else list(id = ~ 1)
  tryCatch({
    m <- mgcv::gamm(f, data = data, random = rnd, correlation = .cor_struct(ar1),
                    method = "ML", control = .lme_ctrl())
    class(m) <- c("gamm_fit", class(m))
    m
  }, error = function(e) structure(list(), class = "fit_error", msg = conditionMessage(e)))
}

#' M4 (exponential): effect(ts) = post * (c + a * exp(-k * ts)), k = exp(lk).
#'   c = long-run (permanent) shift, a = transient part, c + a = immediate jump.
#'   a and c of opposite sign give a *delayed* effect, same sign a *fading* one.
#' Several starting values are tried and the best-fitting solution kept.
fit_expdecay <- function(data, random_slope = TRUE, ar1 = FALSE,
                         anticipation = FALSE, start_from = NULL) {
  pre_term <- if (anticipation) " + bpre * pre" else ""
  form <- as.formula(paste0(
    "y ~ b0 + bage * age_c + post * (c + a * exp(-exp(lk) * time_since))", pre_term))
  fixed <- if (anticipation) b0 + bage + c + a + lk + bpre ~ 1 else b0 + bage + c + a + lk ~ 1
  random <- if (random_slope) b0 + bage ~ 1 else b0 ~ 1

  b <- if (!is.null(start_from) && !inherits(start_from, "fit_error"))
    nlme::fixef(start_from) else c(mean(data$y), 0, 0, 0)
  b <- unname(b)
  s_y <- sd(data$y)
  grid <- expand.grid(lk = log(log(2) / c(0.75, 2, 5)), a = c(-0.3, 0.3) * s_y)

  best <- NULL
  for (j in seq_len(nrow(grid))) {
    st <- c(b0 = b[1], bage = b[2], c = b[3], a = grid$a[j], lk = grid$lk[j])
    if (anticipation) st <- c(st, bpre = 0)
    m <- tryCatch(suppressWarnings(
      nlme::nlme(form, data = data, fixed = fixed, random = random,
                 groups = ~ id, start = st, correlation = .cor_struct(ar1),
                 method = "ML",
                 control = nlme::nlmeControl(maxIter = 100, pnlsMaxIter = 15,
                                             msMaxIter = 200, returnObject = TRUE))),
      error = function(e) NULL)
    if (!is.null(m) && is.finite(logLik(m)) &&
        (is.null(best) || logLik(m) > logLik(best))) best <- m
  }
  if (is.null(best))
    return(structure(list(), class = "fit_error",
                     msg = "nlme did not converge from any starting value"))
  best
}

#' Fit the complete model set.
#' @return named list of fitted models (or `fit_error` objects)
fit_all_models <- function(data, random_slope = TRUE, ar1 = FALSE,
                           anticipation = FALSE, k = 6, outcome = "y") {
  data$y <- data[[outcome]]
  forms <- linear_formulas(anticipation)
  fits <- lapply(forms, fit_lme, data = data, random_slope = random_slope, ar1 = ar1)
  fits$M4s <- fit_spline(data, k = k, random_slope = random_slope, ar1 = ar1,
                         anticipation = anticipation)
  fits$M4e <- fit_expdecay(data, random_slope = random_slope, ar1 = ar1,
                           anticipation = anticipation, start_from = fits$M3)
  fits[model_info$model]
}

# ---- generic accessors -------------------------------------------------------

is_ok <- function(m) !is.null(m) && !inherits(m, "fit_error")
fit_msg <- function(m) if (inherits(m, "fit_error")) attr(m, "msg") else ""
lme_part <- function(m) if (inherits(m, "gamm_fit")) m$lme else m

#' Fitted values including the person-specific random effects.
fitted_person <- function(m) {
  if (inherits(m, "gamm_fit")) return(as.numeric(fitted(m$lme)))
  as.numeric(fitted(m))   # level = innermost for lme/nlme
}
#' Population-level (fixed-effects only) fitted values.
fitted_pop <- function(m, data) {
  if (inherits(m, "gamm_fit")) return(as.numeric(predict(m$gam, newdata = data)))
  as.numeric(predict(m, newdata = data, level = 0))
}
resid_std <- function(m) as.numeric(residuals(lme_part(m), type = "normalized"))

# ---- model comparison ---------------------------------------------------------

#' Information criteria for all models.
compare_models <- function(fits, n_obs) {
  rows <- lapply(names(fits), function(nm) {
    m <- fits[[nm]]
    if (!is_ok(m)) return(data.frame(model = nm, df = NA, logLik = NA, AIC = NA, BIC = NA,
                                     sigma = NA, note = fit_msg(m)))
    ll <- logLik(lme_part(m))
    df <- attr(ll, "df")
    data.frame(model = nm, df = df, logLik = as.numeric(ll),
               AIC = -2 * as.numeric(ll) + 2 * df,
               BIC = -2 * as.numeric(ll) + log(n_obs) * df,
               sigma = lme_part(m)$sigma, note = "")
  })
  out <- do.call(rbind, rows)
  out$dAIC <- out$AIC - min(out$AIC, na.rm = TRUE)
  out$dBIC <- out$BIC - min(out$BIC, na.rm = TRUE)
  w <- exp(-0.5 * out$dAIC)
  out$weight <- w / sum(w, na.rm = TRUE)
  out <- merge(model_info[, c("model", "name")], out, by = "model", sort = FALSE)
  out[match(model_info$model, out$model), ]
}

#' Likelihood-ratio tests for the nested pairs (ML fits).
nested_pairs <- data.frame(
  reduced = c("M0", "M0", "M1", "M2", "M3", "M1"),
  full    = c("M1", "M2", "M3", "M3", "M5", "M4e"),
  question = c("Is there a sudden shift?",
               "Is there gradual change?",
               "Gradual change beyond the shift?",
               "A shift beyond gradual change?",
               "Does the effect depend on event age?",
               "Does the shift fade or build up? (boundary: k unidentified when a = 0)"),
  stringsAsFactors = FALSE
)

lrt_table <- function(fits) {
  rows <- lapply(seq_len(nrow(nested_pairs)), function(j) {
    r <- nested_pairs$reduced[j]; f <- nested_pairs$full[j]
    if (!is_ok(fits[[r]]) || !is_ok(fits[[f]])) return(NULL)
    l0 <- logLik(lme_part(fits[[r]])); l1 <- logLik(lme_part(fits[[f]]))
    ddf <- attr(l1, "df") - attr(l0, "df")
    chi <- max(0, 2 * (as.numeric(l1) - as.numeric(l0)))
    data.frame(comparison = paste(r, "vs", f), question = nested_pairs$question[j],
               chisq = chi, df = ddf, p = pchisq(chi, ddf, lower.tail = FALSE))
  })
  do.call(rbind, rows)
}

# ---- coefficient tables -------------------------------------------------------

#' Fixed effects with SEs and Wald 95% CIs, harmonised term names.
tidy_fixef <- function(m, model) {
  if (!is_ok(m)) return(NULL)
  if (inherits(m, "gamm_fit")) {
    s <- summary(m$gam)$p.table
    est <- s[, 1]; se <- s[, 2]
  } else {
    est <- nlme::fixef(m); se <- sqrt(diag(vcov(m)))
  }
  term <- names(est)
  data.frame(model = model, term = term, estimate = unname(est), se = unname(se),
             lower = unname(est - 1.96 * se), upper = unname(est + 1.96 * se),
             stringsAsFactors = FALSE)
}

#' DGP analogue of each coefficient (only the *target* if the model is right).
truth_lookup <- function(truth, model, term) {
  map <- c(age_c = "age_slope", post = "jump", time_since = "slope",
           `post:event_age_c` = "mod_jump", `time_since:event_age_c` = "mod_slope",
           pre = "anticip", bage = "age_slope", bpre = "anticip",
           c = "jump", a = "transient")
  key <- map[term]
  val <- ifelse(is.na(key), NA_real_, vapply(key, function(k)
    if (is.na(k)) NA_real_ else truth[[k]], numeric(1)))
  # in M1/M3/M5 (no transient term) the post coefficient's analogue is the
  # immediate jump; in M4e it is the long-run shift c
  if (model %in% c("M1", "M3", "M5")) val[term == "post"] <- truth$jump
  unname(val)
}

coef_table <- function(fits, truth) {
  out <- do.call(rbind, lapply(names(fits), function(nm) tidy_fixef(fits[[nm]], nm)))
  if (is.null(out)) return(NULL)
  out$truth <- unlist(Map(truth_lookup, list(truth), out$model, out$term))
  out$covered <- with(out, ifelse(is.na(truth), NA, truth >= lower & truth <= upper))
  # derived half-life for the exponential model
  if (is_ok(fits$M4e)) {
    lk <- nlme::fixef(fits$M4e)["lk"]; se <- sqrt(vcov(fits$M4e)["lk", "lk"])
    hl <- log(2) / exp(lk + c(0, 1.96, -1.96) * se)
    out <- rbind(out, data.frame(model = "M4e", term = "half_life", estimate = hl[1],
                                 se = NA, lower = hl[2], upper = hl[3],
                                 truth = truth$half_life,
                                 covered = truth$half_life >= hl[2] & truth$half_life <= hl[3]))
  }
  out
}

# ---- implied effect curves ----------------------------------------------------

#' Model-implied average effect of the event at times `ts` (years since event;
#' negative = before) at centred event age `ea_c`, with pointwise 95% CIs.
effect_curve <- function(m, model, ts, ea_c = 0) {
  if (!is_ok(m) || model == "M0")
    return(data.frame(model = model, ts = ts, effect = 0, lower = 0, upper = 0))
  post <- as.numeric(ts >= 0)
  tpos <- pmax(ts, 0)
  pre  <- as.numeric(ts > -1 & ts < 0)

  if (inherits(m, "gamm_fit")) {
    nd <- data.frame(age_c = 0, time_since = tpos, post = post, pre = pre)
    X  <- predict(m$gam, newdata = nd, type = "lpmatrix")
    keep <- !colnames(X) %in% c("(Intercept)", "age_c")
    X[, !keep] <- 0
    b <- coef(m$gam); V <- m$gam$Vp
  } else if (inherits(m, "nlme") ) {
    b <- nlme::fixef(m); V <- vcov(m)
    f <- function(b) {
      e <- post * (b["c"] + b["a"] * exp(-exp(b["lk"]) * tpos))
      if ("bpre" %in% names(b)) e <- e + b["bpre"] * pre
      unname(e)
    }
    est <- f(b)
    J <- vapply(seq_along(b), function(j) {             # numerical Jacobian
      h <- 1e-5 * max(1, abs(b[j])); bb <- b; bb[j] <- bb[j] + h
      (f(bb) - est) / h
    }, numeric(length(ts)))
    se <- sqrt(pmax(0, rowSums((J %*% V) * J)))
    return(data.frame(model = model, ts = ts, effect = est,
                      lower = est - 1.96 * se, upper = est + 1.96 * se))
  } else {
    b <- nlme::fixef(m); V <- vcov(m)
    X <- matrix(0, length(ts), length(b), dimnames = list(NULL, names(b)))
    cols <- list(post = post, time_since = tpos, pre = pre,
                 `post:event_age_c` = post * ea_c,
                 `time_since:event_age_c` = tpos * ea_c)
    for (nm in intersect(names(cols), names(b))) X[, nm] <- cols[[nm]]
  }
  est <- as.numeric(X %*% b)
  se  <- sqrt(pmax(0, rowSums((X %*% V) * X)))
  data.frame(model = model, ts = ts, effect = est,
             lower = est - 1.96 * se, upper = est + 1.96 * se)
}

all_effect_curves <- function(fits, ts, ea_c = 0) {
  do.call(rbind, lapply(names(fits), function(nm) effect_curve(fits[[nm]], nm, ts, ea_c)))
}

#' Non-parametric benchmark: an "event-study" model with one dummy per year
#' relative to the event (never-treated people and years <= -4 are the
#' reference). It is estimated *within persons* (person fixed effects), so it
#' is robust to selection on stable levels, and adjusts for a linear age trend.
event_study <- function(data, outcome = "y", max_lead = 3) {
  data$y <- data[[outcome]]
  rel <- floor(data$event_time)
  rel[is.na(rel) | rel < -max_lead] <- -999   # reference category
  data$rel <- factor(rel, levels = c(-999, setdiff(sort(unique(rel)), -999)))
  m <- lm(y ~ age_c + rel + id, data)
  b <- coef(m); se <- sqrt(diag(vcov(m)))
  keep <- grepl("^rel", names(b)) & !is.na(b)
  lvl <- as.numeric(sub("^rel", "", names(b)[keep]))
  # plot at the mean time relative to the event inside each 1-year bin
  xpos <- tapply(data$event_time, rel, mean)[as.character(lvl)]
  data.frame(rel = lvl, ts = as.numeric(xpos), estimate = b[keep], se = se[names(b)[keep]],
             lower = b[keep] - 1.96 * se[names(b)[keep]],
             upper = b[keep] + 1.96 * se[names(b)[keep]], row.names = NULL)
}

# ---- robustness: estimators, placebo tests -------------------------------------

#' Compare estimators of the M3 effects: pooled OLS, random effects (RE),
#' fixed effects (within-person) and the hybrid/Mundlak model (RE + person means).
estimator_comparison <- function(data, outcome = "y") {
  data$y <- data[[outcome]]
  for (v in c("age_c", "post", "time_since"))
    data[[paste0(v, "_m")]] <- ave(data[[v]], data$id)
  grab <- function(est, se, label) {
    keep <- c("post", "time_since")
    data.frame(estimator = label, term = keep, estimate = est[keep], se = se[keep],
               lower = est[keep] - 1.96 * se[keep], upper = est[keep] + 1.96 * se[keep])
  }
  ols <- lm(y ~ age_c + post + time_since, data)
  fe  <- lm(y ~ age_c + post + time_since + id, data)
  re  <- fit_lme(y ~ age_c + post + time_since, data, random_slope = FALSE)
  hy  <- fit_lme(y ~ age_c + post + time_since + age_c_m + post_m + time_since_m,
                 data, random_slope = FALSE)
  out <- rbind(
    grab(coef(ols), sqrt(diag(vcov(ols))), "Pooled OLS (ignores persons)"),
    if (is_ok(re)) grab(nlme::fixef(re), sqrt(diag(vcov(re))), "Random effects (RE)"),
    grab(coef(fe), sqrt(diag(vcov(fe))), "Fixed effects (within-person)"),
    if (is_ok(hy)) grab(nlme::fixef(hy), sqrt(diag(vcov(hy))), "Hybrid / Mundlak (RE + person means)")
  )
  rownames(out) <- NULL
  out
}

#' Placebo tests.
#'  * fake timing: pretend the event happened `shift` years earlier and use only
#'    genuinely pre-event observations (+ never-treated). Should be ~0 unless
#'    anticipation or selection on trends exists.
#'  * fake treatment: give never-treated people random event times. Should be ~0.
placebo_tests <- function(data, outcome = "y", shift = 2, seed = 99) {
  data$y <- data[[outcome]]
  set.seed(seed)
  res <- list()

  # (1) fake timing -----------------------------------------------------------
  d1 <- data[data$post == 0, ]
  fake_et <- d1$event_time + shift
  d1$post <- as.integer(!is.na(fake_et) & fake_et >= 0)
  d1$time_since <- ifelse(d1$post == 1, fake_et, 0)
  m1 <- fit_lme(y ~ age_c + post + time_since, d1, random_slope = FALSE)
  if (is_ok(m1)) res$timing <- transform(tidy_fixef(m1, "fake"),
                                         test = sprintf("Fake timing (event %g y earlier)", shift))

  # (2) fake treatment among never-treated --------------------------------------
  d2 <- data[!data$treated, ]
  if (length(unique(d2$id)) >= 20) {
    ids <- unique(d2$id)
    nW <- max(data$wave) + 1
    fakeE <- setNames(runif(length(ids), 0.5, nW - 1.5), ids)
    fakeT <- setNames(runif(length(ids)) < 0.5, ids)
    et <- ifelse(fakeT[as.character(d2$id)], d2$wave - fakeE[as.character(d2$id)], NA)
    d2$post <- as.integer(!is.na(et) & et >= 0)
    d2$time_since <- ifelse(d2$post == 1, et, 0)
    m2 <- fit_lme(y ~ age_c + post + time_since, d2, random_slope = FALSE)
    if (is_ok(m2)) res$treat <- transform(tidy_fixef(m2, "fake"),
                                          test = "Fake event among never-treated")
  }
  out <- do.call(rbind, res)
  out <- out[out$term %in% c("post", "time_since"), ]
  rownames(out) <- NULL
  out
}

# ---- Monte Carlo ---------------------------------------------------------------

#' Repeat simulate -> fit many times to study bias, coverage, power/Type I
#' error and how often AIC/BIC pick each model. Uses the fast linear models.
run_monte_carlo <- function(reps, sim_args, random_slope = TRUE, progress = NULL) {
  forms <- linear_formulas(FALSE)
  est <- vector("list", reps); sel <- vector("list", reps)
  truth <- sim_args$truth
  for (r in seq_len(reps)) {
    sim_args$seed <- 10000 + r
    d <- do.call(simulate_panel, sim_args)
    fits <- lapply(forms, fit_lme, data = d, random_slope = random_slope)
    ok <- vapply(fits, is_ok, logical(1))
    cmp <- compare_models(c(fits[ok]), nrow(d))
    sel[[r]] <- data.frame(rep = r, AIC = cmp$model[which.min(cmp$AIC)],
                           BIC = cmp$model[which.min(cmp$BIC)])
    est[[r]] <- do.call(rbind, lapply(c("M1", "M2", "M3", "M5"), function(nm) {
      td <- tidy_fixef(fits[[nm]], nm)
      td <- td[td$term %in% c("post", "time_since"), ]
      if (is.null(td) || !nrow(td)) return(NULL)
      td$rep <- r
      td
    }))
    if (!is.null(progress)) progress(r / reps, detail = sprintf("replication %d of %d", r, reps))
  }
  est <- do.call(rbind, est)
  est$truth <- ifelse(est$term == "post", truth$jump, truth$slope)
  est$p <- 2 * pnorm(-abs(est$estimate / est$se))
  list(estimates = est, selection = do.call(rbind, sel))
}

summarise_mc <- function(mc) {
  e <- mc$estimates
  key <- interaction(e$model, e$term, drop = TRUE, lex.order = TRUE)
  out <- do.call(rbind, lapply(split(e, key), function(x) data.frame(
    model = x$model[1], term = x$term[1], truth = x$truth[1],
    mean_est = mean(x$estimate), bias = mean(x$estimate) - x$truth[1],
    emp_se = sd(x$estimate), mean_se = mean(x$se),
    coverage = mean(x$lower <= x$truth[1] & x$upper >= x$truth[1]),
    reject = mean(x$p < 0.05))))
  rownames(out) <- NULL
  out
}

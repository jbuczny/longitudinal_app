# =============================================================================
# plots.R -- visual theme and plotting functions
# =============================================================================

COL <- list(
  ink = "#1F2933", ink2 = "#5F6B7A", grid = "#E6E9EE", surface = "#FFFFFF",
  primary = "#1D4E89", accent = "#00B894", truth = "#1F2933",
  treated = "#257DE0", control = "#9AA5B1", pre = "#F2A600", post = "#EC4647"
)

theme_app <- function(base_size = 13) {
  ggplot2::theme_minimal(base_size = base_size, base_family = "") +
    ggplot2::theme(
      text = ggplot2::element_text(colour = COL$ink),
      plot.title = ggplot2::element_text(face = "bold", size = base_size + 1),
      plot.subtitle = ggplot2::element_text(colour = COL$ink2),
      plot.caption = ggplot2::element_text(colour = COL$ink2, hjust = 0),
      axis.text = ggplot2::element_text(colour = COL$ink2),
      axis.title = ggplot2::element_text(colour = COL$ink2),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(colour = COL$grid, linewidth = 0.4),
      strip.text = ggplot2::element_text(face = "bold", hjust = 0, colour = COL$ink),
      legend.position = "top", legend.justification = "left",
      legend.title = ggplot2::element_blank(),
      plot.title.position = "plot"
    )
}

fmt <- function(x, digits = 2) formatC(x, format = "f", digits = digits)
fmt_p <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "< .001", sub("^0", "", fmt(p, 3))))

#' Spaghetti plot of a random sample of people on the age scale, with the
#' post-event part of each line highlighted.
plot_spaghetti <- function(d, n_show = 40, unit = "") {
  set.seed(3)
  show <- sample(unique(d$id), min(n_show, length(unique(d$id))))
  dd <- d[d$id %in% show, ]
  dd$phase <- ifelse(!dd$treated, "Never experiences event",
                     ifelse(dd$post == 1, "After event", "Before event"))
  dd$phase <- factor(dd$phase, c("Never experiences event", "Before event", "After event"))
  ggplot2::ggplot(dd, ggplot2::aes(age, y, group = id)) +
    ggplot2::geom_line(colour = "grey80", linewidth = 0.4) +
    ggplot2::geom_point(ggplot2::aes(colour = phase), size = 1.6, alpha = 0.9) +
    ggplot2::scale_colour_manual(values = c(COL$control, COL$treated, COL$post)) +
    ggplot2::labs(x = "Age (years)", y = unit,
                  caption = sprintf("Random sample of %d simulated people.", length(show))) +
    theme_app()
}

#' Raw means by time relative to the event, treated vs. never-treated age-matched.
plot_event_time_raw <- function(d, unit = "") {
  dt <- d[d$treated, ]
  dt$rel <- floor(dt$event_time)
  agg <- do.call(rbind, lapply(split(dt, dt$rel), function(x) data.frame(
    rel = x$rel[1], ts = mean(x$event_time), m = mean(x$y),
    se = sd(x$y) / sqrt(nrow(x)), n = nrow(x))))
  ggplot2::ggplot(agg, ggplot2::aes(ts, m)) +
    ggplot2::geom_vline(xintercept = 0, linetype = 2, colour = COL$ink2) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = m - 1.96 * se, ymax = m + 1.96 * se),
                         fill = COL$treated, alpha = 0.15) +
    ggplot2::geom_line(colour = COL$treated, linewidth = 0.9) +
    ggplot2::geom_point(ggplot2::aes(size = n), colour = COL$treated) +
    ggplot2::scale_size_area(max_size = 4, guide = "none") +
    ggplot2::annotate("text", x = 0, y = Inf, vjust = 1.5, hjust = -0.1, label = "event",
                      size = 3.4, colour = COL$ink2) +
    ggplot2::labs(x = "Years relative to the event", y = paste("Mean", unit),
                  caption = "Raw means of people with the event (not age-adjusted); 95% CI.") +
    theme_app()
}

#' Histogram helpers for the design summary.
plot_event_ages <- function(d) {
  p <- unique(d[d$treated, c("id", "event_age")])
  ggplot2::ggplot(p, ggplot2::aes(event_age)) +
    ggplot2::geom_histogram(binwidth = 2.5, fill = COL$treated, colour = "white", linewidth = 0.6) +
    ggplot2::labs(x = "Age at event (years)", y = "People") + theme_app()
}

#' Main figure: model-implied effect trajectories vs truth and event-study.
plotly_effects <- function(curves, truth_curve, es, show_models, show_ci = TRUE,
                           unit = "") {
  p <- plotly::plot_ly()
  cv <- curves[curves$model %in% show_models, ]
  for (m in intersect(model_info$model, show_models)) {
    x <- cv[cv$model == m, ]
    if (!nrow(x)) next
    col <- model_colours[[m]]
    # split pre/post so the discontinuity is drawn as a jump, not a ramp
    seg <- split(x, x$ts >= 0)
    for (k in names(seg)) {
      s <- seg[[k]]
      if (show_ci && m != "M0")
        p <- plotly::add_ribbons(p, data = s, x = ~ts, ymin = ~lower, ymax = ~upper,
                                 fillcolor = plotly::toRGB(col, 0.12),
                                 line = list(width = 0), legendgroup = m,
                                 showlegend = FALSE, hoverinfo = "skip")
      p <- plotly::add_lines(p, data = s, x = ~ts, y = ~effect, name = model_labels[[m]],
                             legendgroup = m, showlegend = k == "TRUE" || length(seg) == 1,
                             line = list(color = col, width = 2.5),
                             text = ~sprintf("%s<br>%.1f y: %s [%s, %s]", m, ts,
                                             fmt(effect), fmt(lower), fmt(upper)),
                             hoverinfo = "text")
    }
  }
  segT <- split(truth_curve, truth_curve$ts >= 0)
  for (k in names(segT))
    p <- plotly::add_lines(p, data = segT[[k]], x = ~ts, y = ~effect, name = "True effect",
                           legendgroup = "truth", showlegend = k == "TRUE",
                           line = list(color = COL$truth, width = 3, dash = "dash"),
                           text = ~sprintf("Truth<br>%.1f y: %s", ts, fmt(effect)),
                           hoverinfo = "text")
  if (!is.null(es) && nrow(es))
    p <- plotly::add_markers(p, data = es, x = ~ts, y = ~estimate, name = "Event-study estimates",
                             error_y = list(type = "data", symmetric = FALSE,
                                            array = es$upper - es$estimate,
                                            arrayminus = es$estimate - es$lower,
                                            color = "#3E4C59", thickness = 1.2, width = 0),
                             marker = list(color = "#FFFFFF", size = 9,
                                           line = list(color = "#3E4C59", width = 2)),
                             text = ~sprintf("Event study, year %d<br>%s [%s, %s]", rel,
                                             fmt(estimate), fmt(lower), fmt(upper)),
                             hoverinfo = "text")
  plotly::layout(p,
    xaxis = list(title = "Years since the event (negative = before)", zeroline = FALSE,
                 gridcolor = COL$grid),
    yaxis = list(title = paste("Effect of the event,", unit), zeroline = TRUE,
                 zerolinecolor = "#B8C2CC", gridcolor = COL$grid),
    shapes = list(list(type = "line", x0 = 0, x1 = 0, yref = "paper", y0 = 0, y1 = 1,
                       line = list(dash = "dot", color = "#9AA5B1"))),
    legend = list(orientation = "h", y = -0.2),
    hovermode = "closest", margin = list(t = 10),
    font = list(family = "Inter, system-ui, sans-serif", color = COL$ink)
  ) |> plotly::config(displaylogo = FALSE)
}

#' Akaike weights / delta-AIC bar chart.
plot_ic <- function(cmp, crit = c("AIC", "BIC"), short = FALSE) {
  crit <- match.arg(crit)
  dcol <- paste0("d", crit)
  cmp <- cmp[!is.na(cmp[[dcol]]), ]
  labs_use <- if (short) setNames(model_info$model, model_info$model) else model_labels
  cmp$label <- factor(labs_use[cmp$model], rev(labs_use[model_info$model]))
  best <- cmp$model[which.min(cmp[[dcol]])]
  ggplot2::ggplot(cmp, ggplot2::aes(.data[[dcol]], label, fill = model)) +
    ggplot2::geom_col(width = 0.65) +
    ggplot2::geom_text(ggplot2::aes(label = fmt(.data[[dcol]], 1)), hjust = -0.15,
                       size = 3.5, colour = COL$ink2) +
    ggplot2::scale_fill_manual(values = model_colours, guide = "none") +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, if (short) 0.3 else 0.15))) +
    ggplot2::labs(x = paste0("Δ", crit, " (0 = best; > 10 = essentially no support)"),
                  y = NULL, caption = paste("Best by", crit, ":", model_labels[[best]])) +
    theme_app()
}

#' Coefficient forest plot with the DGP analogue marked.
plot_forest <- function(ct, terms, term_labels) {
  x <- ct[ct$term %in% terms, ]
  x$term_lab <- factor(term_labels[x$term], unique(term_labels))
  x$model <- factor(x$model, rev(model_info$model))
  tr <- unique(x[!is.na(x$truth), c("term_lab", "truth")])
  ggplot2::ggplot(x, ggplot2::aes(estimate, model, colour = model)) +
    ggplot2::geom_vline(data = tr, ggplot2::aes(xintercept = truth),
                        linetype = 2, colour = COL$truth) +
    ggplot2::geom_linerange(ggplot2::aes(xmin = lower, xmax = upper), linewidth = 1) +
    ggplot2::geom_point(size = 3, shape = 21, fill = "white", stroke = 1.6) +
    ggplot2::scale_colour_manual(values = model_colours, guide = "none") +
    ggplot2::facet_wrap(~ term_lab, scales = "free_x") +
    ggplot2::labs(x = "Estimate with 95% CI (dashed = DGP value)", y = NULL) +
    theme_app()
}

#' Residuals binned by time relative to the event for each model: systematic
#' departures from 0 reveal a mis-specified effect shape.
plot_resid_eventtime <- function(d, fits, models) {
  dt <- d$treated
  rows <- lapply(models, function(m) {
    if (!is_ok(fits[[m]])) return(NULL)
    r <- resid_std(fits[[m]])[dt]
    rel <- floor(d$event_time[dt])
    agg <- aggregate(r, list(rel = rel), function(z)
      c(m = mean(z), se = sd(z) / sqrt(length(z)), n = length(z)))
    out <- data.frame(model = m, rel = agg$rel, m = agg$x[, "m"], se = agg$x[, "se"],
                      n = agg$x[, "n"])
    out[out$n >= 30, ]   # drop sparse edge bins
  })
  x <- do.call(rbind, rows)
  x$label <- factor(model_labels[x$model], model_labels[model_info$model])
  ggplot2::ggplot(x, ggplot2::aes(rel + 0.5, m, colour = model)) +
    ggplot2::geom_hline(yintercept = 0, colour = "#B8C2CC") +
    ggplot2::geom_vline(xintercept = 0, linetype = 3, colour = COL$ink2) +
    ggplot2::geom_pointrange(ggplot2::aes(ymin = m - 1.96 * se, ymax = m + 1.96 * se),
                             size = 0.35, linewidth = 0.8) +
    ggplot2::geom_line(linewidth = 0.6) +
    ggplot2::scale_colour_manual(values = model_colours, guide = "none") +
    ggplot2::facet_wrap(~ label, nrow = 2) +
    ggplot2::labs(x = "Years relative to the event (bin midpoint)",
                  y = "Mean standardised residual") +
    theme_app(12)
}

plot_resid_fitted <- function(d, m) {
  x <- data.frame(f = fitted_person(m), r = resid_std(m))
  ggplot2::ggplot(x, ggplot2::aes(f, r)) +
    ggplot2::geom_hline(yintercept = 0, colour = "#B8C2CC") +
    ggplot2::geom_point(alpha = 0.25, size = 1, colour = COL$primary) +
    ggplot2::geom_smooth(method = "loess", formula = y ~ x, se = FALSE,
                         colour = COL$post, linewidth = 1) +
    ggplot2::labs(x = "Fitted value (incl. random effects)", y = "Standardised residual") +
    theme_app(12)
}

plot_qq <- function(m) {
  x <- data.frame(r = resid_std(m))
  ggplot2::ggplot(x, ggplot2::aes(sample = r)) +
    ggplot2::stat_qq(alpha = 0.3, size = 1, colour = COL$primary) +
    ggplot2::stat_qq_line(colour = COL$post) +
    ggplot2::labs(x = "Theoretical quantile", y = "Sample quantile") + theme_app(12)
}

#' One person's observed scores with each model's person-specific prediction.
plot_person <- function(d, fits, pid, models, unit = "") {
  rows <- d$id == pid
  dd <- d[rows, ]
  pred <- do.call(rbind, lapply(models, function(m) {
    if (!is_ok(fits[[m]])) return(NULL)
    data.frame(model = m, age = dd$age, fit = fitted_person(fits[[m]])[rows])
  }))
  ev <- unique(dd$event_age[!is.na(dd$event_age)])
  p <- ggplot2::ggplot() +
    { if (length(ev)) ggplot2::geom_vline(xintercept = ev, linetype = 2, colour = COL$post) } +
    ggplot2::geom_line(data = pred, ggplot2::aes(age, fit, colour = model), linewidth = 1) +
    ggplot2::geom_point(data = dd, ggplot2::aes(age, y), size = 3, colour = COL$ink) +
    ggplot2::scale_colour_manual(values = model_colours) +
    ggplot2::labs(x = "Age (years)", y = unit,
                  subtitle = if (length(ev)) sprintf("Event at age %.1f (dashed line)", ev)
                  else "This person never experiences the event") +
    theme_app()
  p
}

#' Estimator comparison: pooled vs RE vs FE vs hybrid.
plot_estimators <- function(ec, truth) {
  ec$truth <- ifelse(ec$term == "post", truth$jump, truth$slope)
  ec$term_lab <- ifelse(ec$term == "post", "post (shift)", "time_since (per year)")
  ec$estimator <- factor(ec$estimator, rev(unique(ec$estimator)))
  tr <- unique(ec[, c("term_lab", "truth")])
  ggplot2::ggplot(ec, ggplot2::aes(estimate, estimator)) +
    ggplot2::geom_vline(data = tr, ggplot2::aes(xintercept = truth), linetype = 2) +
    ggplot2::geom_linerange(ggplot2::aes(xmin = lower, xmax = upper),
                            linewidth = 1, colour = COL$primary) +
    ggplot2::geom_point(size = 3, shape = 21, fill = "white", stroke = 1.6, colour = COL$primary) +
    ggplot2::facet_wrap(~ term_lab, scales = "free_x") +
    ggplot2::labs(x = "Estimate with 95% CI (dashed = DGP value)", y = NULL) +
    theme_app()
}

plot_placebo <- function(pt) {
  pt$term_lab <- ifelse(pt$term == "post", "post (shift)", "time_since (per year)")
  ggplot2::ggplot(pt, ggplot2::aes(estimate, test)) +
    ggplot2::geom_vline(xintercept = 0, linetype = 2) +
    ggplot2::geom_linerange(ggplot2::aes(xmin = lower, xmax = upper),
                            linewidth = 1, colour = COL$pre) +
    ggplot2::geom_point(size = 3, shape = 21, fill = "white", stroke = 1.6, colour = COL$pre) +
    ggplot2::facet_wrap(~ term_lab, scales = "free_x") +
    ggplot2::labs(x = "Placebo estimate with 95% CI (should cover 0)", y = NULL) +
    theme_app()
}

#' Variance decomposition for the "within vs between" explainer.
plot_within_between <- function(d, n_show = 25, unit = "") {
  set.seed(7)
  show <- sample(unique(d$id), n_show)
  dd <- d[d$id %in% show, ]
  pm <- aggregate(y ~ id, dd, mean)
  ord <- as.character(pm$id[order(pm$y)])
  dd$id <- factor(dd$id, ord); pm$id <- factor(pm$id, ord)
  ggplot2::ggplot(dd, ggplot2::aes(id, y)) +
    ggplot2::geom_linerange(data = merge(aggregate(y ~ id, dd, min), aggregate(y ~ id, dd, max), by = "id"),
                            ggplot2::aes(x = id, ymin = y.x, ymax = y.y), inherit.aes = FALSE,
                            colour = "#CBD2D9", linewidth = 2.5) +
    ggplot2::geom_point(colour = COL$treated, alpha = 0.7, size = 1.6) +
    ggplot2::geom_point(data = pm, colour = COL$ink, shape = 95, size = 9) +
    ggplot2::labs(x = "People (sorted by their mean)", y = unit,
                  caption = "Bar = range across waves (within); dash = person mean (between).") +
    theme_app() + ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                                 panel.grid.major.x = ggplot2::element_blank())
}

#' Gallery of the shapes each model can represent.
plot_shapes_gallery <- function() {
  ts <- seq(-3, 7, by = 0.05)
  post <- ts >= 0; tp <- pmax(ts, 0)
  sh <- rbind(
    data.frame(model = "M0", ts = ts, y = 0),
    data.frame(model = "M1", ts = ts, y = post * 1),
    data.frame(model = "M2", ts = ts, y = tp * 0.18),
    data.frame(model = "M3", ts = ts, y = post * 0.8 - tp * 0.08),
    data.frame(model = "M4s", ts = ts, y = post * (1.3 * tp * exp(-tp / 1.5))),
    data.frame(model = "M4e", ts = ts, y = post * (0.3 + 0.9 * exp(-0.6 * tp))),
    rbind(data.frame(model = "M5", ts = ts, y = post * (0.5 + 0.08 * tp), ea = "young at event"),
          data.frame(model = "M5", ts = ts, y = post * (1.1 + 0.02 * tp), ea = "old at event"))[, 1:3]
  )
  sh$grp <- paste(sh$model, c(rep(1, nrow(sh) - 2 * length(ts)), rep(2:3, each = length(ts))))
  sh$seg <- paste(sh$grp, sh$ts >= 0)
  short_lab <- setNames(paste0(model_info$model, "\n", model_info$name), model_info$model)
  sh$label <- factor(short_lab[sh$model], short_lab[model_info$model])
  ggplot2::ggplot(sh, ggplot2::aes(ts, y, group = seg, colour = model)) +
    ggplot2::geom_hline(yintercept = 0, colour = "#CBD2D9") +
    ggplot2::geom_vline(xintercept = 0, linetype = 3, colour = COL$ink2) +
    ggplot2::geom_line(linewidth = 1.3) +
    ggplot2::scale_colour_manual(values = model_colours, guide = "none") +
    ggplot2::facet_wrap(~ label, nrow = 2) +
    ggplot2::labs(x = "Years since event", y = "Effect",
                  caption = "Illustrative shapes. M5: two event ages, two lines.") +
    theme_app(11) + ggplot2::theme(axis.text.y = ggplot2::element_blank(),
                                   strip.text = ggplot2::element_text(size = 9))
}

#' Monte Carlo plots
plot_mc_estimates <- function(mc, term) {
  e <- mc$estimates[mc$estimates$term == term, ]
  e$label <- factor(model_labels[e$model], model_labels[model_info$model])
  ggplot2::ggplot(e, ggplot2::aes(estimate, fill = model)) +
    ggplot2::geom_histogram(bins = 25, colour = "white", linewidth = 0.4) +
    ggplot2::geom_vline(ggplot2::aes(xintercept = truth), linetype = 2) +
    ggplot2::scale_fill_manual(values = model_colours, guide = "none") +
    ggplot2::facet_wrap(~ label, nrow = 1, scales = "free_x") +
    ggplot2::labs(x = paste("Estimate of", term, "(dashed = DGP value)"), y = "Replications") +
    theme_app(12)
}

plot_mc_selection <- function(mc) {
  s <- mc$selection
  x <- rbind(data.frame(crit = "AIC", model = s$AIC), data.frame(crit = "BIC", model = s$BIC))
  x <- as.data.frame(table(crit = x$crit, model = factor(x$model, model_info$model)))
  x$share <- x$Freq / nrow(s)
  ggplot2::ggplot(x, ggplot2::aes(model, share, fill = model)) +
    ggplot2::geom_col(width = 0.7) +
    ggplot2::geom_text(ggplot2::aes(label = ifelse(share > 0, scales::percent(share, 1), "")),
                       vjust = -0.4, size = 3.4, colour = COL$ink2) +
    ggplot2::scale_fill_manual(values = model_colours, guide = "none") +
    ggplot2::scale_y_continuous(labels = scales::percent, expand = ggplot2::expansion(mult = c(0, 0.12))) +
    ggplot2::facet_wrap(~ crit) +
    ggplot2::labs(x = NULL, y = "Share of replications selected") + theme_app(12)
}

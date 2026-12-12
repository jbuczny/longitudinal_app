# =============================================================================
# EventScope -- how do life events change people?
# A teaching & demonstration app for observed-variable longitudinal models of
# event effects (sudden shift, gradual change, fading, moderation by age).
#
# Run with:  shiny::runApp()   (from this folder)
# =============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(bslib)
  library(ggplot2)
  library(plotly)
  library(DT)
  library(nlme)
  library(mgcv)
})

for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f, local = TRUE, encoding = "UTF-8")

options(shiny.useragg = TRUE)

# ---- helpers -------------------------------------------------------------------

`%||%` <- function(a, b) if (is.null(a)) b else a

nice_step <- function(x) signif(x / 100, 1)

#' Effect sliders are expressed in raw outcome units, with ranges scaled to the
#' outcome's between-person SD so every outcome gets sensible limits.
effect_slider_args <- function(key, preset) {
  r <- effect_slider_spec[[key]] * preset$sd_int
  list(min = r[1], max = r[2], step = nice_step(diff(r)), value = preset[[key]])
}
variance_slider_args <- function(key, preset) {
  base <- switch(key,
    sd_int = preset$sd_int * 2,
    sd_age = max(preset$sd_age * 3, preset$sd_int * 0.3),
    sd_eps = preset$sd_eps * 3)
  list(min = 0, max = signif(base, 2), step = nice_step(base), value = preset[[key]])
}

effect_labels <- c(
  age_slope = "Age slope (per decade)",
  jump      = "Shift at event: permanent part δ",
  slope     = "Gradual change per year β",
  transient = "Transient part A (fades with half-life)",
  half_life = "Half-life of transient part (years)",
  mod_jump  = "Shift × event age (per decade)",
  mod_slope = "Change/yr × event age (per decade)",
  anticip   = "Anticipation (year before event)",
  sd_effect = "SD of person-specific reaction"
)
variance_labels <- c(sd_int = "Between-person SD (intercept)",
                     sd_age = "SD of person-specific age slopes",
                     sd_eps = "Within-person residual SD")

slider_from <- function(id, label, a) sliderInput(id, label, min = a$min, max = a$max,
                                                  value = a$value, step = a$step, ticks = FALSE)

with_tip <- function(label, tip) {
  tagList(label, tooltip(icon("circle-info", class = "text-muted small"), tip))
}

info_card <- function(title, ...) {
  card(class = "border-0 bg-light-subtle", card_body(class = "small", h6(title), ...))
}

dt_table <- function(df, digits = 3, page = FALSE, ...) {
  num <- vapply(df, is.numeric, logical(1))
  df[num] <- lapply(df[num], function(x) round(x, digits))
  datatable(df, rownames = FALSE, class = "compact stripe hover",
            options = list(dom = if (page) "tip" else "t", paging = page, pageLength = 10,
                           ordering = TRUE, scrollX = TRUE), ...)
}

default <- outcome_presets$consc
model_choices <- setNames(model_info$model, model_labels)  # label -> code

# ---- UI --------------------------------------------------------------------------

theme <- bs_theme(
  version = 5, preset = "shiny",
  primary = "#1D4E89", secondary = "#5F6B7A", success = "#00876C",
  info = "#257DE0", warning = "#C98A00", danger = "#C2383A",
  base_font = font_google("Inter", local = FALSE),
  heading_font = font_google("Inter", local = FALSE),
  code_font = font_google("JetBrains Mono", local = FALSE),
  "card-border-radius" = "0.75rem"
) |>
  bs_add_rules("
    .navbar-brand { font-weight: 700; letter-spacing: .2px; }
    .bslib-value-box .value-box-title { font-size: .85rem; text-transform: uppercase;
       letter-spacing: .04em; opacity: .85; }
    .bslib-value-box .value-box-value { font-size: 1.6rem; font-weight: 700; }
    .card-header { font-weight: 600; background: transparent; }
    .sidebar .accordion-button { font-weight: 600; font-size: .92rem; }
    .irs--shiny .irs-bar { background: #1D4E89; border-color: #1D4E89; }
    .irs--shiny .irs-single { background: #1D4E89; }
    .form-label, .control-label { font-size: .86rem; }
    .lead-sm { font-size: .95rem; color: #5F6B7A; }
    table.dataTable td, table.dataTable th { font-size: .86rem; white-space: nowrap; }
    .eq { font-size: .92rem; }
    .badge-pass { background: #00876C; } .badge-fail { background: #C2383A; }
  ")

sidebar_ui <- sidebar(
  width = 340, open = "desktop",
  selectInput("outcome", "Outcome",
              choices = setNames(names(outcome_presets),
                                 vapply(outcome_presets, `[[`, "", "label"))),
  uiOutput("event_badge"),
  actionButton("go", "Simulate & fit models", icon = icon("play"),
               class = "btn-primary w-100"),
  accordion(
    open = "True effects (data-generating process)", multiple = TRUE,
    accordion_panel(
      "Sample design", icon = icon("users"),
      sliderInput("n", "People", 50, 1000, 300, step = 50, ticks = FALSE),
      sliderInput("waves", "Annual waves", 4, 12, 8, ticks = FALSE),
      sliderInput("age_range", "Age at first wave", 18, 75, c(20, 65), ticks = FALSE),
      sliderInput("p_event", with_tip("Share experiencing the event",
                  "Before selection. Set to 100% to see what happens without a control group."),
                  0.1, 1, 0.6, step = 0.05, ticks = FALSE),
      numericInput("seed", "Random seed", 2026, min = 1, step = 1)
    ),
    accordion_panel(
      "True effects (data-generating process)", icon = icon("sliders"),
      lapply(c("age_slope", "jump", "slope", "transient"), function(k)
        slider_from(k, effect_labels[[k]], effect_slider_args(k, default))),
      sliderInput("half_life", effect_labels[["half_life"]], 0.25, 6, default$half_life,
                  step = 0.25, ticks = FALSE),
      lapply(c("mod_jump", "mod_slope", "anticip", "sd_effect"), function(k)
        slider_from(k, effect_labels[[k]], effect_slider_args(k, default))),
      sliderInput("selection", with_tip("Selection into the event",
                  "Log-odds change of experiencing the event per SD of a person's stable level. Creates between-person confounding."),
                  -1.5, 1.5, default$selection, step = 0.1, ticks = FALSE),
      actionLink("reset", "Reset to outcome defaults", icon = icon("rotate-left"))
    ),
    accordion_panel(
      "Variance & noise", icon = icon("wave-square"),
      lapply(names(variance_labels), function(k)
        slider_from(k, variance_labels[[k]], variance_slider_args(k, default))),
      sliderInput("rho", "AR(1) autocorrelation of residuals", 0, 0.8, 0, step = 0.05,
                  ticks = FALSE)
    ),
    accordion_panel(
      "Model options", icon = icon("gear"),
      checkboxInput("random_slope", "Random age slopes", TRUE),
      checkboxInput("ar1", "Model AR(1) residuals", FALSE),
      checkboxInput("anticipation", "Add anticipation term (pre)", FALSE),
      sliderInput("k", "Spline basis size (M4s)", 4, 10, 6, ticks = FALSE)
    )
  ),
  div(class = "small text-muted",
      "All data are simulated. Effects are in raw outcome units; slopes are per year.")
)

overview_ui <- nav_panel(
  "Overview", icon = icon("gauge"),
  layout_columns(
    fill = FALSE, col_widths = c(3, 3, 3, 3),
    value_box(tagList(icon("users"), " Sample"), textOutput("vb_n"), 
              theme = "primary", p(textOutput("vb_n_sub", inline = TRUE))),
    value_box(tagList(icon("bolt"), " Experienced the event"), textOutput("vb_event"), 
              theme = value_box_theme(bg = "#E8F1FB", fg = "#0F2A4A"),
              p(textOutput("vb_event_sub", inline = TRUE))),
    value_box(tagList(icon("trophy"), " Best model (AIC)"), textOutput("vb_best"), 
              theme = value_box_theme(bg = "#E6F6F1", fg = "#0B4D3E"),
              p(textOutput("vb_best_sub", inline = TRUE))),
    value_box(tagList(icon("crosshairs"), " Effect after 2 years"), textOutput("vb_eff"), 
              theme = value_box_theme(bg = "#FDF3E1", fg = "#5A3E00"),
              p(textOutput("vb_eff_sub", inline = TRUE)))
  ),
  layout_columns(
    col_widths = c(9, 3),
    card(
      full_screen = TRUE, min_height = 560,
      card_header("How does the event change the outcome? True vs. model-implied trajectories"),
      layout_sidebar(
        fillable = TRUE,
        sidebar = sidebar(
          position = "right", width = 230, open = TRUE, bg = "#F7F9FB",
          checkboxGroupInput("show_models", "Models", choices = model_choices,
                             selected = c("M1", "M3", "M4s", "M4e")),
          checkboxInput("show_ci", "95% confidence bands", TRUE),
          checkboxInput("show_es", "Event-study estimates", TRUE),
          sliderInput("eval_ea", "Event age for M5 and truth", 25, 70, 45, ticks = FALSE)
        ),
        plotlyOutput("effect_plot", height = "470px")
      ),
      card_footer(class = "small text-muted",
        "Dashed black = the truth you set. White dots = a model-free, within-person event-study estimate per year relative to the event (reference: never-treated and \u2265 4 years before).")
    ),
    layout_columns(
      col_widths = 12,
      card(card_header("Reading this plot"),
           card_body(class = "small",
             p("Each coloured line is what one model says the event does, averaged over people.",
               "A good model tracks the dashed truth and the event-study dots."),
             p(strong("Straight-line models"), "(M1–M3) cannot follow a fading reaction;",
               strong("M4"), "can. Change the", em("Transient part"), "slider to see this."),
             p("Try the ", strong("Height"), " outcome: every line should hug zero.")
           )),
      card(card_header("Model support"), plotOutput("ic_mini", height = "230px"))
    )
  )
)

data_ui <- nav_panel(
  "Data & time coding", icon = icon("table"),
  layout_columns(
    col_widths = c(7, 5),
    card(full_screen = TRUE, card_header("Individual trajectories on the age scale"),
         plotOutput("spaghetti", height = "380px")),
    card(full_screen = TRUE, card_header("Raw means around the event"),
         plotOutput("raw_event", height = "380px"))
  ),
  layout_columns(
    col_widths = c(4, 8),
    card(card_header("Who experiences the event, and when?"),
         plotOutput("event_ages", height = "250px"),
         tableOutput("design_table")),
    card(
      full_screen = TRUE,
      card_header(class = "d-flex justify-content-between align-items-center",
                  "Time coding for one person",
                  div(class = "d-flex gap-2",
                      selectizeInput("pid", NULL, choices = NULL, width = "140px"),
                      actionButton("rand_pid", "Random treated person", icon = icon("shuffle"),
                                   class = "btn-sm btn-outline-primary"))),
      DTOutput("person_table"),
      card_footer(class = "small text-muted",
                  "These columns are all the models need. See ", em("Learn → Time coding"), ".",
                  downloadLink("dl_data", "Download the full simulated data (CSV)"))
    )
  )
)

models_ui <- nav_panel(
  "Model comparison", icon = icon("scale-balanced"),
  layout_columns(
    col_widths = c(5, 7),
    card(card_header("The candidate models"),
         withMathJax(div(class = "eq", uiOutput("equations")))),
    card(full_screen = TRUE,
         card_header(class = "d-flex justify-content-between align-items-center",
                     "Information criteria",
                     radioButtons("ic", NULL, c("AIC", "BIC"), inline = TRUE)),
         plotOutput("ic_plot", height = "300px"),
         DTOutput("cmp_table"))
  ),
  layout_columns(
    col_widths = c(7, 5),
    card(card_header("Likelihood-ratio tests of nested models (ML)"), DTOutput("lrt_table")),
    info_card("How to compare", explain_comparison)
  )
)

recovery_ui <- nav_panel(
  "Parameter recovery", icon = icon("bullseye"),
  layout_columns(
    col_widths = c(7, 5),
    card(full_screen = TRUE, card_header("Coefficients vs. the data-generating values"),
         plotOutput("forest", height = "430px"),
         card_footer(class = "small text-muted",
           "Dashed = the DGP analogue of the coefficient. It is the right target only if the model's shape matches the truth: e.g. M3's `post` absorbs a fading reaction, so it misses δ when A ≠ 0.")),
    card(full_screen = TRUE, card_header("Effect at selected times after the event"),
         sliderInput("eval_times", "Years since event", 0, 8, c(0.5, 4), step = 0.5,
                     ticks = FALSE),
         DTOutput("effect_table"),
         card_footer(class = "small text-muted",
                     "Error = estimate − truth. ✓ = the 95% CI covers the truth."))
  ),
  card(full_screen = TRUE, card_header("All fixed effects"), DTOutput("coef_table"))
)

diag_ui <- nav_panel(
  "Diagnostics", icon = icon("stethoscope"),
  card(full_screen = TRUE,
       card_header("Residuals by time relative to the event: patterns reveal the wrong shape"),
       plotOutput("resid_event", height = "420px"),
       card_footer(class = "small text-muted",
         "Mean standardised residual per one-year bin among people with the event. Under a correct model the points scatter around 0. M0 typically shows the whole missed effect; straight-line models show a U or wave when the reaction fades.")),
  layout_columns(
    col_widths = c(4, 4, 4),
    card(card_header(class = "d-flex justify-content-between align-items-center",
                     "Residuals vs. fitted",
                     selectInput("diag_model", NULL, model_choices, "M3", width = "240px")),
         plotOutput("resid_fitted", height = "300px")),
    card(card_header("Normal Q–Q plot"), plotOutput("qq", height = "300px")),
    card(card_header(class = "d-flex justify-content-between align-items-center",
                     "One person's fitted trajectories",
                     actionButton("rand_pid2", NULL, icon = icon("shuffle"),
                                  class = "btn-sm btn-outline-primary")),
         plotOutput("person_plot", height = "300px"))
  )
)

robust_ui <- nav_panel(
  "Robustness & sanity", icon = icon("shield-halved"),
  layout_columns(
    col_widths = c(7, 5),
    card(full_screen = TRUE,
         card_header("Negative-control outcome: adult height for the same people and events"),
         uiOutput("nc_verdict"),
         DTOutput("nc_table"),
         card_footer(class = "small text-muted",
           "Every model is refitted to height (true effects all zero). LRT vs. M0. A sound analysis prefers M0 and finds no event effect.")),
    info_card("Why placebo and negative controls?", explain_placebo)
  ),
  layout_columns(
    col_widths = c(6, 6),
    card(full_screen = TRUE,
         card_header("Within vs. between: four estimators of the M3 effects"),
         plotOutput("estimators", height = "300px"),
         card_footer(class = "small text-muted",
           "Increase ", em("Selection into the event"), " to see pooled OLS go astray, while the within-person (fixed-effects) and hybrid estimators stay on target.")),
    card(full_screen = TRUE,
         card_header(class = "d-flex justify-content-between align-items-center",
                     "Placebo tests",
                     sliderInput("placebo_shift", NULL, 1, 4, 2, step = 0.5, width = "180px",
                                 post = " y earlier", ticks = FALSE)),
         plotOutput("placebo", height = "300px"),
         card_footer(class = "small text-muted",
           "Set ", em("Anticipation"), " to a non-zero value and the fake-timing test lights up."))
  )
)

mc_ui <- nav_panel(
  "Simulation study", icon = icon("dice"),
  layout_columns(
    col_widths = c(4, 8),
    card(card_header("Repeat simulate → fit"),
         explain_mc,
         sliderInput("reps", "Replications", 10, 200, 40, step = 10, ticks = FALSE),
         actionButton("run_mc", "Run simulation study", icon = icon("play"),
                      class = "btn-primary w-100"),
         p(class = "small text-muted mt-2",
           "Uses the current sidebar settings and the linear models (M0–M3, M5) for speed. ",
           "About 1 s per replication with 300 people.")),
    card(full_screen = TRUE, card_header("Operating characteristics"),
         DTOutput("mc_table"),
         p(class = "small text-muted",
           "Truth = the DGP analogue of each coefficient. When the model's shape is wrong (e.g. a fading reaction fitted with straight lines), bias and 'rejections' reflect mis-specification, not chance."),
         plotOutput("mc_select", height = "240px"))
  ),
  layout_columns(
    col_widths = c(6, 6),
    card(full_screen = TRUE, card_header("Sampling distribution: post"),
         plotOutput("mc_post", height = "260px")),
    card(full_screen = TRUE, card_header("Sampling distribution: time_since"),
         plotOutput("mc_ts", height = "260px"))
  )
)

learn_ui <- nav_panel(
  "Learn", icon = icon("graduation-cap"),
  layout_columns(
    col_widths = c(6, 6),
    accordion(
      open = "Within- vs. between-person",
      accordion_panel("Within- vs. between-person", icon = icon("people-arrows"),
                      explain_within_between, plotOutput("wb_plot", height = "260px"),
                      textOutput("icc_text")),
      accordion_panel("Random effects", icon = icon("shuffle"), explain_random_effects),
      accordion_panel("Time coding", icon = icon("clock"), explain_time_coding),
      accordion_panel("Identification: age vs. time since event", icon = icon("link"),
                      explain_identification)
    ),
    accordion(
      open = "Piecewise, discontinuity and non-linear change",
      accordion_panel("Piecewise, discontinuity and non-linear change",
                      icon = icon("chart-line"), explain_piecewise,
                      plotOutput("shapes", height = "330px")),
      accordion_panel("Model comparison: AIC, BIC, LRT", icon = icon("scale-balanced"),
                      explain_comparison),
      accordion_panel("Placebo & negative controls", icon = icon("shield-halved"),
                      explain_placebo)
    )
  )
)

ui <- page_navbar(
  title = tags$span(icon("timeline"), " EventScope",
                    tags$small(class = "ms-2 fw-normal opacity-75 d-none d-xxl-inline",
                               "longitudinal models of life-event effects")),
  window_title = "EventScope: longitudinal event models",
  theme = theme, fillable = FALSE, sidebar = sidebar_ui,
  bg = "#0F2A4A", inverse = TRUE,
  overview_ui, data_ui, models_ui, recovery_ui, diag_ui, robust_ui, mc_ui, learn_ui
)

# ---- server ------------------------------------------------------------------

server <- function(input, output, session) {

  preset <- reactive(outcome_presets[[input$outcome]])

  apply_preset <- function(p) {
    for (k in names(effect_slider_spec)) {
      a <- effect_slider_args(k, p)
      updateSliderInput(session, k, min = a$min, max = a$max, step = a$step, value = a$value)
    }
    for (k in names(variance_labels)) {
      a <- variance_slider_args(k, p)
      updateSliderInput(session, k, min = a$min, max = a$max, step = a$step, value = a$value)
    }
    updateSliderInput(session, "half_life", value = p$half_life)
    updateSliderInput(session, "selection", value = p$selection)
  }

  # Parameters that generate the data. Switching outcome applies its preset
  # directly (slider updates arrive one flush later); the button reads sliders.
  params <- reactiveVal(NULL)

  design_from_inputs <- function() list(
    n_persons = input$n, n_waves = input$waves, age_range = input$age_range,
    p_event = input$p_event, rho = input$rho, seed = input$seed)

  observeEvent(input$outcome, {
    p <- preset()
    apply_preset(p)
    params(c(design_from_inputs(), list(truth = p, outcome = input$outcome)))
  })
  observeEvent(input$reset, apply_preset(preset()))

  observeEvent(input$go, {
    truth <- preset()
    for (k in c(names(effect_slider_spec), names(variance_labels), "half_life", "selection"))
      truth[[k]] <- input[[k]]
    params(c(design_from_inputs(), list(truth = truth, outcome = input$outcome)))
  })

  sim <- reactive({
    p <- req(params())
    args <- p[c("n_persons", "n_waves", "age_range", "p_event", "rho", "seed", "truth")]
    shiny::validate(shiny::need(sum(p$truth$sd_int, p$truth$sd_eps) > 0, "Variances must not all be 0."))
    do.call(simulate_panel, args)
  })
  truth <- reactive(attr(sim(), "truth"))
  unit  <- reactive(params()$truth$unit)

  fit_opts <- reactive(list(random_slope = input$random_slope, ar1 = input$ar1,
                            anticipation = input$anticipation, k = input$k))

  fits <- reactive({
    d <- sim(); o <- fit_opts()
    withProgress(message = "Fitting 7 models…", value = 0.3, {
      do.call(fit_all_models, c(list(data = d), o))
    })
  })

  cmp <- reactive(compare_models(fits(), nrow(sim())))
  ct  <- reactive(coef_table(fits(), truth()))
  ea_c_eval <- reactive(((input$eval_ea %||% 45) - EVENT_AGE_CENTER) / 10)
  ea_c_mean <- reactive(mean(unique(sim()[sim()$treated, c("id", "event_age_c")])$event_age_c))

  ts_grid <- reactive({
    mx <- max(sim()$time_since)
    sort(unique(c(seq(-3, -0.001, length.out = 30), seq(0, mx, length.out = 120))))
  })

  curves <- reactive(all_effect_curves(fits(), ts_grid(), ea_c_eval()))
  truth_curve <- reactive(data.frame(ts = ts_grid(),
                                     effect = true_effect(truth(), ts_grid(), ea_c_eval())))
  es <- reactive(event_study(sim()))

  # ---- header / value boxes ----
  output$event_badge <- renderUI({
    p <- preset()
    div(class = "small mb-1",
        span(class = "badge text-bg-light border", icon("bolt"), " Event: ", p$event),
        if (input$outcome == "height")
          span(class = "badge text-bg-warning ms-1", "Negative control: true effects = 0"))
  })

  output$vb_n <- renderText(sprintf("%d people", length(unique(sim()$id))))
  output$vb_n_sub <- renderText(sprintf("%d observations over %d annual waves",
                                        nrow(sim()), max(sim()$wave) + 1))
  output$vb_event <- renderText({
    d <- sim(); sprintf("%.0f%%", 100 * mean(tapply(d$treated, d$id, any)))
  })
  output$vb_event_sub <- renderText(sprintf("Event: %s", params()$truth$event))
  output$vb_best <- renderText({
    c <- cmp(); c$model[which.min(c$AIC)]
  })
  output$vb_best_sub <- renderText({
    c <- cmp(); b <- c$model[which.min(c$AIC)]
    sprintf("%s · weight %.0f%% · BIC prefers %s",
            model_info$name[model_info$model == b], 100 * c$weight[c$model == b],
            c$model[which.min(c$BIC)])
  })
  output$vb_eff <- renderText({
    c <- cmp(); b <- c$model[which.min(c$AIC)]
    e <- effect_curve(fits()[[b]], b, 2, ea_c_mean())
    fmt(e$effect)
  })
  output$vb_eff_sub <- renderText({
    sprintf("best model; truth = %s %s", fmt(true_effect(truth(), 2, ea_c_mean())), unit())
  })

  # ---- overview ----
  output$effect_plot <- renderPlotly({
    plotly_effects(curves(), truth_curve(), if (isTRUE(input$show_es)) es(),
                   input$show_models, input$show_ci, unit())
  })
  output$ic_mini <- renderPlot(plot_ic(cmp(), "AIC", short = TRUE) + theme_app(11), res = 96)

  # ---- data tab ----
  output$spaghetti <- renderPlot(plot_spaghetti(sim(), 30, unit()), res = 96)
  output$raw_event <- renderPlot(plot_event_time_raw(sim(), unit()), res = 96)
  output$event_ages <- renderPlot(plot_event_ages(sim()), res = 96)
  output$design_table <- renderTable({
    d <- sim(); per <- d[d$wave == 0, ]
    data.frame(
      Quantity = c("People with event", "Never-treated controls", "Mean age at event",
                   "Mean baseline outcome: event vs. none"),
      Value = c(sum(per$treated), sum(!per$treated),
                fmt(mean(per$event_age, na.rm = TRUE), 1),
                sprintf("%s vs. %s", fmt(mean(per$y[per$treated])), fmt(mean(per$y[!per$treated])))))
  }, striped = TRUE, spacing = "s", width = "100%")

  observe({
    d <- sim()
    ids <- levels(d$id)
    first_t <- as.character(d$id[d$treated][1])
    updateSelectizeInput(session, "pid", choices = ids, selected = first_t, server = TRUE)
  })
  observeEvent(c(input$rand_pid, input$rand_pid2), {
    d <- sim()
    updateSelectizeInput(session, "pid", selected = as.character(sample(unique(d$id[d$treated]), 1)),
                         choices = levels(d$id), server = TRUE)
  }, ignoreInit = TRUE)

  output$person_table <- renderDT({
    d <- sim(); req(input$pid)
    x <- d[d$id == input$pid, c("wave", "age", "age_c", "pre", "post", "time_since",
                                "event_age_c", "y")]
    dt_table(x, digits = 2)
  })
  output$dl_data <- downloadHandler(
    filename = function() sprintf("eventscope_%s_seed%d.csv", params()$outcome, params()$seed),
    content = function(file) write.csv(sim(), file, row.names = FALSE)
  )

  # ---- model comparison ----
  output$equations <- renderUI({
    pre <- if (input$anticipation) " + \\phi\\,\\text{pre}_{it}" else ""
    eqs <- c(
      M0 = "y_{it} = b_{0i} + b_{1i}\\,\\text{age}_{it} + e_{it}",
      M1 = paste0("\\ldots + \\delta\\,\\text{post}_{it}", pre),
      M2 = paste0("\\ldots + \\beta\\,\\text{ts}_{it}", pre),
      M3 = paste0("\\ldots + \\delta\\,\\text{post}_{it} + \\beta\\,\\text{ts}_{it}", pre),
      M4s = paste0("\\ldots + \\text{post}_{it}\\, f(\\text{ts}_{it})", pre),
      M4e = paste0("\\ldots + \\text{post}_{it}\\,(c + a\\,e^{-k\\,\\text{ts}_{it}})", pre),
      M5 = paste0("\\ldots + (\\delta + \\gamma_\\delta\\,\\text{ea}_i)\\text{post}_{it} + (\\beta + \\gamma_\\beta\\,\\text{ea}_i)\\text{ts}_{it}", pre)
    )
    rs <- if (input$random_slope) "b_{0i} = \\gamma_{00} + u_{0i},\\; b_{1i} = \\gamma_{10} + u_{1i}" else
      "b_{0i} = \\gamma_{00} + u_{0i},\\; b_{1i} = \\gamma_{10}"
    withMathJax(
      lapply(names(eqs), function(m) div(class = "mb-2",
        span(class = "badge me-2", style = sprintf("background:%s", model_colours[[m]]), m),
        strong(model_info$name[model_info$model == m]),
        div(sprintf("\\(%s\\)", eqs[[m]])))),
      hr(),
      div(class = "small text-muted",
          sprintf("\\(%s\\); \\(e_{it} \\sim N(0, \\sigma^2)\\)%s. ts = time since event, ea = centred event age; f = penalised cubic regression spline; \\(k\\) estimated on the log scale.",
                  rs, if (input$ar1) " with AR(1) correlation" else ""))
    )
  })

  output$ic_plot <- renderPlot(plot_ic(cmp(), input$ic), res = 96)
  output$cmp_table <- renderDT({
    c <- cmp()
    x <- data.frame(Model = c$model, Name = c$name, df = c$df, logLik = c$logLik,
                    AIC = c$AIC, `ΔAIC` = c$dAIC, `Akaike weight` = c$weight,
                    BIC = c$BIC, `ΔBIC` = c$dBIC, `Residual SD` = c$sigma,
                    Note = c$note, check.names = FALSE)
    dt_table(x, 2) |>
      formatPercentage("Akaike weight", 1) |>
      formatStyle("Model", color = styleEqual(model_info$model, model_info$colour),
                  fontWeight = "bold") |>
      formatStyle("ΔAIC", background = styleInterval(c(2, 10), c("#E6F6F1", "#FDF3E1", "white")))
  })
  output$lrt_table <- renderDT({
    l <- lrt_table(fits()); req(l)
    names(l) <- c("Comparison", "Question", "χ²", "df", "p")
    l$p <- fmt_p(l$p)
    dt_table(l, 2)
  })

  # ---- recovery ----
  output$forest <- renderPlot({
    lab <- c(age_c = "Age slope (per decade)", bage = "Age slope (per decade)",
             post = "Shift (post)", c = "Shift (post)",
             time_since = "Change per year (time_since)", a = "Transient part (M4e: a)",
             half_life = "Half-life (M4e, years)",
             `post:event_age_c` = "Shift × event age", pre = "Anticipation (pre)")
    x <- ct()
    x$term[x$term == "bage"] <- "age_c"; x$term[x$term == "c"] <- "post"
    x$term[x$term == "bpre"] <- "pre"
    plot_forest(x, intersect(names(lab), unique(x$term)), lab)
  }, res = 96)

  output$effect_table <- renderDT({
    times <- unique(input$eval_times)
    ea <- ea_c_mean()
    rows <- lapply(model_info$model, function(m) {
      e <- effect_curve(fits()[[m]], m, times, ea)
      tr <- true_effect(truth(), times, ea)
      data.frame(Model = m, `Years since` = times, Estimate = e$effect,
                 `95% CI` = sprintf("[%s, %s]", fmt(e$lower), fmt(e$upper)),
                 Truth = tr, Error = e$effect - tr,
                 Covers = ifelse(tr >= e$lower - 1e-9 & tr <= e$upper + 1e-9, "✓", "✗"),
                 check.names = FALSE)
    })
    x <- do.call(rbind, rows)
    dt_table(x, 2, page = FALSE) |>
      formatStyle("Model", color = styleEqual(model_info$model, model_info$colour), fontWeight = "bold") |>
      formatStyle("Covers", color = styleEqual(c("✓", "✗"), c("#00876C", "#C2383A")),
                  fontWeight = "bold")
  })

  output$coef_table <- renderDT({
    x <- ct()
    x$covered <- ifelse(is.na(x$covered), "", ifelse(x$covered, "✓", "✗"))
    names(x) <- c("Model", "Term", "Estimate", "SE", "Lower", "Upper", "DGP value", "CI covers")
    dt_table(x, 3, page = TRUE) |>
      formatStyle("Model", color = styleEqual(model_info$model, model_info$colour), fontWeight = "bold")
  })

  # ---- diagnostics ----
  output$resid_event <- renderPlot(plot_resid_eventtime(sim(), fits(), model_info$model), res = 96)
  output$resid_fitted <- renderPlot({
    m <- fits()[[input$diag_model]]; shiny::validate(shiny::need(is_ok(m), "Model did not converge."))
    plot_resid_fitted(sim(), m)
  }, res = 96)
  output$qq <- renderPlot({
    m <- fits()[[input$diag_model]]; shiny::validate(shiny::need(is_ok(m), "Model did not converge."))
    plot_qq(m)
  }, res = 96)
  output$person_plot <- renderPlot({
    req(input$pid)
    plot_person(sim(), fits(), input$pid, c("M0", "M1", "M3", "M4e"), unit()) +
      theme_app(11) + theme(legend.text = element_text(size = 9))
  }, res = 96)

  # ---- robustness ----
  nc_fits <- reactive({
    withProgress(message = "Fitting models to the negative control…", value = 0.3,
                 do.call(fit_all_models, c(list(data = sim(), outcome = "y_nc"), fit_opts())))
  })
  nc_summary <- reactive({
    f <- nc_fits(); c <- compare_models(f, nrow(sim()))
    l0 <- logLik(lme_part(f$M0))
    rows <- lapply(model_info$model, function(m) {
      cf <- tidy_fixef(f[[m]], m)
      pick <- function(t) { r <- cf[cf$term == t, ]; if (nrow(r)) sprintf("%s [%s, %s]", fmt(r$estimate), fmt(r$lower), fmt(r$upper)) else "" }
      cover0 <- function(t) { r <- cf[cf$term == t, ]; if (nrow(r)) r$lower <= 0 & r$upper >= 0 else TRUE }
      ll <- if (is_ok(f[[m]])) logLik(lme_part(f[[m]])) else NA
      ddf <- if (is_ok(f[[m]])) attr(ll, "df") - attr(l0, "df") else NA
      p <- if (m == "M0" || !is_ok(f[[m]])) NA else
        pchisq(max(0, 2 * (as.numeric(ll) - as.numeric(l0))), ddf, lower.tail = FALSE)
      data.frame(Model = m, `ΔBIC` = c$dBIC[c$model == m], `ΔAIC` = c$dAIC[c$model == m],
                 `LRT p vs M0` = p, post = pick(ifelse(m == "M4e", "c", "post")),
                 time_since = pick("time_since"),
                 ok = cover0("post") && cover0("time_since") && cover0("c") &&
                   (is.na(p) || p >= 0.05),
                 check.names = FALSE)
    })
    do.call(rbind, rows)
  })
  output$nc_verdict <- renderUI({
    s <- nc_summary()
    best <- s$Model[which.min(s[["ΔBIC"]])]
    n_ok <- sum(s$ok)
    cls <- if (best == "M0" && n_ok == nrow(s)) "success" else "warning"
    div(class = sprintf("alert alert-%s py-2 small mb-2", cls),
        icon(if (cls == "success") "circle-check" else "triangle-exclamation"),
        sprintf(" BIC prefers %s. %d of %d models show no event effect on height (95%% CIs cover 0, LRT p ≥ .05).",
                best, n_ok, nrow(s)),
        if (cls == "warning") " Expect about 1 in 20 such checks to fail by chance alone.")
  })
  output$nc_table <- renderDT({
    s <- nc_summary()
    s$`LRT p vs M0` <- fmt_p(s$`LRT p vs M0`)
    s$ok <- ifelse(s$ok, "✓ passes", "✗ effect found")
    names(s)[names(s) == "ok"] <- "Sanity"
    dt_table(s, 1) |>
      formatStyle("Model", color = styleEqual(model_info$model, model_info$colour), fontWeight = "bold") |>
      formatStyle("Sanity", color = styleEqual(c("✓ passes", "✗ effect found"),
                                               c("#00876C", "#C2383A")), fontWeight = "bold")
  })
  output$estimators <- renderPlot(plot_estimators(estimator_comparison(sim()), truth()), res = 96)
  output$placebo <- renderPlot({
    pt <- placebo_tests(sim(), shift = input$placebo_shift)
    shiny::validate(shiny::need(!is.null(pt) && nrow(pt), "Not enough data for placebo tests."))
    plot_placebo(pt)
  }, res = 96)

  # ---- Monte Carlo ----
  mc <- eventReactive(input$run_mc, {
    p <- req(params())
    args <- p[c("n_persons", "n_waves", "age_range", "p_event", "rho", "truth")]
    withProgress(message = "Simulation study", value = 0, {
      run_monte_carlo(input$reps, args, random_slope = input$random_slope,
                      progress = function(v, detail) setProgress(v, detail = detail))
    })
  })
  output$mc_table <- renderDT({
    s <- summarise_mc(mc())
    s$what <- ifelse(abs(s$truth) < 1e-12, "Type-I error", "Power")
    x <- data.frame(Model = s$model, Term = s$term, Truth = s$truth, `Mean estimate` = s$mean_est,
                    Bias = s$bias, `Empirical SE` = s$emp_se, `Mean model SE` = s$mean_se,
                    Coverage = s$coverage, `Rejection rate` = s$reject, `Rejection =` = s$what,
                    check.names = FALSE)
    dt_table(x, 3) |> formatPercentage(c("Coverage", "Rejection rate"), 0) |>
      formatStyle("Model", color = styleEqual(model_info$model, model_info$colour), fontWeight = "bold")
  })
  output$mc_select <- renderPlot(plot_mc_selection(mc()), res = 96)
  output$mc_post <- renderPlot(plot_mc_estimates(mc(), "post"), res = 96)
  output$mc_ts <- renderPlot(plot_mc_estimates(mc(), "time_since"), res = 96)

  # ---- learn ----
  output$wb_plot <- renderPlot(plot_within_between(sim(), 30, unit()), res = 96)
  output$icc_text <- renderText({
    m <- fits()$M0; req(is_ok(m))
    vc <- suppressWarnings(as.numeric(nlme::VarCorr(m)[, "Variance"]))
    icc <- vc[1] / (vc[1] + m$sigma^2)
    sprintf("In the current sample, ICC ≈ %.2f: %.0f%% of the variance (net of age) lies between people.",
            icc, 100 * icc)
  })
  output$shapes <- renderPlot(plot_shapes_gallery(), res = 96)
}

shinyApp(ui, server)

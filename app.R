## app.R
## Field trial analysis tool: upload an Excel file and run
##   1) Summary statistics + charts
##   2) ANOVA (genotype / environment / rep / block effects)
##   3) Normality testing (Shapiro-Wilk, Q-Q plot, histogram)
##   4) Mixed model / BLUP / heritability estimation
##   5) MTSI / MGIDI multi-trait selection indices
##   6) AUDPC (area under disease/pest progress curve)
##
## Expected data shape (long format), one row per plot observation:
##   genotype | environment | rep | block | <trait columns...>
## environment, rep, and block are all optional depending on your design,
## but some features need them:
##   - AMMI/GGE/MTSI (multi-environment) need environment + rep
##   - MGIDI (single environment) needs rep
##   - Heritability calc needs rep
##   - ANOVA uses whichever of environment/rep/block are present

library(shiny)
library(bslib)
library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(lme4)
library(DT)
library(metan)
library(agricolae)
library(UpSetR)

options(shiny.maxRequestSize = 25 * 1024^2)  # 25 MB upload limit

# ---------- Theme ----------
# Same palette family as the CV sites -- deep forest green + wheat gold --
# but on a light, high-contrast background so tables/plots stay readable.

app_theme <- bs_theme(
  version = 5,
  bg = "#F7F5EF",
  fg = "#1B2E23",
  primary = "#8A6D1D",     # darker gold for AA contrast on light bg (buttons/links)
  secondary = "#1B2E23",
  base_font = font_google("IBM Plex Sans"),
  heading_font = font_google("Fraunces"),
  code_font = font_google("IBM Plex Mono")
)

app_css <- "
  .well { background-color: #1B2E23; color: #F1EFE6; border: none; }
  .well .help-block, .well label { color: #CBD6CC; }
  .well hr { border-top: 1px solid rgba(241,239,230,0.15); }
  .nav-tabs .nav-link.active { color: #8A6D1D !important; font-weight: 600; border-color: #8A6D1D; }
  .nav-tabs .nav-link { color: #1B2E23; }
  h2.app-title { font-family: 'Fraunces', serif; color: #1B2E23; margin-bottom: 4px; }
  .app-footer {
    margin-top: 40px;
    padding: 18px 0;
    border-top: 1px solid #DCD8C9;
    text-align: center;
    font-family: 'IBM Plex Mono', monospace;
    font-size: 0.82rem;
    color: #6B7A6D;
  }
"

# ---------- UI ----------

ui <- fluidPage(
  theme = app_theme,
  tags$head(tags$style(HTML(app_css))),
  titlePanel(h2("Field Trial Analyzer", class = "app-title")),
  sidebarLayout(
    sidebarPanel(
      fileInput("file", "Upload Excel file (.xlsx)", accept = c(".xlsx", ".xls")),
      uiOutput("sheet_ui"),
      hr(),
      uiOutput("column_ui"),
      hr(),
      helpText(
        "Map your columns above. Environment, rep, and block are optional ",
        "-- but AMMI/GGE/MTSI need environment (+ rep), MGIDI and ",
        "heritability need rep, and ANOVA uses whichever of ",
        "environment/rep/block you've mapped."
      )
    ),
    mainPanel(
      tabsetPanel(
        tabPanel("Data preview", DTOutput("preview")),

        tabPanel(
          "Summary stats",
          selectInput("summary_trait", "Trait", choices = NULL),
          plotOutput("summary_plot"),
          DTOutput("summary_table")
        ),

        tabPanel(
          "ANOVA",
          selectInput("anova_trait", "Trait", choices = NULL),
          verbatimTextOutput("anova_formula_used"),
          verbatimTextOutput("anova_table")
        ),

        tabPanel(
          "Normality test",
          selectInput("norm_trait", "Trait", choices = NULL),
          radioButtons("norm_source", "Test on",
                       choices = c("Raw trait values" = "raw", "ANOVA model residuals" = "resid"),
                       inline = TRUE),
          verbatimTextOutput("shapiro_result"),
          fluidRow(
            column(6, plotOutput("qq_plot")),
            column(6, plotOutput("hist_plot"))
          )
        ),

        tabPanel(
          "Mixed model / BLUP",
          selectInput("mm_trait", "Trait", choices = NULL),
          verbatimTextOutput("mm_summary"),
          h4("Heritability (broad-sense, H\u00b2)"),
          verbatimTextOutput("heritability"),
          h4("BLUP ranking"),
          plotOutput("blup_plot"),
          DTOutput("blup_table")
        ),

        tabPanel(
          "AMMI / GGE biplot",
          selectInput("ammi_trait", "Trait", choices = NULL),
          radioButtons("biplot_type", "Biplot type",
                       choices = c("AMMI" = "ammi", "GGE" = "gge"),
                       inline = TRUE),
          plotOutput("biplot", height = "600px"),
          h4("Model summary"),
          verbatimTextOutput("ammi_summary")
        ),

        tabPanel(
          "MTSI / MGIDI",
          helpText(
            "Multi-trait ranking. Uses MTSI (needs multiple environments) ",
            "if an environment column is mapped, otherwise MGIDI (single ",
            "environment, needs rep)."
          ),
          uiOutput("mtsi_trait_ui"),
          actionButton("run_mtsi", "Run analysis"),
          plotOutput("mtsi_plot", height = "550px"),
          h4("Ranking"),
          DTOutput("mtsi_table"),
          hr(),
          h4("Selection gain -- goal met / not met"),
          helpText(
            "Selects the top X% of genotypes by MTSI/MGIDI rank, then checks ",
            "whether each trait's mean among the selected genotypes actually ",
            "moved in the direction you want (goal met, green) or the wrong ",
            "way (goal not met, red). Based on raw genotype means from your ",
            "uploaded data -- cross-check against the Mixed model / BLUP tab ",
            "for adjusted values."
          ),
          sliderInput("gain_pct", "Selection intensity (top % selected)",
                      min = 5, max = 50, value = 20, step = 5),
          uiOutput("mtsi_direction_ui"),
          actionButton("run_gain", "Compute selection gain"),
          plotOutput("gain_plot"),
          DTOutput("gain_table")
        ),

        tabPanel(
          "UpSet plot",
          helpText(
            "Shows how much overlap there is between the top-performing ",
            "genotypes across several traits at once -- useful when you have ",
            "more traits than a Venn diagram can handle cleanly."
          ),
          uiOutput("upset_trait_ui"),
          uiOutput("upset_direction_ui"),
          sliderInput("upset_pct", "Top % of genotypes to select per trait",
                      min = 5, max = 50, value = 20, step = 5),
          actionButton("run_upset", "Build UpSet plot"),
          plotOutput("upset_plot", height = "550px")
        ),

        tabPanel(
          "AUDPC",
          helpText(
            "For repeated disease/pest severity assessments over time. ",
            "Select the numeric columns that hold each assessment, in ",
            "chronological order, and the day each was taken."
          ),
          uiOutput("audpc_col_ui"),
          textInput("audpc_days", "Assessment days (comma-separated, same order as columns)",
                    placeholder = "e.g. 0,7,14,21"),
          actionButton("run_audpc", "Compute AUDPC"),
          plotOutput("audpc_plot"),
          DTOutput("audpc_table"),
          br(),
          actionButton("add_audpc_trait", "Add AUDPC as a trait for other tabs"),
          textOutput("audpc_added_msg")
        )
      )
    )
  ),
  tags$footer(class = "app-footer", "Created by Adrian Kimani")
)

# ---------- Server ----------

server <- function(input, output, session) {

  # --- File / sheet handling ---

  output$sheet_ui <- renderUI({
    req(input$file)
    sheets <- excel_sheets(input$file$datapath)
    selectInput("sheet", "Sheet", choices = sheets, selected = sheets[1])
  })

  raw_data <- reactive({
    req(input$file, input$sheet)
    read_excel(input$file$datapath, sheet = input$sheet)
  })

  # --- Column selection ---

  output$column_ui <- renderUI({
    req(raw_data())
    cols <- names(raw_data())
    numeric_cols <- names(raw_data())[sapply(raw_data(), is.numeric)]
    tagList(
      selectInput("col_genotype", "Genotype column", choices = cols),
      selectInput("col_env", "Environment column (optional)", choices = c("(none)", cols)),
      selectInput("col_rep", "Rep column (optional)", choices = c("(none)", cols)),
      selectInput("col_block", "Block column (optional)", choices = c("(none)", cols)),
      selectInput("col_traits", "Trait column(s)", choices = numeric_cols, multiple = TRUE,
                  selected = numeric_cols)
    )
  })

  # Base cleaned dataset (standardized column names), before any derived traits
  base_data <- reactive({
    req(raw_data(), input$col_genotype)
    df <- raw_data()
    df <- df %>% rename(genotype = !!input$col_genotype)
    df$genotype <- as.factor(df$genotype)

    if (!is.null(input$col_env) && input$col_env != "(none)") {
      df <- df %>% rename(environment = !!input$col_env)
      df$environment <- as.factor(df$environment)
    }
    if (!is.null(input$col_rep) && input$col_rep != "(none)") {
      df <- df %>% rename(rep = !!input$col_rep)
      df$rep <- as.factor(df$rep)
    }
    if (!is.null(input$col_block) && input$col_block != "(none)") {
      df <- df %>% rename(block = !!input$col_block)
      df$block <- as.factor(df$block)
    }
    df
  })

  # Extra derived columns (e.g. AUDPC), same row count/order as base_data.
  # Kept separate and bound in, so base_data can be re-derived from the
  # upload without losing computed traits.
  extra_traits <- reactiveVal(NULL)

  # Combined working dataset used by every analysis tab
  clean_data <- reactive({
    df <- base_data()
    extra <- extra_traits()
    if (!is.null(extra) && nrow(extra) == nrow(df)) {
      df <- dplyr::bind_cols(df, extra)
    }
    df
  })

  # All trait choices: originally selected trait columns + any derived ones
  trait_choices <- reactive({
    base_traits <- if (!is.null(input$col_traits)) input$col_traits else character(0)
    extra <- extra_traits()
    extra_names <- if (!is.null(extra)) names(extra) else character(0)
    unique(c(base_traits, extra_names))
  })

  observe({
    choices <- trait_choices()
    updateSelectInput(session, "summary_trait", choices = choices)
    updateSelectInput(session, "anova_trait", choices = choices)
    updateSelectInput(session, "norm_trait", choices = choices)
    updateSelectInput(session, "mm_trait", choices = choices)
    updateSelectInput(session, "ammi_trait", choices = choices)
  })

  output$preview <- renderDT({
    req(clean_data())
    datatable(clean_data(), options = list(scrollX = TRUE, pageLength = 10))
  })

  # --- Summary stats ---

  output$summary_table <- renderDT({
    req(clean_data(), input$summary_trait)
    trait <- input$summary_trait
    clean_data() %>%
      group_by(genotype) %>%
      summarise(
        mean = mean(.data[[trait]], na.rm = TRUE),
        sd = sd(.data[[trait]], na.rm = TRUE),
        min = min(.data[[trait]], na.rm = TRUE),
        max = max(.data[[trait]], na.rm = TRUE),
        n = sum(!is.na(.data[[trait]])),
        .groups = "drop"
      ) %>%
      arrange(desc(mean)) %>%
      datatable(options = list(scrollX = TRUE, pageLength = 15))
  })

  output$summary_plot <- renderPlot({
    req(clean_data(), input$summary_trait)
    trait <- input$summary_trait
    ggplot(clean_data(), aes(x = reorder(genotype, .data[[trait]], median), y = .data[[trait]])) +
      geom_boxplot(fill = "#6FA3AE", alpha = 0.7, outlier.alpha = 0.4) +
      coord_flip() +
      labs(x = "Genotype", y = trait, title = paste("Distribution of", trait, "by genotype")) +
      theme_minimal(base_size = 13)
  })

  # --- ANOVA ---
  # Builds a fixed-effects ANOVA formula from whichever of
  # environment/rep/block are mapped. Rep and block are treated as nested
  # within environment when an environment column is present.

  anova_formula <- reactive({
    df <- clean_data()
    has_env <- "environment" %in% names(df)
    has_rep <- "rep" %in% names(df)
    has_block <- "block" %in% names(df)

    terms <- "genotype"
    if (has_env) terms <- paste0(terms, " * environment")
    if (has_rep) terms <- paste(terms, "+", if (has_env) "environment:rep" else "rep")
    if (has_block) terms <- paste(terms, "+", if (has_env) "environment:block" else "block")
    terms
  })

  anova_model <- reactive({
    req(clean_data(), input$anova_trait)
    df <- clean_data()
    trait <- input$anova_trait
    f <- as.formula(paste0("`", trait, "` ~ ", anova_formula()))
    aov(f, data = df)
  })

  output$anova_formula_used <- renderPrint({
    req(input$anova_trait)
    cat("Model fitted: ", input$anova_trait, " ~ ", anova_formula(), "\n", sep = "")
  })

  output$anova_table <- renderPrint({
    req(anova_model())
    summary(anova_model())
  })

  # --- Normality test ---

  norm_values <- reactive({
    req(clean_data(), input$norm_trait)
    if (input$norm_source == "raw") {
      values <- clean_data()[[input$norm_trait]]
    } else {
      df <- clean_data()
      f <- as.formula(paste0("`", input$norm_trait, "` ~ ", anova_formula()))
      values <- residuals(aov(f, data = df))
    }
    values[!is.na(values)]
  })

  output$shapiro_result <- renderPrint({
    values <- norm_values()
    if (length(values) < 3) {
      cat("Not enough data points to run Shapiro-Wilk.")
      return(invisible(NULL))
    }
    if (length(values) > 5000) {
      cat("Shapiro-Wilk only supports up to 5000 values; a random subsample of 5000 was used.\n\n")
      set.seed(1)
      values <- sample(values, 5000)
    }
    print(shapiro.test(values))
    cat("\nRule of thumb: p > 0.05 suggests the data are consistent with a normal distribution;",
        "p <= 0.05 suggests a departure from normality worth investigating",
        "(consider a transformation, or a non-parametric/robust approach).\n")
  })

  output$qq_plot <- renderPlot({
    req(norm_values())
    ggplot(data.frame(y = norm_values()), aes(sample = y)) +
      stat_qq(color = "#6FA3AE") +
      stat_qq_line(color = "#D4A83A") +
      labs(title = "Q-Q plot") +
      theme_minimal(base_size = 13)
  })

  output$hist_plot <- renderPlot({
    req(norm_values())
    ggplot(data.frame(y = norm_values()), aes(x = y)) +
      geom_histogram(bins = 20, fill = "#6FA3AE", alpha = 0.8) +
      labs(title = "Histogram", x = input$norm_trait) +
      theme_minimal(base_size = 13)
  })

  # --- Mixed model / BLUP / heritability ---

  mixed_model <- reactive({
    req(clean_data(), input$mm_trait)
    df <- clean_data()
    trait <- input$mm_trait
    has_env <- "environment" %in% names(df)
    has_rep <- "rep" %in% names(df)
    has_block <- "block" %in% names(df)

    formula_terms <- "(1 | genotype)"
    if (has_env) formula_terms <- paste(formula_terms, "+ (1 | environment)")
    if (has_rep) formula_terms <- paste(formula_terms, if (has_env) "+ (1 | environment:rep)" else "+ (1 | rep)")
    if (has_block) formula_terms <- paste(formula_terms, "+ (1 | block)")
    if (has_env) formula_terms <- paste(formula_terms, "+ (1 | genotype:environment)")

    f <- as.formula(paste0("`", trait, "` ~ ", formula_terms))
    lmer(f, data = df)
  })

  output$mm_summary <- renderPrint({
    req(mixed_model())
    summary(mixed_model())
  })

  output$heritability <- renderPrint({
    req(mixed_model(), clean_data())
    df <- clean_data()
    vc <- as.data.frame(VarCorr(mixed_model()))
    var_g <- vc$vcov[vc$grp == "genotype"]
    var_resid <- vc$vcov[vc$grp == "Residual"]

    if (length(var_g) == 0 || length(var_resid) == 0) {
      cat("Could not extract genotype/residual variance components for this model.")
      return(invisible(NULL))
    }

    n_reps <- if ("rep" %in% names(df)) length(unique(df$rep)) else 1
    n_env <- if ("environment" %in% names(df)) length(unique(df$environment)) else 1

    var_ge <- sum(vc$vcov[vc$grp == "genotype:environment"])
    h2 <- var_g / (var_g + var_ge / n_env + var_resid / (n_reps * n_env))
    cat("Genotype variance (Vg):  ", round(var_g, 4), "\n")
    cat("Residual variance (Ve):  ", round(var_resid, 4), "\n")
    cat("Reps:", n_reps, " | Environments:", n_env, "\n")
    cat("Broad-sense heritability (H\u00b2): ", round(h2, 3), "\n")
  })

  blup_values <- reactive({
    req(mixed_model())
    re <- ranef(mixed_model())$genotype
    data.frame(genotype = rownames(re), blup = re[[1]]) %>%
      arrange(desc(blup))
  })

  output$blup_table <- renderDT({
    req(blup_values())
    datatable(blup_values(), options = list(pageLength = 15))
  })

  output$blup_plot <- renderPlot({
    req(blup_values())
    ggplot(blup_values(), aes(x = reorder(genotype, blup), y = blup)) +
      geom_col(fill = "#D4A83A") +
      coord_flip() +
      labs(x = "Genotype", y = "BLUP", title = "Genotype ranking by BLUP") +
      theme_minimal(base_size = 13)
  })

  # --- AMMI / GGE biplot ---

  ammi_model <- reactive({
    req(clean_data(), input$ammi_trait)
    df <- clean_data()
    trait <- input$ammi_trait
    validate(need("environment" %in% names(df),
                  "AMMI/GGE analysis requires an environment column. Select one in the sidebar."))
    validate(need("rep" %in% names(df),
                  "AMMI analysis requires a rep column. Select one in the sidebar."))
    performs_ammi(df, env = environment, gen = genotype, rep = rep, resp = all_of(trait))
  })

  gge_model <- reactive({
    req(clean_data(), input$ammi_trait)
    df <- clean_data()
    trait <- input$ammi_trait
    validate(need("environment" %in% names(df),
                  "GGE analysis requires an environment column. Select one in the sidebar."))
    gge(df, env = environment, gen = genotype, resp = all_of(trait))
  })

  output$biplot <- renderPlot({
    if (input$biplot_type == "ammi") {
      plot_scores(ammi_model())
    } else {
      plot(gge_model())
    }
  })

  output$ammi_summary <- renderPrint({
    if (input$biplot_type == "ammi") {
      req(ammi_model())
      print(ammi_model())
    } else {
      req(gge_model())
      print(gge_model())
    }
  })

  # --- MTSI / MGIDI ---

  output$mtsi_trait_ui <- renderUI({
    req(trait_choices())
    checkboxGroupInput("mtsi_traits", "Traits to include",
                        choices = trait_choices(), selected = trait_choices())
  })

  mtsi_result <- eventReactive(input$run_mtsi, {
    df <- clean_data()
    traits <- input$mtsi_traits
    validate(need(length(traits) >= 2, "Select at least two traits."))
    validate(need("rep" %in% names(df), "MTSI/MGIDI requires a rep column. Select one in the sidebar."))

    if ("environment" %in% names(df)) {
      # Multi-environment path: WAASB model + MTSI
      model <- waasb(df, env = environment, gen = genotype, rep = rep,
                      resp = all_of(traits))
      idx <- mtsi(model)
      list(type = "MTSI", model = model, index = idx)
    } else {
      # Single-environment path: genotype-only mixed model + MGIDI
      model <- gamem(df, gen = genotype, rep = rep, resp = all_of(traits))
      idx <- mgidi(model)
      list(type = "MGIDI", model = model, index = idx)
    }
  })

  output$mtsi_plot <- renderPlot({
    req(mtsi_result())
    plot(mtsi_result()$index)
  })

  # metan stores the ranking under slightly different names depending on
  # version/function (mtsi vs mgidi). This tries a couple of common shapes,
  # then falls back to matching a column of genotype-like values against the
  # actual genotype levels in the data, and picking a "rank"-named column
  # (or the first numeric column) as the ranking score.
  extract_index_ranking <- function(res, genotype_levels) {
    obj <- if (!is.null(res$MTSI)) res$MTSI else if (!is.null(res$MGIDI)) res$MGIDI else res
    df <- tryCatch(as.data.frame(obj), error = function(e) NULL)
    if (is.null(df)) return(NULL)

    geno_col <- names(df)[sapply(df, function(col) any(as.character(col) %in% genotype_levels))]
    geno_col <- geno_col[1]
    if (is.na(geno_col) || length(geno_col) == 0) return(NULL)

    rank_col <- names(df)[grepl("rank", names(df), ignore.case = TRUE)]
    if (length(rank_col) == 0) {
      numeric_cols <- names(df)[sapply(df, is.numeric)]
      rank_col <- numeric_cols[1]
    } else {
      rank_col <- rank_col[1]
    }
    if (is.na(rank_col) || length(rank_col) == 0) return(NULL)

    data.frame(genotype = as.character(df[[geno_col]]), score = df[[rank_col]]) %>%
      arrange(score)
  }

  output$mtsi_table <- renderDT({
    req(mtsi_result())
    ranking <- extract_index_ranking(mtsi_result()$index, levels(clean_data()$genotype))
    validate(need(!is.null(ranking), "Could not extract a ranking table from the model output -- check the console/model summary."))
    datatable(ranking, options = list(scrollX = TRUE, pageLength = 15))
  })

  # --- Selection gain (goal met / not met) ---

  output$mtsi_direction_ui <- renderUI({
    req(input$mtsi_traits)
    tagList(
      lapply(input$mtsi_traits, function(tr) {
        selectInput(paste0("mtsi_dir_", tr), paste("Desired direction --", tr),
                    choices = c("Higher is better" = "max", "Lower is better" = "min"))
      })
    )
  })

  gain_result <- eventReactive(input$run_gain, {
    req(mtsi_result(), clean_data())
    df <- clean_data()
    traits <- input$mtsi_traits
    validate(need(length(traits) >= 1, "Select at least one trait in the list above."))

    ranking <- extract_index_ranking(mtsi_result()$index, levels(df$genotype))
    validate(need(!is.null(ranking), "Could not extract genotype ranking from the index model -- run MTSI/MGIDI above first."))

    n_select <- max(1, ceiling(nrow(ranking) * input$gain_pct / 100))
    selected <- ranking$genotype[1:n_select]

    results <- lapply(traits, function(tr) {
      direction <- input[[paste0("mtsi_dir_", tr)]]
      if (is.null(direction)) direction <- "max"
      overall_mean <- mean(df[[tr]], na.rm = TRUE)
      selected_mean <- mean(df[[tr]][as.character(df$genotype) %in% selected], na.rm = TRUE)
      gain_pct <- (selected_mean - overall_mean) / abs(overall_mean) * 100
      goal_met <- if (direction == "max") gain_pct > 0 else gain_pct < 0
      data.frame(trait = tr, direction = direction, overall_mean = overall_mean,
                 selected_mean = selected_mean, gain_pct = gain_pct, goal_met = goal_met)
    })
    list(selected = selected, table = bind_rows(results))
  })

  output$gain_table <- renderDT({
    req(gain_result())
    datatable(gain_result()$table, options = list(scrollX = TRUE, pageLength = 15)) %>%
      formatRound(columns = c("overall_mean", "selected_mean", "gain_pct"), digits = 2)
  })

  output$gain_plot <- renderPlot({
    req(gain_result())
    d <- gain_result()$table
    d$status <- ifelse(d$goal_met, "Goal met", "Goal not met")
    ggplot(d, aes(x = reorder(trait, gain_pct), y = gain_pct, fill = status)) +
      geom_col() +
      geom_hline(yintercept = 0, color = "grey40") +
      coord_flip() +
      scale_fill_manual(values = c("Goal met" = "#3E7D4F", "Goal not met" = "#C0453C")) +
      labs(x = "Trait", y = "Selection gain (%)",
           title = paste0("Selection differential from selecting top ", input$gain_pct, "% by ",
                           mtsi_result()$type),
           fill = NULL) +
      theme_minimal(base_size = 13)
  })

  # --- UpSet plot ---

  output$upset_trait_ui <- renderUI({
    req(trait_choices())
    checkboxGroupInput("upset_traits", "Traits to include",
                        choices = trait_choices(), selected = trait_choices())
  })

  output$upset_direction_ui <- renderUI({
    req(input$upset_traits)
    tagList(
      lapply(input$upset_traits, function(tr) {
        selectInput(paste0("upset_dir_", tr), paste("Top means --", tr),
                    choices = c("Higher is better" = "max", "Lower is better" = "min"))
      })
    )
  })

  upset_sets <- eventReactive(input$run_upset, {
    df <- clean_data()
    traits <- input$upset_traits
    validate(need(length(traits) >= 2, "Select at least two traits."))

    geno_means <- df %>%
      group_by(genotype) %>%
      summarise(across(all_of(traits), ~ mean(.x, na.rm = TRUE)), .groups = "drop")

    n_select <- max(1, ceiling(nrow(geno_means) * input$upset_pct / 100))

    sets <- lapply(traits, function(tr) {
      direction <- input[[paste0("upset_dir_", tr)]]
      if (is.null(direction)) direction <- "max"
      ord <- if (direction == "max") order(-geno_means[[tr]]) else order(geno_means[[tr]])
      as.character(geno_means$genotype[ord][1:n_select])
    })
    names(sets) <- traits
    sets
  })

  output$upset_plot <- renderPlot({
    req(upset_sets())
    UpSetR::upset(UpSetR::fromList(upset_sets()), order.by = "freq",
                  main.bar.color = "#8A6D1D", sets.bar.color = "#1B2E23",
                  matrix.color = "#1B2E23", text.scale = 1.3)
  })

  # --- AUDPC ---

  output$audpc_col_ui <- renderUI({
    req(raw_data())
    numeric_cols <- names(raw_data())[sapply(raw_data(), is.numeric)]
    selectInput("audpc_cols", "Assessment columns (select in chronological order)",
                choices = numeric_cols, multiple = TRUE)
  })

  audpc_values <- eventReactive(input$run_audpc, {
    req(raw_data(), input$audpc_cols)
    validate(need(length(input$audpc_cols) >= 2, "Select at least two assessment columns."))

    days <- suppressWarnings(as.numeric(trimws(strsplit(input$audpc_days, ",")[[1]])))
    validate(need(length(days) == length(input$audpc_cols),
                  "Number of days must match the number of assessment columns selected."))
    validate(need(!any(is.na(days)), "Days must be numeric, comma-separated (e.g. 0,7,14,21)."))

    eval_matrix <- raw_data()[, input$audpc_cols, drop = FALSE]
    audpc(eval_matrix, days, type = "absolute")
  })

  audpc_table_data <- reactive({
    req(audpc_values(), base_data())
    data.frame(
      genotype = base_data()$genotype,
      AUDPC = audpc_values()
    )
  })

  output$audpc_table <- renderDT({
    req(audpc_table_data())
    audpc_table_data() %>%
      group_by(genotype) %>%
      summarise(mean_AUDPC = mean(AUDPC, na.rm = TRUE),
                sd_AUDPC = sd(AUDPC, na.rm = TRUE),
                .groups = "drop") %>%
      arrange(mean_AUDPC) %>%
      datatable(options = list(pageLength = 15))
  })

  output$audpc_plot <- renderPlot({
    req(audpc_table_data())
    ggplot(audpc_table_data(), aes(x = reorder(genotype, AUDPC, median), y = AUDPC)) +
      geom_boxplot(fill = "#D4A83A", alpha = 0.7, outlier.alpha = 0.4) +
      coord_flip() +
      labs(x = "Genotype", y = "AUDPC", title = "AUDPC by genotype (lower = less disease/pest progress)") +
      theme_minimal(base_size = 13)
  })

  observeEvent(input$add_audpc_trait, {
    req(audpc_values())
    current <- extra_traits()
    new_col <- data.frame(AUDPC = audpc_values())
    if (is.null(current)) {
      extra_traits(new_col)
    } else {
      current$AUDPC <- new_col$AUDPC
      extra_traits(current)
    }
  })

  output$audpc_added_msg <- renderText({
    req(extra_traits())
    if ("AUDPC" %in% names(extra_traits())) {
      "AUDPC added -- it's now available as a trait in Summary stats, ANOVA, Normality test, and Mixed model / BLUP."
    } else {
      ""
    }
  })
}

shinyApp(ui, server)

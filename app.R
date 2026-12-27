library(shiny)
library(plotly)

# ==============================================================================
# 1. BUILT-IN DATASETS (Base R Generators)
# ==============================================================================

generate_pss_data <- function() {
  set.seed(2026)
  n <- 400
  subject_id <- sprintf("SUBJ_%03d", 1:n)
  
  shift_work <- sample(c("Day Shift", "Night/Rotating"), n, replace = TRUE, prob = c(0.82, 0.18))
  digital_lit <- sample(c("High", "Moderate", "Low"), n, replace = TRUE, prob = c(0.52, 0.37, 0.11))
  sleep_qual <- sample(c("Good", "Fair", "Poor"), n, replace = TRUE, prob = c(0.38, 0.40, 0.22))
  gender <- sample(c("Female", "Male", "Non-Binary"), n, replace = TRUE, prob = c(0.54, 0.43, 0.03))
  
  age <- round(runif(n, 22, 65))
  bmi <- round(rnorm(n, 27.5, 5.2), 1)
  pain_score <- round(pmin(10, pmax(0, rnorm(n, 3.2, 2.4))))
  ema_compliance <- round(runif(n, 50, 100), 1)
  
  # True latent stress (0-40 scale)
  true_stress <- pmin(38, pmax(2, rnorm(n, 18.5, 6.8)))
  pss10_paper <- round(pmin(40, pmax(0, true_stress + rnorm(n, 0, 3.2))))
  
  shift_offset <- ifelse(shift_work == "Night/Rotating", 3.8, 0.0)
  sleep_offset <- ifelse(sleep_qual == "Poor", 2.4, 0.0)
  
  # Simulated 4 raw EMA items (0-4 scale) for optional Cronbach's alpha / Factor demo
  item_latent <- (true_stress + 0.9 + shift_offset + sleep_offset) / 10
  ema_i1 <- round(pmin(4, pmax(0, item_latent + rnorm(n, 0, 0.55))))
  ema_i2 <- round(pmin(4, pmax(0, item_latent + rnorm(n, 0, 0.55))))
  ema_i3 <- round(pmin(4, pmax(0, item_latent + rnorm(n, 0, 0.55))))
  ema_i4 <- round(pmin(4, pmax(0, item_latent + rnorm(n, 0, 0.55))))
  
  pss4_rescaled <- (ema_i1 + ema_i2 + ema_i3 + ema_i4) * 2.5
  
  data.frame(
    Subject_ID = subject_id,
    PSS4_EMA_Rescaled = pss4_rescaled,
    PSS10_Paper = pss10_paper,
    Shift_Work = shift_work,
    Digital_Literacy = digital_lit,
    Sleep_Quality = sleep_qual,
    Gender = gender,
    Age = age,
    BMI = bmi,
    Pain_Severity = pain_score,
    EMA_Compliance = ema_compliance,
    EMA_Item1 = ema_i1,
    EMA_Item2 = ema_i2,
    EMA_Item3 = ema_i3,
    EMA_Item4 = ema_i4,
    stringsAsFactors = FALSE
  )
}

generate_showcase_data <- function() {
  set.seed(1042)
  n <- 360
  subject_id <- sprintf("ID_%03d", 1:n)
  
  cohort <- rep(c("Group A: Standard", "Group B: Positive Shift", "Group C: Negative Shift"), each = 120)
  device_fit <- sample(c("Optimal Fit", "Loose Sensor"), n, replace = TRUE, prob = c(0.70, 0.30))
  age <- round(runif(n, 20, 75))
  activity_level <- round(runif(n, 0, 300))
  
  gold_std <- rnorm(n, 50, 12)
  bias_vec <- ifelse(cohort == "Group B: Positive Shift", 6.5,
                     ifelse(cohort == "Group C: Negative Shift", -6.5, 0.0))
  sd_vec <- ifelse(device_fit == "Loose Sensor", 7.5, 2.5)
  
  novel_device <- round(gold_std + bias_vec + rnorm(n, 0, sd_vec), 1)
  gold_std <- round(gold_std, 1)
  
  data.frame(
    Subject_ID = subject_id,
    Novel_Device = novel_device,
    Gold_Standard = gold_std,
    Clinical_Cohort = cohort,
    Sensor_Fit = device_fit,
    Age = age,
    Weekly_Activity_Min = activity_level,
    stringsAsFactors = FALSE
  )
}

# ==============================================================================
# 2. BASE R PSYCHOMETRIC & BLAND-ALTMAN MATH ENGINE (With Exact 95% CIs)
# ==============================================================================

compute_ba_stats <- function(m1, m2) {
  valid <- complete.cases(m1, m2)
  m1 <- m1[valid]
  m2 <- m2[valid]
  n <- length(m1)
  
  if (n < 3) return(NULL)
  
  ba_mean <- (m1 + m2) / 2
  ba_diff <- m1 - m2
  
  mean_bias <- mean(ba_diff)
  sd_diff <- sd(ba_diff)
  
  # 95% CI for Mean Bias (t-distribution exact)
  t_crit <- qt(0.975, df = n - 1)
  bias_se <- sd_diff / sqrt(n)
  bias_ci_low <- mean_bias - t_crit * bias_se
  bias_ci_high <- mean_bias + t_crit * bias_se
  
  # Limits of Agreement & Bland-Altman (1986) 95% Margin of Error
  upper_loa <- mean_bias + 1.96 * sd_diff
  lower_loa <- mean_bias - 1.96 * sd_diff
  loa_me <- 1.96 * sqrt((3 * (sd_diff^2)) / n)
  
  upper_ci_low <- upper_loa - loa_me
  upper_ci_high <- upper_loa + loa_me
  lower_ci_low <- lower_loa - loa_me
  lower_ci_high <- lower_loa + loa_me
  
  pct_in_loa <- mean(ba_diff >= lower_loa & ba_diff <= upper_loa) * 100
  rc <- 1.96 * sd_diff
  
  # Lin's Concordance Correlation Coefficient (CCC) + Exact Z-Transform 95% CI
  var1 <- var(m1)
  var2 <- var(m2)
  cov12 <- cov(m1, m2)
  r_pearson <- cor(m1, m2)
  ccc <- (2 * cov12) / (var1 + var2 + (mean_bias^2))
  
  # Lin (1989, 2000) asymptotic SE on Fisher-Z scale
  ccc_clamped <- max(-0.9999, min(0.9999, ccc))
  r_clamped <- max(-0.9999, min(0.9999, r_pearson))
  u_shift <- mean_bias / ((var1 * var2)^0.25)
  z_ccc <- atanh(ccc_clamped)
  
  term1 <- ((1 - r_clamped^2) * (ccc_clamped^2)) / ((1 - ccc_clamped^2) * (r_clamped^2))
  term2 <- (2 * (ccc_clamped^3) * (1 - ccc_clamped) * (u_shift^2)) / (r_clamped * ((1 - ccc_clamped^2)^2))
  term3 <- ((ccc_clamped^4) * (u_shift^4)) / (2 * (r_clamped^2) * ((1 - ccc_clamped^2)^2))
  se_z <- sqrt(max(1e-8, (term1 + term2 - term3) / (n - 2)))
  
  ccc_ci_low <- tanh(z_ccc - 1.96 * se_z)
  ccc_ci_high <- tanh(z_ccc + 1.96 * se_z)
  
  # Two-Way ANOVA Mean Squares (k = 2 raters/methods)
  k <- 2
  ms_bs <- (var1 + var2 + 2 * cov12) / 2
  ms_err <- (sd_diff^2) / 2
  ms_rm <- (n * (mean_bias^2)) / 2
  
  # ICC(3,1) Consistency + McGraw & Wong (1996) Exact F-Distribution 95% CI
  icc_3_1 <- (ms_bs - ms_err) / (ms_bs + (k - 1) * ms_err)
  f_obs_3 <- ms_bs / max(1e-10, ms_err)
  f_l_3 <- f_obs_3 / qf(0.975, df1 = n - 1, df2 = (n - 1) * (k - 1))
  f_u_3 <- f_obs_3 * qf(0.975, df1 = (n - 1) * (k - 1), df2 = n - 1)
  icc_3_1_low <- (f_l_3 - 1) / (f_l_3 + (k - 1))
  icc_3_1_high <- (f_u_3 - 1) / (f_u_3 + (k - 1))
  
  # ICC(2,1) Absolute Agreement + McGraw & Wong (1996) Exact Satterthwaite 95% CI
  icc_2_1 <- (ms_bs - ms_err) / (ms_bs + (k - 1) * ms_err + (k / n) * (ms_rm - ms_err))
  a_coef <- (k * icc_2_1) / (n * (1 - icc_2_1))
  b_coef <- 1 + (k * icc_2_1 * (n - 1)) / (n * (1 - icc_2_1))
  v_df <- ((a_coef * ms_rm + b_coef * ms_err)^2) /
    (((a_coef * ms_rm)^2) / (k - 1) + ((b_coef * ms_err)^2) / ((n - 1) * (k - 1)))
  v_df <- max(1, v_df)
  
  f_star_l <- qf(0.975, df1 = n - 1, df2 = v_df)
  f_star_u <- qf(0.975, df1 = v_df, df2 = n - 1)
  
  icc_2_1_low <- (n * (ms_bs - f_star_l * ms_err)) /
    (f_star_l * (k * ms_rm + (k * n - k - n) * ms_err) + n * ms_bs)
  icc_2_1_high <- (n * (f_star_u * ms_bs - ms_err)) /
    (k * ms_rm + (k * n - k - n) * ms_err + n * f_star_u * ms_bs)
  
  # Pooled SD, SEM, MDC, CV%
  pooled_sd <- sqrt((var1 + var2) / 2)
  sem_c <- pooled_sd * sqrt(max(0, 1 - icc_3_1))
  mdc_c <- sem_c * 1.96 * sqrt(2)
  cv_c <- (sem_c / mean(ba_mean)) * 100
  
  sem_a <- pooled_sd * sqrt(max(0, 1 - icc_2_1))
  mdc_a <- sem_a * 1.96 * sqrt(2)
  cv_a <- (sem_a / mean(ba_mean)) * 100
  
  # OLS Proportional Bias Slope
  ols_fit <- lm(ba_diff ~ ba_mean)
  ols_sum <- summary(ols_fit)
  slope <- coef(ols_fit)[2]
  slope_p <- ols_sum$coefficients[2, 4]
  
  list(
    n = n, ba_mean = ba_mean, ba_diff = ba_diff,
    mean_bias = mean_bias, bias_ci_low = bias_ci_low, bias_ci_high = bias_ci_high,
    upper_loa = upper_loa, lower_loa = lower_loa, loa_me = loa_me,
    upper_ci_low = upper_ci_low, upper_ci_high = upper_ci_high,
    lower_ci_low = lower_ci_low, lower_ci_high = lower_ci_high,
    pct_in_loa = pct_in_loa, rc = rc,
    ccc = ccc, ccc_ci_low = ccc_ci_low, ccc_ci_high = ccc_ci_high,
    icc_3_1 = icc_3_1, icc_3_1_low = icc_3_1_low, icc_3_1_high = icc_3_1_high,
    sem_c = sem_c, mdc_c = mdc_c, cv_c = cv_c,
    icc_2_1 = icc_2_1, icc_2_1_low = icc_2_1_low, icc_2_1_high = icc_2_1_high,
    sem_a = sem_a, mdc_a = mdc_a, cv_a = cv_a,
    ols_fit = ols_fit, slope = slope, slope_p = slope_p
  )
}

# Optional Scale Internal Consistency (Cronbach's Alpha) & 1st Factor % Variance
compute_scale_psychometrics <- function(item_df) {
  item_df <- item_df[complete.cases(item_df), , drop = FALSE]
  k <- ncol(item_df)
  if (k < 2 || nrow(item_df) < 5) return(NULL)
  
  item_vars <- apply(item_df, 2, var)
  total_var <- var(rowSums(item_df))
  if (total_var <= 0) return(NULL)
  
  alpha <- (k / (k - 1)) * (1 - sum(item_vars) / total_var)
  
  # Principal Axis / Eigenvalue decomposition on correlation matrix
  cor_mat <- cor(item_df)
  if (any(is.na(cor_mat))) return(NULL)
  eig_vals <- eigen(cor_mat, symmetric = TRUE, only.values = TRUE)$values
  pct_var_1st <- (eig_vals[1] / k) * 100
  
  list(alpha = alpha, pct_var_1st = pct_var_1st, k = k, n = nrow(item_df))
}

# ==============================================================================
# 3. USER INTERFACE (UI)
# ==============================================================================

ui <- fluidPage(
  tags$head(
    tags$style(HTML("
      body { background-color: #f4f6f9; font-family: 'Segoe UI', Roboto, Arial, sans-serif; }
      .app-header {
        background: #1f2d3d; color: #ffffff; padding: 12px 20px;
        margin: -15px -15px 15px -15px; border-bottom: 3px solid #2980b9;
      }
      .app-header h3 { margin: 0; font-size: 20px; font-weight: 600; }
      .app-header p { margin: 2px 0 0 0; font-size: 12px; color: #cfd8dc; }
      .kpi-box {
        background: #ffffff; border: 1px solid #d9e1e8; border-radius: 6px;
        padding: 10px 14px; margin-bottom: 12px; box-shadow: 0 1px 3px rgba(0,0,0,0.04);
      }
      .kpi-title {
        font-size: 11px; font-weight: 700; text-transform: uppercase; letter-spacing: 0.4px;
        color: #34495e; border-bottom: 1px solid #eef2f6; padding-bottom: 4px; margin-bottom: 8px;
      }
      .kpi-grid { display: flex; justify-content: space-between; text-align: center; flex-wrap: wrap; }
      .kpi-item { flex: 1; min-width: 85px; padding: 2px 4px; }
      .kpi-label { font-size: 11px; color: #6c7a89; font-weight: 600; }
      .kpi-val { font-size: 15px; font-weight: 700; color: #1f2d3d; }
            .kpi-ci { font-size: 10px; color: #5c6bc0; font-weight: 600; }
      .warn-banner {
        background-color: #fff8e6; border-left: 4px solid #f0ad4e; border-radius: 4px;
        padding: 8px 12px; margin-bottom: 10px; font-size: 12px; color: #664d03;
      }
      .well { background-color: #ffffff; border: 1px solid #d9e1e8; }
    "))
  ),
  
  div(class = "app-header",
      h3("Interactive Subgroup Reliability & Bland-Altman LoA Analyzer"),
      p("Dynamic Agreement Diagnostics, Exact 95% Confidence Intervals & Subgroup Benchmarking")
  ),
  
  sidebarLayout(
    sidebarPanel(
      width = 3,
      h4("1. Data Source", style = "margin-top:0; font-size:15px; font-weight:700;"),
      radioButtons("data_source", NULL,
                   choices = c("Built-in: PSS-10 vs. PSS-4 EMA" = "pss",
                               "Built-in: Hidden Subgroup Bias Demo" = "showcase",
                               "Upload Local CSV File" = "upload")),
      conditionalPanel(
        condition = "input.data_source == 'upload'",
        fileInput("csv_file", "Choose CSV File", accept = ".csv")
      ),
      hr(),
      h4("2. Variable Mapping", style = "font-size:15px; font-weight:700;"),
      uiOutput("var_mapping_ui"),
      hr(),
      div(style = "display:flex; justify-content:space-between; align-items:center;",
          h4("3. Subgroup Filters", style = "font-size:15px; font-weight:700; margin:0;"),
          actionButton("reset_filters", "Reset All", class = "btn-default btn-xs")
      ),
      br(),
      uiOutput("color_var_ui"),
      uiOutput("dynamic_filters_ui"),
      hr(),
      h4("4. Optional Scale Items", style = "font-size:15px; font-weight:700;"),
      uiOutput("scale_items_ui"),
      hr(),
      downloadButton("download_plot_300dpi", "Download 300-DPI Figure (PNG)", class = "btn-info btn-sm btn-block"),
      br(),
      downloadButton("download_summary", "Download Active Summary (CSV)", class = "btn-primary btn-sm btn-block")
    ),
    
    mainPanel(
      width = 9,
      tabsetPanel(
        id = "main_tabs",
        tabPanel("Interactive Bland-Altman Plot",
                 br(),
                 uiOutput("assumption_banner"),
                 
                 # Top Card: Limits of Agreement Summary ONLY
                 uiOutput("loa_card_ui"),
                 
                 # Centerpiece: Interactive Plotly Scatter Plot
                 div(
                   style = "background: #ffffff; border: 1px solid #d9e1e8; border-radius: 6px; padding: 10px; margin-bottom: 12px;",
                   plotlyOutput("ba_plot", height = "480px")
                 ),
                 
                 # Bottom Cards: Consistency & Absolute Reliability (with Exact 95% CIs)
                 uiOutput("reliability_cards_ui"),
                 
                 # Optional Scale Card (Appears only if >= 2 item columns selected)
                 uiOutput("scale_card_ui")
        ),
        
        tabPanel("Batch Subgroup Table (Table 1)",
                 br(),
                 div(class = "kpi-box",
                     fluidRow(
                       column(6, uiOutput("batch_group_ui")),
                       column(6, div(style = "padding-top: 24px; text-align: right;",
                                     downloadButton("download_batch_table", "Export Table 1 (CSV)", class = "btn-success btn-sm")))
                     ),
                     p("Automatically computes agreement and reliability metrics across the overall sample and every level of the selected subgroup.",
                       style = "font-size: 12px; color: #6c7a89; margin-bottom: 0;")
                 ),
                 div(
                   style = "background: #ffffff; border: 1px solid #d9e1e8; border-radius: 6px; padding: 12px; overflow-x: auto;",
                   tableOutput("batch_table")
                 )
        )
      )
    )
  ), # <--- add a comma after sidebarLayout's closing parenthesis
    
        div(
      style = "margin-top: 18px; padding: 12px 16px; background: #ffffff; border-top: 2px solid #d9e1e8; font-size: 11.5px; color: #52606d; border-radius: 0 0 6px 6px;",
      HTML(paste0(
        "<b>Data Privacy:</b> Uploaded CSV files are processed strictly in temporary session RAM and are never saved or logged. ",
        "For sensitive clinical datasets, run locally in RStudio via <code>shiny::runGitHub(\"LoAapp\", \"peterdhart\")</code>.<br>",
        "<b>Suggested Citation:</b> Hart, P. D. (2026). <i>LoAapp: Interactive Subgroup Reliability &amp; Bland-Altman LoA Analyzer</i> (v1.0.0). Zenodo. ",
        "<a href='https://doi.org/10.5281/zenodo.25342567' target='_blank'>https://doi.org/10.5281/zenodo.25342567</a> | ",
        "Source: <a href='https://github.com' target='_blank'>GitHub</a>"
      ))
    )
)

# ==============================================================================
# 4. SERVER LOGIC
# ==============================================================================

server <- function(input, output, session) {
  
  raw_data <- reactive({
    if (input$data_source == "pss") {
      generate_pss_data()
    } else if (input$data_source == "showcase") {
      generate_showcase_data()
    } else {
      req(input$csv_file)
      read.csv(input$csv_file$datapath, stringsAsFactors = FALSE)
    }
  })
  
  output$var_mapping_ui <- renderUI({
    df <- raw_data()
    cols <- names(df)
    num_cols <- cols[sapply(df, is.numeric)]
    
    default_m1 <- if ("PSS4_EMA_Rescaled" %in% num_cols) "PSS4_EMA_Rescaled" else if ("Novel_Device" %in% num_cols) "Novel_Device" else num_cols[1]
    default_m2 <- if ("PSS10_Paper" %in% num_cols) "PSS10_Paper" else if ("Gold_Standard" %in% num_cols) "Gold_Standard" else num_cols[min(2, length(num_cols))]
    default_id <- if ("Subject_ID" %in% cols) "Subject_ID" else cols[1]
    
    tagList(
      selectInput("m1_col", "Method 1 (Y = M1 - M2):", choices = num_cols, selected = default_m1),
      selectInput("m2_col", "Method 2 (Reference):", choices = num_cols, selected = default_m2),
      selectInput("id_col", "Participant ID (Tooltip):", choices = cols, selected = default_id)
    )
  })
  
  # Optional scale item selector (for Cronbach's alpha & 1st factor variance)
  output$scale_items_ui <- renderUI({
    df <- raw_data()
    num_cols <- names(df)[sapply(df, is.numeric)]
    default_items <- grep("^EMA_Item", num_cols, value = TRUE)
    selectInput("scale_items", "Select Raw Scale Items (Optional):",
                choices = num_cols, selected = default_items, multiple = TRUE)
  })
  
    moderator_cols <- reactive({
    df <- raw_data()
    req(input$m1_col, input$m2_col)
    id_like <- grep("id$", names(df), ignore.case = TRUE, value = TRUE)
    exclude <- unique(c(input$m1_col, input$m2_col, input$scale_items, id_like))
    rem <- setdiff(names(df), exclude)
    
    cat_cols <- rem[sapply(df[rem], function(x) is.character(x) || is.factor(x) || length(unique(x)) <= 8)]
    num_cols <- setdiff(rem[sapply(df[rem], is.numeric)], cat_cols)
    list(cat = cat_cols, num = num_cols)
  })
  
    output$color_var_ui <- renderUI({
    mods <- moderator_cols()
    selectInput("color_col", "Color Points By Subgroup:", choices = c("None" = "None", mods$cat))
  })
  
  output$dynamic_filters_ui <- renderUI({
    df <- raw_data()
    mods <- moderator_cols()
    
    cat_ui <- lapply(mods$cat, function(col) {
      vals <- sort(unique(as.character(df[[col]])))
      selectInput(paste0("flt_cat_", col), label = col, choices = vals, selected = vals, multiple = TRUE)
    })
    
    num_ui <- lapply(mods$num, function(col) {
      rng <- range(df[[col]], na.rm = TRUE)
      sliderInput(paste0("flt_num_", col), label = col, min = rng[1], max = rng[2], value = rng)
    })
    
    tagList(cat_ui, num_ui)
  })
  
  # Reset All Filters button observer
  observeEvent(input$reset_filters, {
    df <- raw_data()
    mods <- moderator_cols()
    updateSelectInput(session, "color_col", selected = "None")
    
    for (col in mods$cat) {
      vals <- sort(unique(as.character(df[[col]])))
      updateSelectInput(session, paste0("flt_cat_", col), selected = vals)
    }
    for (col in mods$num) {
      rng <- range(df[[col]], na.rm = TRUE)
      updateSliderInput(session, paste0("flt_num_", col), value = rng)
    }
  })
  
  filtered_data <- reactive({
    df <- raw_data()
    mods <- moderator_cols()
    
    for (col in mods$cat) {
      sel <- input[[paste0("flt_cat_", col)]]
      if (!is.null(sel)) {
        df <- df[as.character(df[[col]]) %in% sel, , drop = FALSE]
      }
    }
    
    for (col in mods$num) {
      rng <- input[[paste0("flt_num_", col)]]
      if (!is.null(rng)) {
        df <- df[!is.na(df[[col]]) & df[[col]] >= rng[1] & df[[col]] <= rng[2], , drop = FALSE]
      }
    }
    df
  })
  
  stats_res <- reactive({
  df <- filtered_data()
  req(input$m1_col, input$m2_col)
  req(all(c(input$m1_col, input$m2_col) %in% names(df)))
  compute_ba_stats(df[[input$m1_col]], df[[input$m2_col]])
})
  
  output$assumption_banner <- renderUI({
    st <- stats_res()
    if (is.null(st)) {
      return(div(class = "warn-banner", "Fewer than 3 valid participants in current filter selection. Widen filters to compute LoA."))
    }
    msgs <- c()
    if (st$n < 20) msgs <- c(msgs, sprintf("Small Subgroup Warning (n = %d < 20): LoA confidence intervals are wide.", st$n))
    if (!is.na(st$slope_p) && st$slope_p < 0.05) {
      msgs <- c(msgs, sprintf("Proportional Bias Detected: OLS slope = %.3f (p = %.4f).", st$slope, st$slope_p))
    }
    if (length(msgs) == 0) return(NULL)
    div(class = "warn-banner", HTML(paste(msgs, collapse = " &nbsp;|&nbsp; ")))
  })
  
  # Top Card: LoA Summary ONLY
  output$loa_card_ui <- renderUI({
    st <- stats_res()
    req(st)
    
    div(class = "kpi-box",
        div(class = "kpi-title", "Limits of Agreement (LoA) & Concordance Summary"),
        div(class = "kpi-grid",
            div(class = "kpi-item",
                div(class = "kpi-label", "Sample (n)"),
                div(class = "kpi-val", st$n)),
            div(class = "kpi-item",
                div(class = "kpi-label", "Mean Bias (95% CI)"),
                div(class = "kpi-val", sprintf("%+.2f", st$mean_bias)),
                div(class = "kpi-ci", sprintf("[%+.2f, %+.2f]", st$bias_ci_low, st$bias_ci_high))),
            div(class = "kpi-item",
                div(class = "kpi-label", "95% LoA [LL, UL]"),
                div(class = "kpi-val", sprintf("[%.2f, %.2f]", st$lower_loa, st$upper_loa)),
                div(class = "kpi-ci", sprintf("LoA ME: ±%.2f", st$loa_me))),
            div(class = "kpi-item",
                div(class = "kpi-label", "% Within LoA"),
                div(class = "kpi-val", sprintf("%.1f%%", st$pct_in_loa)),
                div(class = "kpi-ci", sprintf("RC: %.2f", st$rc))),
            div(class = "kpi-item",
                div(class = "kpi-label", "Lin's CCC (95% CI)"),
                div(class = "kpi-val", sprintf("%.2f", st$ccc)),
                div(class = "kpi-ci", sprintf("[%.2f, %.2f]", st$ccc_ci_low, st$ccc_ci_high)))
        )
    )
  })
  
  # Bottom Cards: Consistency & Absolute Reliability with Exact 95% CIs
  output$reliability_cards_ui <- renderUI({
    st <- stats_res()
    req(st)
    
    fluidRow(
      column(6,
             div(class = "kpi-box",
                 div(class = "kpi-title", "Consistency Reliability (Relative Ranking)"),
                 div(class = "kpi-grid",
                     div(class = "kpi-item",
                         div(class = "kpi-label", "ICC(3,1) (95% CI)"),
                         div(class = "kpi-val", sprintf("%.2f", st$icc_3_1)),
                         div(class = "kpi-ci", sprintf("[%.2f, %.2f]", st$icc_3_1_low, st$icc_3_1_high))),
                     div(class = "kpi-item",
                         div(class = "kpi-label", "SEM_C"),
                         div(class = "kpi-val", sprintf("%.2f", st$sem_c))),
                     div(class = "kpi-item",
                         div(class = "kpi-label", "MDC_C (95%)"),
                         div(class = "kpi-val", sprintf("%.2f", st$mdc_c))),
                     div(class = "kpi-item",
                         div(class = "kpi-label", "CV%_C"),
                         div(class = "kpi-val", sprintf("%.1f%%", st$cv_c)))
                 )
             )
      ),
      column(6,
             div(class = "kpi-box",
                 div(class = "kpi-title", "Absolute Reliability (Penalizes Systematic Bias)"),
                 div(class = "kpi-grid",
                     div(class = "kpi-item",
                         div(class = "kpi-label", "ICC(2,1) (95% CI)"),
                         div(class = "kpi-val", sprintf("%.2f", st$icc_2_1)),
                         div(class = "kpi-ci", sprintf("[%.2f, %.2f]", st$icc_2_1_low, st$icc_2_1_high))),
                     div(class = "kpi-item",
                         div(class = "kpi-label", "SEM_A"),
                         div(class = "kpi-val", sprintf("%.2f", st$sem_a))),
                     div(class = "kpi-item",
                         div(class = "kpi-label", "MDC_A (95%)"),
                         div(class = "kpi-val", sprintf("%.2f", st$mdc_a))),
                     div(class = "kpi-item",
                         div(class = "kpi-label", "CV%_A"),
                         div(class = "kpi-val", sprintf("%.1f%%", st$cv_a)))
                 )
             )
      )
    )
  })
  
  # Optional Scale Internal Consistency & Unidimensionality Card
  output$scale_card_ui <- renderUI({
  req(length(input$scale_items) >= 2)
  df <- filtered_data()
  req(all(input$scale_items %in% names(df)))
  sc <- compute_scale_psychometrics(df[, input$scale_items, drop = FALSE])
  req(sc)
    
    div(class = "kpi-box",
        div(class = "kpi-title", sprintf("Scale Internal Consistency & Factor Unidimensionality (%d Selected Items)", sc$k)),
        div(class = "kpi-grid",
            div(class = "kpi-item",
                div(class = "kpi-label", "Complete Cases (n)"),
                div(class = "kpi-val", sc$n)),
            div(class = "kpi-item",
                div(class = "kpi-label", "Cronbach's Alpha (α)"),
                div(class = "kpi-val", sprintf("%.3f", sc$alpha))),
            div(class = "kpi-item",
                div(class = "kpi-label", "1st Factor % Variance Explained"),
                div(class = "kpi-val", sprintf("%.1f%%", sc$pct_var_1st)))
        )
    )
  })
  
  # Interactive Plotly Bland-Altman Scatter Plot (Zero RColorBrewer warnings)
  output$ba_plot <- renderPlotly({
    df <- filtered_data()
    st <- stats_res()
    req(st)
    
    valid <- complete.cases(df[[input$m1_col]], df[[input$m2_col]])
    df <- df[valid, , drop = FALSE]
    
    use_groups <- (!is.null(input$color_col) && input$color_col != "None")
    grp_vec <- if (use_groups) as.factor(df[[input$color_col]]) else factor("All Participants")
    
    okabe_ito <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#F0E442", "#000000")
    n_lvls <- length(levels(grp_vec))
    pal <- rep(okabe_ito, length.out = n_lvls)
    
    plot_df <- data.frame(
      ID = df[[input$id_col]],
      M1 = df[[input$m1_col]],
      M2 = df[[input$m2_col]],
      Mean = st$ba_mean,
      Diff = st$ba_diff,
      Group = grp_vec
    )
    
    x_min <- min(plot_df$Mean) - 0.05 * diff(range(plot_df$Mean))
    x_max <- max(plot_df$Mean) + 0.05 * diff(range(plot_df$Mean))
    
    x_seq <- seq(min(plot_df$Mean), max(plot_df$Mean), length.out = 50)
    y_ols <- predict(st$ols_fit, newdata = data.frame(ba_mean = x_seq))
    
    p <- plot_ly(
      data = plot_df,
      x = ~Mean, y = ~Diff, color = ~Group, colors = pal,
      type = "scatter", mode = "markers",
      marker = list(size = 8, opacity = 0.72),
      text = ~paste0("<b>ID:</b> ", ID,
                     "<br><b>Subgroup:</b> ", Group,
                     "<br><b>M1:</b> ", round(M1, 2), " | <b>M2:</b> ", round(M2, 2),
                     "<br><b>Mean:</b> ", round(Mean, 2),
                     "<br><b>Diff (M1 - M2):</b> ", sprintf("%+.2f", Diff)),
      hoverinfo = "text"
    ) %>%
      add_lines(x = x_seq, y = y_ols, name = "Proportional Bias (OLS)",
                line = list(color = "#2c3e50", dash = "dot", width = 1.8), inherit = FALSE) %>%
      layout(
        xaxis = list(title = paste0("Mean of ", input$m1_col, " and ", input$m2_col), range = c(x_min, x_max), zeroline = FALSE),
        yaxis = list(title = paste0("Difference (", input$m1_col, " - ", input$m2_col, ")"), zeroline = TRUE, zerolinecolor = "#bdc3c7"),
        legend = list(orientation = "h", y = -0.18),
        shapes = list(
          list(type = "rect", x0 = x_min, x1 = x_max, y0 = st$upper_ci_low, y1 = st$upper_ci_high,
               fillcolor = "rgba(217, 83, 79, 0.12)", line = list(width = 0)),
          list(type = "rect", x0 = x_min, x1 = x_max, y0 = st$lower_ci_low, y1 = st$lower_ci_high,
               fillcolor = "rgba(217, 83, 79, 0.12)", line = list(width = 0)),
          list(type = "rect", x0 = x_min, x1 = x_max, y0 = st$bias_ci_low, y1 = st$bias_ci_high,
               fillcolor = "rgba(41, 128, 185, 0.12)", line = list(width = 0)),
          list(type = "line", x0 = x_min, x1 = x_max, y0 = st$mean_bias, y1 = st$mean_bias,
               line = list(color = "#2980b9", width = 2)),
          list(type = "line", x0 = x_min, x1 = x_max, y0 = st$upper_loa, y1 = st$upper_loa,
               line = list(color = "#d9534f", width = 1.8, dash = "dash")),
          list(type = "line", x0 = x_min, x1 = x_max, y0 = st$lower_loa, y1 = st$lower_loa,
               line = list(color = "#d9534f", width = 1.8, dash = "dash"))
        ),
        annotations = list(
          list(x = x_max, y = st$upper_loa, text = sprintf("UL: %+.2f", st$upper_loa),
               xanchor = "right", yanchor = "bottom", showarrow = FALSE, font = list(color = "#c0392b", size = 11)),
          list(x = x_max, y = st$mean_bias, text = sprintf("Bias: %+.2f", st$mean_bias),
               xanchor = "right", yanchor = "bottom", showarrow = FALSE, font = list(color = "#2980b9", size = 11)),
          list(x = x_max, y = st$lower_loa, text = sprintf("LL: %+.2f", st$lower_loa),
               xanchor = "right", yanchor = "top", showarrow = FALSE, font = list(color = "#c0392b", size = 11))
        )
      )
    p
  })
  
  # 300-DPI Publication-Ready Static PNG Download (Pure Base R Graphics)
  output$download_plot_300dpi <- downloadHandler(
    filename = function() {
      paste0("BlandAltman_300DPI_", Sys.Date(), ".png")
    },
    content = function(file) {
      df <- filtered_data()
      st <- stats_res()
      req(st)
      
      valid <- complete.cases(df[[input$m1_col]], df[[input$m2_col]])
      df <- df[valid, , drop = FALSE]
      
      use_groups <- (!is.null(input$color_col) && input$color_col != "None")
      grp_vec <- if (use_groups) as.factor(df[[input$color_col]]) else factor("All Participants")
      okabe_ito <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#F0E442", "#000000")
      pt_cols <- adjustcolor(okabe_ito[as.numeric(grp_vec)], alpha.f = 0.72)
      
      png(file, width = 8, height = 5.5, units = "in", res = 300)
      par(mar = c(4.5, 4.5, 3, 1.5), family = "sans")
      
      y_lim <- range(c(st$ba_diff, st$upper_ci_high, st$lower_ci_low))
      y_pad <- 0.08 * diff(y_lim)
      y_lim <- c(y_lim[1] - y_pad, y_lim[2] + y_pad)
      
      plot(st$ba_mean, st$ba_diff, type = "n",
           xlab = paste0("Mean of ", input$m1_col, " and ", input$m2_col),
           ylab = paste0("Difference (", input$m1_col, " - ", input$m2_col, ")"),
           main = sprintf("Bland-Altman Limits of Agreement Plot (n = %d)", st$n),
           ylim = y_lim, las = 1, cex.lab = 1.05, cex.main = 1.1)
      grid(col = "gray90", lty = "dotted")
      
      usr <- par("usr")
      rect(usr[1], st$upper_ci_low, usr[2], st$upper_ci_high, col = rgb(0.85, 0.33, 0.31, 0.15), border = NA)
      rect(usr[1], st$lower_ci_low, usr[2], st$lower_ci_high, col = rgb(0.85, 0.33, 0.31, 0.15), border = NA)
      rect(usr[1], st$bias_ci_low, usr[2], st$bias_ci_high, col = rgb(0.16, 0.50, 0.73, 0.15), border = NA)
      
      abline(h = st$mean_bias, col = "#2980b9", lwd = 2)
      abline(h = c(st$upper_loa, st$lower_loa), col = "#d9534f", lwd = 1.8, lty = 2)
      abline(st$ols_fit, col = "#2c3e50", lwd = 1.5, lty = 3)
      
      points(st$ba_mean, st$ba_diff, pch = 16, cex = 1.1, col = pt_cols)
      
      text(usr[2], st$upper_loa, sprintf("UL: %+.2f ", st$upper_loa), adj = c(1, -0.4), col = "#c0392b", cex = 0.85, font = 2)
      text(usr[2], st$mean_bias, sprintf("Bias: %+.2f ", st$mean_bias), adj = c(1, -0.4), col = "#2980b9", cex = 0.85, font = 2)
      text(usr[2], st$lower_loa, sprintf("LL: %+.2f ", st$lower_loa), adj = c(1, 1.4), col = "#c0392b", cex = 0.85, font = 2)
      
      if (use_groups) {
        legend("topleft", legend = levels(grp_vec), pch = 16, col = okabe_ito[seq_along(levels(grp_vec))],
               bty = "n", cex = 0.85)
      }
      box()
      dev.off()
    }
  )
  
  # Batch Subgroup Comparison Table (Table 1 Generator)
  output$batch_group_ui <- renderUI({
    mods <- moderator_cols()
    selectInput("batch_cat_col", "Select Subgroup Variable for Side-by-Side Table 1:",
                choices = mods$cat)
  })
  
    batch_table_df <- reactive({
    df <- raw_data()
    req(input$m1_col, input$m2_col, input$batch_cat_col)
    req(all(c(input$m1_col, input$m2_col, input$batch_cat_col) %in% names(df)))
    
    format_row <- function(label, sub_df) {
      st <- compute_ba_stats(sub_df[[input$m1_col]], sub_df[[input$m2_col]])
      if (is.null(st)) return(NULL)
      data.frame(
        Cohort_Subgroup = label,
        n = st$n,
        Bias = sprintf("%+.2f", st$mean_bias),
        LoA_95 = sprintf("[%.2f, %.2f]", st$lower_loa, st$upper_loa),
        ME = sprintf("±%.2f", st$loa_me),
        Pct_LoA = sprintf("%.1f%%", st$pct_in_loa),
        CCC_95CI = sprintf("%.2f [%.2f, %.2f]", st$ccc, st$ccc_ci_low, st$ccc_ci_high),
        ICC31_95CI = sprintf("%.2f [%.2f, %.2f]", st$icc_3_1, st$icc_3_1_low, st$icc_3_1_high),
        SEM_C = sprintf("%.2f", st$sem_c),
        MDC_C = sprintf("%.2f", st$mdc_c),
        ICC21_95CI = sprintf("%.2f [%.2f, %.2f]", st$icc_2_1, st$icc_2_1_low, st$icc_2_1_high),
        SEM_A = sprintf("%.2f", st$sem_a),
        MDC_A = sprintf("%.2f", st$mdc_a),
        stringsAsFactors = FALSE
      )
    }
    rows <- list(format_row("Overall Sample", df))
    lvls <- sort(unique(as.character(df[[input$batch_cat_col]])))
    for (lv in lvls) {
      sub_d <- df[as.character(df[[input$batch_cat_col]]) == lv, , drop = FALSE]
      rows[[length(rows) + 1]] <- format_row(paste0(input$batch_cat_col, ": ", lv), sub_d)
    }
    do.call(rbind, rows)
  })
  output$batch_table <- renderTable({
    batch_table_df()
  }, striped = TRUE, hover = TRUE, bordered = TRUE)
  output$download_batch_table <- downloadHandler(
    filename = function() {
      paste0("Table1_Batch_Subgroups_", Sys.Date(), ".csv")
    },
    content = function(file) {
      write.csv(batch_table_df(), file, row.names = FALSE)
    }
  )
  output$download_summary <- downloadHandler(
    filename = function() {
      paste0("BA_Active_Subgroup_Summary_", Sys.Date(), ".csv")
    },
    content = function(file) {
      st <- stats_res()
      req(st)
      out_df <- data.frame(
        n = st$n,
        Mean_Bias = round(st$mean_bias, 3),
        Bias_95CI_Low = round(st$bias_ci_low, 3),
        Bias_95CI_High = round(st$bias_ci_high, 3),
        Lower_LoA = round(st$lower_loa, 3),
        Upper_LoA = round(st$upper_loa, 3),
        LoA_95_ME = round(st$loa_me, 3),
        Pct_Within_LoA = round(st$pct_in_loa, 2),
        Repeatability_Coeff = round(st$rc, 3),
        Lins_CCC = round(st$ccc, 3),
        CCC_95CI_Low = round(st$ccc_ci_low, 3),
        CCC_95CI_High = round(st$ccc_ci_high, 3),
        ICC_3_1 = round(st$icc_3_1, 3),
        ICC31_95CI_Low = round(st$icc_3_1_low, 3),
        ICC31_95CI_High = round(st$icc_3_1_high, 3),
        SEM_Consistency = round(st$sem_c, 3),
        MDC_Consistency = round(st$mdc_c, 3),
        CV_Pct_Consistency = round(st$cv_c, 2),
        ICC_2_1 = round(st$icc_2_1, 3),
        ICC21_95CI_Low = round(st$icc_2_1_low, 3),
        ICC21_95CI_High = round(st$icc_2_1_high, 3),
        SEM_Agreement = round(st$sem_a, 3),
        MDC_Agreement = round(st$mdc_a, 3),
        CV_Pct_Agreement = round(st$cv_a, 2),
        OLS_Slope = round(st$slope, 4),
        OLS_Slope_P = round(st$slope_p, 4)
      )
      write.csv(out_df, file, row.names = FALSE)
    }
  )
}
shinyApp(ui = ui, server = server)


##############################################################
# TWO-SAMPLE SURVIVAL PROBABILITY ANALYSIS
#
#
# NONPARAMETRIC SECTION 
#   - KM-based TSSPC
#   - Half-tie LLP
#   - Greenwood variance
#   - Logit-transformed LLP 95% CI
#   - Kaplan-Meier curves
#   - Median survival time
#   - Unadjusted HR with 95% CI
#   - Log-rank test p-value
#
# SEMIPARAMETRIC SECTION
#   - Cox-based survival probability curves
#   - Category-specific Cox LLP and HR
#   - Logit-transformed 95% CI for Cox LLP
#   - combined Cox LLP for exactly two categories
#   - logit-transformed 95% CI for combined Cox LLP (Delta-method)
#
##############################################################


library(shiny)
library(dplyr)
library(ggplot2)
library(grid)
library(survival)

# Mentioning the allowed size of the file
options(
  shiny.maxRequestSize = 500 * 1024^2
)


##############################################################
# HELPER FUNCTIONS
##############################################################

format_p_value <- function(p) {
  
  if (length(p) == 0 || is.na(p)) {
    return("NA")
  }
  
  if (p < 0.001) {
    return("< 0.001")
  }
  
  sprintf("%.3f", p)
}


format_number <- function(x, digits = 3) {
  
  output <- rep(
    "NA",
    length(x)
  )
  
  valid <- !is.na(x)
  
  output[valid] <- sprintf(
    paste0("%.", digits, "f"),
    x[valid]
  )
  
  output
}


##############################################################
# NONPARAMETRIC HALF-TIE LLP
##############################################################

make_survival_probability_curve <- function(
    dat,
    tau = NULL
) {
  
  dat <- dat %>%
    dplyr::filter(
      !is.na(time),
      !is.na(status),
      !is.na(arm)
    )
  
  if (length(unique(dat$arm)) < 2) {
    
    stop(
      "Both control and treatment observations are required."
    )
  }
  
  control_event_times <- dat$time[
    dat$arm == "Control" &
      dat$status == 1
  ]
  
  if (length(control_event_times) == 0) {
    
    stop(
      "The control arm has no observed events."
    )
  }
  
  if (is.null(tau)) {
    
    tau <- max(
      control_event_times,
      na.rm = TRUE
    )
  }
  
  ############################################################
  # SUPPORT CHECK THROUGH THE LAST CONTROL EVENT TIME
  ############################################################
  
  treatment_times <- dat$time[dat$arm == "Treatment"]
  treatment_event_times <- dat$time[
    dat$arm == "Treatment" &
      dat$status == 1
  ]
  
  last_treatment_followup <- max(treatment_times, na.rm = TRUE)
  
  last_treatment_event <- if (length(treatment_event_times) > 0) {
    max(treatment_event_times, na.rm = TRUE)
  } else {
    NA_real_
  }

  
  treatment_dat <- dat %>%
    dplyr::filter(arm == "Treatment")

  treatment_fit <- survfit(
    Surv(time, status) ~ 1,
    data = treatment_dat
  )

  last_treatment_survival <- if (length(treatment_fit$surv) > 0) {
    tail(treatment_fit$surv, 1)
  } else {
    1
  }

  support_tol <- 1e-12

  if (
    last_treatment_followup < tau &&
    last_treatment_survival > support_tol
  ) {
    stop(
      paste0(
        "Treatment-arm survival is not estimable through the last ",
        "control event time. Last treatment follow-up = ",
        signif(last_treatment_followup, 6),
        "; treatment survival at the end of follow-up = ",
        signif(last_treatment_survival, 6),
        "; last control event time = ",
        signif(tau, 6),
        "."
      )
    )
  }
  
  event_times <- sort(
    unique(
      dat$time[
        dat$status == 1 &
          dat$time <= tau
      ]
    )
  )
  
  if (length(event_times) == 0) {
    
    stop(
      "No event times are available at or before tau."
    )
  }
  
  S0 <- 1
  S1 <- 1
  
  curve_points <- data.frame(x = 1, y = 1, pattern = "start")
  
  step_table <- data.frame()
  
  for (t in event_times) {
    
    ##########################################################
    # NUMBERS AT RISK
    ##########################################################
    
    Y0 <- sum(
      dat$arm == "Control" &
        dat$time >= t
    )
    
    Y1 <- sum(
      dat$arm == "Treatment" &
        dat$time >= t
    )
    
    ##########################################################
    # NUMBERS OF EVENTS
    ##########################################################
    
    d0 <- sum(
      dat$arm == "Control" &
        dat$time == t &
        dat$status == 1
    )
    
    d1 <- sum(
      dat$arm == "Treatment" &
        dat$time == t &
        dat$status == 1
    )
    
    ##########################################################
    # SURVIVAL BEFORE AND AFTER TIME t
    ##########################################################
    
    S0_before <- S0
    S1_before <- S1
    
    S0_after <- if (Y0 > 0) {
      
      S0_before * (1 - d0 / Y0)
      
    } else {
      
      S0_before
    }
    
    S1_after <- if (Y1 > 0) {
      
      S1_before * (1 - d1 / Y1)
      
    } else {
      
      S1_before
    }
    
    ##########################################################
    # CONTROL CUMULATIVE-INCIDENCE JUMP
    ##########################################################
    
    deltaF0 <- if (
      d0 > 0 &&
      Y0 > 0
    ) {
      
      S0_before *
        (d0 / Y0)
      
    } else {
      
      0
    }
    
    ##########################################################
    # HALF-TIE SURVIVAL AND LLP CONTRIBUTION
    ##########################################################
    
    H_half <- (S1_before + S1_after) / 2
    
    llp_term <- H_half * deltaF0
    
    step_table <- dplyr::bind_rows(
      step_table,
      data.frame(
        time = t,
        Y0 = Y0,
        d0 = d0,
        Y1 = Y1,
        d1 = d1,
        S0_before = S0_before,
        S0_after = S0_after,
        S1_before = S1_before,
        S1_after = S1_after,
        deltaF0 = deltaF0,
        H_half = H_half,
        tie = d0 > 0 & d1 > 0,
        llp_term = llp_term
      )
    )
    
    ##########################################################
    # BUILD TSSPC
    ##########################################################
    
    # Control event only
    if (
      d0 > 0 &&
      d1 == 0
    ) {
      
      curve_points <- dplyr::bind_rows(
        curve_points,
        data.frame(
          x = S0_after,
          y = S1_before,
          pattern = "horizontal"
        )
      )
    }
    
    # Treatment event only
    if (
      d0 == 0 &&
      d1 > 0
    ) {
      
      curve_points <- dplyr::bind_rows(
        curve_points,
        data.frame(
          x = S0_before,
          y = S1_after,
          pattern = "vertical"
        )
      )
    }
    
    # Tied events: direct pre-event -> post-event diagonal.
    if (
      d0 > 0 &&
      d1 > 0
    ) {
      curve_points <- dplyr::bind_rows(
        curve_points,
        data.frame(
          x = S0_after,
          y = S1_after,
          pattern = "diagonal tie"
        )
      )
    }
    
    S0 <- S0_after
    S1 <- S1_after
  }
  
  ############################################################
  # HALF-TIE LLP
  ############################################################
  
  LLP <- sum(
    step_table$llp_term,
    na.rm = TRUE
  )
  
  ############################################################
  # HALF-TIE Q1
  ############################################################
  
  calculate_Q1_half <- function(u, tab)
  {
    part1 <- 0.5 * sum(
      
      tab$S1_after[
        tab$d0 > 0 &
          tab$time >= u
      ] *
        
        tab$deltaF0[
          tab$d0 > 0 &
            tab$time >= u
        ],
      
      na.rm = TRUE
    )
    
    part2 <- 0.5 * sum(
      
      tab$S1_before[
        tab$d0 > 0 &
          tab$time > u
      ] *
        
        tab$deltaF0[
          tab$d0 > 0 &
            tab$time > u
        ],
      
      na.rm = TRUE
    )
    
    part1 + part2
  }
  
  step_table$Q1_half <- vapply(
    step_table$time,
    calculate_Q1_half,
    numeric(1),
    tab = step_table
  )
  
  ############################################################
  # HALF-TIE L AND Q0
  #
  # Supplement:
  # L_half(u,t0max) =
  #   sum_{j: u <= t0j <= t0max} H_half(t0j) DeltaF0(t0j)
  #
  # Q0_half(u,t0max) =
  #   H_half(u) S0(u-) - L_half(u,t0max)
  ############################################################
  
  calculate_L_half <- function(u, tab)
  {
    idx <- tab$d0 > 0 &
      tab$time >= u
    
    sum(
      tab$H_half[idx] *
        tab$deltaF0[idx],
      na.rm = TRUE
    )
  }
  
  step_table$L_half <- vapply(
    step_table$time,
    calculate_L_half,
    numeric(1),
    tab = step_table
  )
  
  step_table$Q0_half <-
    step_table$H_half *
    step_table$S0_before -
    step_table$L_half
  
  ############################################################
  # GREENWOOD VARIANCE
  ############################################################
  
  var_treatment <- sum(
    
    ifelse(
      
      step_table$d1 > 0 &
        step_table$Y1 >
        step_table$d1,
      
      step_table$Q1_half^2 *
        step_table$d1 /
        (
          step_table$Y1 *
            (
              step_table$Y1 -
                step_table$d1
            )
        ),
      
      0
    ),
    
    na.rm = TRUE
  )
  
  var_control <- sum(
    ifelse(
      step_table$d0 > 0 & step_table$Y0 > step_table$d0,
      
      step_table$Q0_half^2 * step_table$d0 / 
        (step_table$Y0 * (step_table$Y0 - step_table$d0)),
      0
    ),
    
    na.rm = TRUE
  )
  
  var_LLP <- var_treatment + var_control
  
  SE_LLP <- sqrt(var_LLP)
  
  ############################################################
  # LOGIT-TRANSFORMED LLP CI
  ############################################################
  
  eps <- 1e-8
  
  LLP_safe <- min(max(LLP, eps), 1 - eps)
  
  logit_LLP <- qlogis(LLP_safe)
  
  SE_logit <- SE_LLP / (LLP_safe * (1 - LLP_safe))
  
  CI_lower <- plogis(logit_LLP - 1.96 * SE_logit)
  
  CI_upper <- plogis(logit_LLP + 1.96 * SE_logit)
  
  list(
    tau = tau,
    last_treatment_event = last_treatment_event,
    last_treatment_followup = last_treatment_followup,
    last_treatment_survival = last_treatment_survival,
    curve_points = curve_points,
    step_table = step_table,
    LLP = LLP,
    variance = var_LLP,
    SE = SE_LLP,
    CI_lower = CI_lower,
    CI_upper = CI_upper
  )
}


##############################################################
# KAPLAN-MEIER, MEDIAN SURVIVAL, HR CI, LOG-RANK
##############################################################

make_km_statistics <- function(dat) {
  
  groups <- levels(
    droplevels(
      factor(
        dat$strata
      )
    )
  )
  
  all_curves <- data.frame()
  all_stats <- data.frame()
  
  for (g in groups) {
    
    dg <- dat %>%
      dplyr::filter(
        strata == g
      ) %>%
      droplevels()
    
    if (
      length(
        unique(
          dg$arm
        )
      ) < 2
    ) {
      next
    }
    
    ##########################################################
    # KAPLAN-MEIER MODEL
    ##########################################################
    
    fit_km <- tryCatch(
      
      survfit(Surv(time, status) ~ arm, data = dg),
      
      error = function(e) NULL
    )
    
    if (is.null(fit_km)) {
      next
    }
    
    km_sum <- summary(fit_km, censored = TRUE)
    
    if (length(km_sum$time) > 0) 
    {
      curve_temp <- data.frame(
        time = km_sum$time,
        surv = km_sum$surv,
        
        arm = sub(
          "^arm=",
          "",
          as.character(
            km_sum$strata
          )
        ),
        
        strata = g
      )
      
      start_temp <- data.frame(
        time = 0,
        surv = 1,
        
        arm = c(
          "Control",
          "Treatment"
        ),
        
        strata = g
      )
      
      all_curves <- dplyr::bind_rows(
        all_curves,
        start_temp,
        curve_temp
      )
    }
    
    ##########################################################
    # MEDIAN SURVIVAL
    ##########################################################
    
    km_table <- summary(
      fit_km
    )$table
    
    med_control <- NA_real_
    med_treatment <- NA_real_
    
    if (!is.null(dim(km_table))) 
    {
      idx_control <- grep(
        "Control",
        rownames(
          km_table
        )
      )
      
      idx_treatment <- grep(
        "Treatment",
        rownames(
          km_table
        )
      )
      
      if (length(idx_control) > 0) 
      {
        med_control <- km_table[
          idx_control[1],
          "median"
        ]
      }
      
      if (length(idx_treatment) > 0) 
      {
        med_treatment <- km_table[
          idx_treatment[1],
          "median"
        ]
      }
    }
    
    ##########################################################
    # UNADJUSTED HR WITH 95% CI
    ##########################################################
    
    fit_hr <- tryCatch(
      
      coxph(Surv(time, status) ~ arm, data = dg),
      
      error = function(e) NULL
    )
    
    if (is.null(fit_hr)) {
      
      HR <- NA_real_
      HR_lower <- NA_real_
      HR_upper <- NA_real_
      
    } else {
      
      beta_hr <- as.numeric(coef(fit_hr)[1])
      
      se_hr <- sqrt(vcov(fit_hr)[1, 1])
      
      HR <- exp(beta_hr)
      
      HR_lower <- exp(beta_hr - 1.96 * se_hr)
      
      HR_upper <- exp(beta_hr + 1.96 * se_hr)
    }
    
    ##########################################################
    # LOG-RANK TEST
    ##########################################################
    
    logrank_fit <- tryCatch(
      
      survdiff(Surv(time, status) ~ arm, data = dg),
      
      error = function(e) NULL
    )
    
    logrank_p <- if (is.null(logrank_fit)) {
      
      NA_real_
      
    } else {
      
      pchisq(logrank_fit$chisq, df = length(logrank_fit$n) - 1, 
             lower.tail = FALSE)
    }
    
    all_stats <- dplyr::bind_rows(
      all_stats,
      data.frame(
        category = g,
        median_control = med_control,
        median_treatment = med_treatment,
        HR = HR,
        HR_lower = HR_lower,
        HR_upper = HR_upper,
        logrank_p = logrank_p
      )
    )
  }
  
  list(
    curves = all_curves,
    statistics = all_stats
  )
}


##############################################################
# SEMIPARAMETRIC COX MODEL
##############################################################

make_cox_probability_curves <- function(
    dat,
    use_modifier = FALSE,
    covariates = NULL,
    combine_categories = NULL
) {
  
  dat <- dat %>%
    dplyr::filter(
      !is.na(time),
      !is.na(status),
      !is.na(arm),
      !is.na(strata)
    ) %>%
    dplyr::mutate(
      A = ifelse(arm == "Treatment", 1, 0),
      strata = droplevels(factor(strata))
    )
  
  ############################################################
  # PREPARE COVARIATES
  ############################################################
  
  if (!is.null(covariates) && length(covariates) > 0) {
    
    for (v in covariates) {
      
      if (is.character(dat[[v]])) {
        dat[[v]] <- factor(dat[[v]])
      }
      
      if (is.factor(dat[[v]])) {
        dat[[v]] <- droplevels(dat[[v]])
        
        if (nlevels(dat[[v]]) < 2) {
          stop(
            paste0(
              "Covariate '", v,
              "' has fewer than two observed levels."
            )
          )
        }
      }
    }
  }
  
  ############################################################
  # BUILD MODEL FORMULA
  ############################################################
  
  if (!use_modifier &&
      (is.null(covariates) || length(covariates) == 0)) {
    
    model_formula <- Surv(time, status) ~ A
  }
  
  if (!use_modifier &&
      !is.null(covariates) && length(covariates) > 0) {
    
    covariate_text <- paste(
      paste0("`", covariates, "`"),
      collapse = " + "
    )
    
    model_formula <- as.formula(
      paste("Surv(time, status) ~ A +", covariate_text)
    )
  }
  
  if (use_modifier &&
      (is.null(covariates) || length(covariates) == 0)) {
    
    model_formula <- Surv(time, status) ~ A * strata
  }
  
  if (use_modifier &&
      !is.null(covariates) && length(covariates) > 0) {
    
    covariate_text <- paste(
      paste0("`", covariates, "`"),
      collapse = " + "
    )
    
    model_formula <- as.formula(
      paste("Surv(time, status) ~ A * strata +", covariate_text)
    )
  }
  
  ############################################################
  # FIT COX MODEL
  ############################################################
  
  fit <- coxph(
    model_formula,
    data = dat,
    x = TRUE,
    model = TRUE
  )
  
  beta <- coef(fit)
  V <- vcov(fit)
  
  if (anyNA(beta)) {
    stop(
      paste(
        "One or more Cox model coefficients cannot be estimated due to insufficient information or redundant predictors."
      )
    )
  }
  
  modifier_levels <- if (use_modifier) {
    levels(dat$strata)
  } else {
    "Overall"
  }
  
  ############################################################
  # HELPER: REFERENCE PROFILE
  ############################################################
  
  make_profile <- function(A_value, modifier_value = NULL) {
    
    if (use_modifier) {
      profile <- data.frame(
        A = A_value,
        strata = factor(
          modifier_value,
          levels = levels(dat$strata)
        )
      )
    } else {
      profile <- data.frame(A = A_value)
    }
    
    if (!is.null(covariates) && length(covariates) > 0) {
      
      for (v in covariates) {
        
        if (is.numeric(dat[[v]])) {
          reference_value <- median(dat[[v]], na.rm = TRUE)
          profile[[v]] <- reference_value
        } else {
          reference_value <- levels(dat[[v]])[1]
          profile[[v]] <- factor(
            reference_value,
            levels = levels(dat[[v]])
          )
        }
      }
    }
    
    profile
  }
  
  make_design_vector <- function(profile) {
    
    design <- model.matrix(
      delete.response(terms(fit)),
      data = profile,
      contrasts.arg = fit$contrasts,
      xlev = fit$xlevels
    )
    
    out <- as.numeric(
      design[, names(beta), drop = FALSE]
    )
    names(out) <- names(beta)
    out
  }
  
  ############################################################
  # CATEGORY-SPECIFIC COX LLP + DELTA-METHOD CI
  ############################################################
  
  all_curves <- data.frame()
  all_results <- data.frame()
  contrast_list <- list()
  
  for (g in modifier_levels) {
    
    if (use_modifier) {
      X0 <- make_design_vector(make_profile(0, g))
      X1 <- make_design_vector(make_profile(1, g))
    } else {
      X0 <- make_design_vector(make_profile(0))
      X1 <- make_design_vector(make_profile(1))
    }
    
    contrast <- X1 - X0
    
    ##########################################################
    # TREATMENT LOG HR
    ##########################################################
    
    eta <- sum(contrast * beta)
    
    var_eta <- as.numeric(
      t(contrast) %*% V %*% contrast
    )
    var_eta <- max(var_eta, 0)
    se_eta <- sqrt(var_eta)
    
    ##########################################################
    # HR AND HR CI
    ##########################################################
    
    HR <- exp(eta)
    HR_lower <- exp(eta - 1.96 * se_eta)
    HR_upper <- exp(eta + 1.96 * se_eta)
    
    ##########################################################
    # COX LLP
    ##########################################################
    
    LLP <- plogis(-eta)
    
    ##########################################################
    # LOGIT-TRANSFORMED COX LLP 95% CI
    #
    # LLP = expit(-eta), where eta = c' beta
    #
    # logit(LLP) = -eta
    # Var{logit(LLP_hat)} = Var(eta_hat) = c' V c
    #
    # Construct the CI on the logit scale and transform back:
    #   lower = expit[-eta - 1.96 SE(eta)]
    #   upper = expit[-eta + 1.96 SE(eta)]
    #
    # This guarantees that the confidence interval remains
    # strictly between 0 and 1.
    ##########################################################
    
    logit_LLP <- -eta
    SE_logit_LLP <- se_eta
    variance_logit_LLP <- var_eta
    
    LLP_lower <- plogis(
      logit_LLP - 1.96 * SE_logit_LLP
    )
    
    LLP_upper <- plogis(
      logit_LLP + 1.96 * SE_logit_LLP
    )
    
    ##########################################################
    # COX TSSPC CURVE FOR ORIGINAL CATEGORY
    ##########################################################
    
    x <- seq(0.001, 0.999, length.out = 400)
    y <- x^HR
    
    all_curves <- dplyr::bind_rows(
      all_curves,
      data.frame(
        x = x,
        y = y,
        strata = g
      )
    )
    
    all_results <- dplyr::bind_rows(
      all_results,
      data.frame(
        category = g,
        log_HR = eta,
        SE_log_HR = se_eta,
        HR = HR,
        HR_lower = HR_lower,
        HR_upper = HR_upper,
        LLP = LLP,
        logit_LLP = logit_LLP,
        SE_logit_LLP = SE_logit_LLP,
        variance_logit_LLP = variance_logit_LLP,
        CI_lower = LLP_lower,
        CI_upper = LLP_upper
      )
    )
    
    contrast_list[[g]] <- contrast
  }
  
  combined_result <- NULL
  
  list(
    fit = fit,
    curve_points = all_curves,
    results = all_results,
    combined_result = combined_result,
    contrasts = contrast_list
  )
}

##############################################################
# USER INTERFACE
##############################################################

# Guidance displayed directly below each variable selector.
variable_help <- function(message) {
  tags$div(
    class = "help-block",
    style = "font-size: 12px; color: #666; margin-top: -10px; margin-bottom: 15px;",
    message
  )
}

ui <- fluidPage(
  
  titlePanel(
    "Two-Sample Survival Probability Analysis"
  ),
  
  sidebarLayout(
    
    sidebarPanel(
      
      fileInput(
        "file",
        "Upload CSV file",
        accept = ".csv"
      ),
      
      uiOutput(
        "column_selectors"
      ),
      
      uiOutput(
        "arm_selectors"
      ),
      
      selectInput(
        "status_coding",
        "Status/censor coding",
        
        choices = c(
          "1 = censored, 0 = event" = "censor1",
          "1 = event, 0 = censored" = "event1"
        ),
        
        selected = "censor1"
      ),
      variable_help("Select the coding convention used in your dataset."),
      
      hr(),
      
      checkboxGroupInput(
        inputId = "analysis_methods",
        label = "Select analysis method(s)",
        
        choices = c(
          "Non-parametric" = "nonparametric",
          "Semiparametric" = "semiparametric"
        ),
        
        selected = c(
          "nonparametric",
          "semiparametric"
        )
      ),
      
      hr(),
      
      checkboxInput(
        "use_modifier",
        "Include categorical effect modifier",
        value = FALSE
      ),
      
      conditionalPanel(
        condition = "input.use_modifier == true",
        
        selectInput(
          "strata_col",
          "Categorical effect modifier",
          choices = NULL
        ),
        variable_help("Variable type: Categorical"),
        
        selectizeInput(
          "selected_categories",
          "Select categories",
          choices = NULL,
          multiple = TRUE,
          
          options = list(
            plugins = list("remove_button"),
            placeholder = "All categories are selected initially"
          )
        ),
        variable_help("Select at least two categories for analysis.")
      ),
      
      hr(),
      
      checkboxInput(
        "use_covariates",
        "Adjust Cox model for covariate(s)",
        value = FALSE
      ),
      
      conditionalPanel(
        condition = "input.use_covariates == true",
        
        selectizeInput(
          "covariate_cols",
          "Covariate(s)",
          choices = NULL,
          multiple = TRUE,
          
          options = list(
            plugins = list(
              "remove_button"
            ),
            
            placeholder =
              "Select one or more covariates"
          )
        ),
        variable_help("Variable type: Numeric or categorical")
      )
    ),
    
    mainPanel(
      
      conditionalPanel(
        condition = paste0(
          "input.analysis_methods != null && ",
          "input.analysis_methods.indexOf(",
          "'nonparametric') >= 0"
        ),
        
        h3(
          "Non-parametric Analysis"
        ),
        
        plotOutput(
          "llp_plot",
          height = "700px"
        ),

        # Show explicit reasons when selected categories cannot be graphed.
        # This is a separate Shiny UI element so the message cannot be
        # clipped by the ggplot plotting region.
        uiOutput(
          "llp_category_note"
        ),
        
        plotOutput(
          "km_plot",
          height = "auto"
        ),
        
        hr()
      ),
      
      conditionalPanel(
        condition = paste0(
          "input.analysis_methods != null && ",
          "input.analysis_methods.indexOf(",
          "'semiparametric') >= 0"
        ),
        
        h3(
          "Semiparametric Analysis"
        ),
        
        plotOutput(
          "cox_plot",
          height = "700px"
        ),
        uiOutput("cox_diagnostics")
      )
    )
  )
)


##############################################################
# SERVER
##############################################################

server <- function(
    input,
    output,
    session
) {
  
  ############################################################
  # READ DATA
  ############################################################
  
  raw_data <- reactive({
    
    req(
      input$file
    )
    
    df <- read.csv(
      input$file$datapath,
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
    original <- names(df)
    validate(need(length(original) > 0, "The uploaded CSV has no columns."),
             need(!anyNA(original) && all(nzchar(trimws(original))),
                  "Every input column must have a nonempty name."),
             need(!anyDuplicated(original),
                  "Input column names must be unique. Please rename duplicate headers."))
    # Every uploaded variable gets an independent internal ID. These IDs cannot
    # conflict with generated analysis variables (.app_*).
    names(df) <- sprintf("v_%05d", seq_along(original))
    attr(df, "original_column_names") <- original
    df
  })

  column_choices <- reactive({
    df <- raw_data()
    stats::setNames(names(df), attr(df, "original_column_names"))
  })

  display_name <- function(internal, df) {
    ids <- names(df)
    original <- attr(df, "original_column_names")
    i <- match(internal, ids)
    ifelse(is.na(i), internal, original[i])
  }
  
  
  ############################################################
  # COLUMN SELECTORS
  ############################################################
  
  output$column_selectors <- renderUI({
    
    req(
      raw_data()
    )
    
    df <- raw_data()
    
    tagList(
      
      selectInput(
        "arm_col",
        "Treatment arm column",
        choices = column_choices()
      ),
      variable_help("Variable type: Categorical (at least two distinct categories)"),
      
      selectInput(
        "time_col",
        "Time column",
        choices = column_choices()
      ),
      variable_help("Variable type: Numeric (non-negative)"),
      
      selectInput(
        "status_col",
        "Status/censor column",
        choices = column_choices()
      ),
      variable_help("Variable type: Binary (0 or 1)")
    )
  })
  
  
  ############################################################
  # ARM LABEL SELECTORS
  ############################################################
  
  output$arm_selectors <- renderUI({
    
    req(
      raw_data(),
      input$arm_col
    )
    
    arms <- trimws(
      as.character(
        raw_data()[[
          input$arm_col
        ]]
      )
    )
    
    arms <- sort(
      unique(
        arms[
          !is.na(
            arms
          ) &
            arms != ""
        ]
      )
    )
    
    validate(
      need(
        length(
          arms
        ) >= 2,
        paste(
          "Treatment column requires",
          "at least two values."
        )
      )
    )
    
    tagList(
      
      selectInput(
        "control_arm",
        "Control arm label",
        choices = arms,
        selected = arms[1]
      ),
      variable_help("Select the category representing the control arm."),
      
      selectInput(
        "treatment_arm",
        "Treatment arm label",
        choices = arms,
        selected = arms[2]
      ),
      variable_help("Select the category representing the treatment arm.")
    )
  })
  
  
  ############################################################
  # EFFECT-MODIFIER COLUMN CHOICES
  ############################################################
  
  observe({
    
    req(
      raw_data()
    )
    
    excluded <- c(
      input$arm_col,
      input$time_col,
      input$status_col
    )
    
    choices <- column_choices()
    choices <- choices[!(unname(choices) %in% excluded)]
    
    current <- isolate(
      input$strata_col
    )
    
    if (
      is.null(
        current
      ) ||
      !current %in%
      choices
    ) {
      
      current <- character(0)
    }
    
    updateSelectInput(
      session,
      "strata_col",
      choices = choices,
      selected = current
    )
  })
  
  
  ############################################################
  # EFFECT-MODIFIER CATEGORY CHOICES
  # All available categories are selected initially.
  ############################################################
  
  observeEvent(
    list(
      raw_data(),
      input$strata_col
    ),
    {
      req(raw_data(), input$strata_col)
      
      categories <- trimws(
        as.character(
          raw_data()[[input$strata_col]]
        )
      )
      
      categories <- sort(
        unique(
          categories[
            !is.na(categories) &
              categories != ""
          ]
        )
      )
      
      updateSelectizeInput(
        session,
        "selected_categories",
        choices = categories,
        selected = categories,
        server = TRUE
      )
    }
  )
  
  ############################################################
  # COVARIATE CHOICES
  ############################################################
  
  observe({
    
    req(
      raw_data()
    )
    
    excluded <- c(
      input$arm_col,
      input$time_col,
      input$status_col,
      input$strata_col
    )
    
    choices <- column_choices()
    choices <- choices[!(unname(choices) %in% excluded)]
    
    current <- isolate(
      input$covariate_cols
    )
    
    current <- current[
      current %in%
        choices
    ]
    
    updateSelectizeInput(
      session,
      "covariate_cols",
      choices = choices,
      selected = current,
      server = TRUE
    )
  })
  
  
  ############################################################
  # PREPARE SURVIVAL DATA
  ############################################################
  
  surv_data <- reactive({
    
    req(
      raw_data(),
      input$arm_col,
      input$time_col,
      input$status_col,
      input$control_arm,
      input$treatment_arm
    )
    
    validate(
      need(
        input$control_arm !=
          input$treatment_arm,
        paste(
          "Control and treatment arms",
          "must be different."
        )
      )
    )
    
    df <- raw_data()
    
    df$.app_raw_arm <- trimws(
      as.character(
        df[[
          input$arm_col
        ]]
      )
    )
    
    tmp <- df %>%
      
      dplyr::filter(
        .app_raw_arm %in%
          c(
            input$control_arm,
            input$treatment_arm
          )
      ) %>%
      
      dplyr::mutate(
        
        arm = ifelse(
          .app_raw_arm ==
            input$control_arm,
          "Control",
          "Treatment"
        ),
        
        time = suppressWarnings(
          as.numeric(
            .data[[
              input$time_col
            ]]
          )
        ),
        
        raw_status = suppressWarnings(
          as.numeric(
            .data[[
              input$status_col
            ]]
          )
        )
      )
    
    ##########################################################
    # STATUS CODING
    ##########################################################
    
    if (
      input$status_coding ==
      "censor1"
    ) {
      
      tmp$status <-
        1 -
        tmp$raw_status
      
    } else {
      
      tmp$status <-
        tmp$raw_status
    }
    
    ##########################################################
    # EFFECT MODIFIER
    #
    # IMPORTANT:
    # Original categories are NEVER collapsed here.
    # The optional two-category combination is used only later
    # in the Cox LLP calculation.
    ##########################################################
    
    if (isTRUE(input$use_modifier)) {
      
      req(
        input$strata_col,
        input$selected_categories
      )
      
      validate(
        need(
          length(input$selected_categories) >= 2,
          "Select at least two effect-modifier categories."
        )
      )
      
      tmp <- tmp %>%
        dplyr::mutate(
          original_strata = trimws(
            as.character(
              .data[[input$strata_col]]
            )
          )
        ) %>%
        dplyr::filter(
          original_strata %in% input$selected_categories
        )
      
      # Keep every original category distinct.
      tmp$strata <- tmp$original_strata
      
    } else {
      tmp$strata <- "Overall"
    }
    
    ##########################################################
    # SELECT COVARIATES
    ##########################################################
    
    selected_covariates <- NULL
    
    if (
      isTRUE(
        input$use_covariates
      ) &&
      length(
        input$covariate_cols
      ) > 0
    ) {
      
      selected_covariates <-
        input$covariate_cols
    }
    
    final_dat <- tmp %>%
      
      dplyr::filter(
        !is.na(
          time
        ),
        time >= 0,
        status %in%
          c(
            0,
            1
          )
      ) %>%
      
      dplyr::select(
        arm,
        time,
        status,
        strata,
        dplyr::any_of(
          selected_covariates
        )
      ) %>%
      
      dplyr::mutate(
        
        arm = factor(
          arm,
          levels = c(
            "Control",
            "Treatment"
          )
        ),
        
        strata = droplevels(
          factor(
            strata
          )
        )
      )
    
    validate(
      
      need(
        nrow(
          final_dat
        ) > 0,
        paste(
          "No valid observations remain",
          "after data preparation."
        )
      ),
      
      need(
        length(
          unique(
            final_dat$arm
          )
        ) == 2,
        paste(
          "Both treatment arms must",
          "contain valid observations."
        )
      ),
      
      need(
        !isTRUE(
          input$use_modifier
        ) ||
          nlevels(
            final_dat$strata
          ) >= 2,
        paste(
          "At least two final",
          "effect-modifier groups are required."
        )
      )
    )
    
    final_dat
  })
  
  
  ############################################################
  # COX COMPLETE-CASE DATA AND CELL-COUNT AUDIT
  ############################################################

  cox_prepared <- reactive({
    dat <- surv_data()
    covariates <- if (isTRUE(input$use_covariates)) input$covariate_cols else NULL
    covariates <- intersect(covariates, names(dat))
    before <- if (isTRUE(input$use_modifier)) {
      table(dat$strata, dat$arm)
    } else {
      table(factor(rep("Overall", nrow(dat)), levels = "Overall"), dat$arm)
    }
    keep <- if (length(covariates)) {
      stats::complete.cases(dat[, covariates, drop = FALSE])
    } else rep(TRUE, nrow(dat))
    cc <- droplevels(dat[keep, , drop = FALSE])
    after <- if (isTRUE(input$use_modifier)) {
      table(factor(cc$strata, levels = rownames(before)),
            factor(cc$arm, levels = colnames(before)))
    } else {
      table(factor(rep("Overall", nrow(cc)), levels = "Overall"),
            factor(cc$arm, levels = colnames(before)))
    }
    events <- if (isTRUE(input$use_modifier)) {
      table(factor(cc$strata[cc$status == 1], levels = rownames(before)),
            factor(cc$arm[cc$status == 1], levels = colnames(before)))
    } else {
      table(factor(rep("Overall", sum(cc$status == 1)), levels = "Overall"),
            factor(cc$arm[cc$status == 1], levels = colnames(before)))
    }
    list(data = cc, covariates = covariates, before = before,
         after = after, events = events, n_before = nrow(dat),
         n_after = nrow(cc))
  })

  # Show actionable Cox diagnostics only; no sample-count table.
  output$cox_diagnostics <- renderUI({
    req("semiparametric" %in% input$analysis_methods)
    prep <- cox_prepared()
    notes <- character(0)

    if (prep$n_after == 0) {
      notes <- c(notes, paste0(
        "ERROR: No complete-case observations remain. All ", prep$n_before,
        " survival-valid observations were removed because at least one selected Cox covariate is missing. ",
        "Check the selected covariates and their missing values."))
    } else if (prep$n_after < prep$n_before) {
      notes <- c(notes, sprintf(
        "DATA NOTE: %d of %d survival-valid observations were excluded from the Cox model because selected covariates contain missing values. The Cox model uses %d complete cases.",
        prep$n_before - prep$n_after, prep$n_before, prep$n_after))
    }

    if (any(prep$after == 0)) {
      zero <- which(prep$after == 0, arr.ind = TRUE)
      cells <- paste(rownames(prep$after)[zero[, 1]],
                     colnames(prep$after)[zero[, 2]], sep = " / ")
      notes <- c(notes, paste0(
        "ERROR: No complete-case observations remain in ", paste(cells, collapse = "; "),
        ". The treatment-by-category interaction cannot be estimated for an empty cell. ",
        "This can happen when observations with missing covariates are removed. ",
        "Choose categories with observations in both treatment arms or review missing covariates."))
    }

    if (any(prep$events == 0) && prep$n_after > 0) {
      zero <- which(prep$events == 0, arr.ind = TRUE)
      for (i in seq_len(nrow(zero))) {
        category <- rownames(prep$events)[zero[i, 1]]
        arm_name <- colnames(prep$events)[zero[i, 2]]
        notes <- c(notes, sprintf(
          "WARNING: No observed events in the %s arm of category '%s'. Cox coefficient estimates may be unstable or infinite.",
          arm_name, category))
      }
    }

    fit_obj <- cox_results()
    if (length(fit_obj$messages)) {
      for (msg in fit_obj$messages) {
        if (grepl("coefficient may be infinite|loglik converged before|infinite estimate", msg, ignore.case = TRUE)) {
          notes <- c(notes, paste0(msg,
            " Explanation: The Cox partial likelihood may continue improving as a coefficient moves toward infinity, ",
            "often because a treatment-category subgroup has very few events or a separation pattern. ",
            "The returned hazard ratio, LLP, and confidence interval may be unreliable."))
        } else if (grepl("non-estimable|singular|rank.deficient|nonfinite", msg, ignore.case = TRUE)) {
          notes <- c(notes,
            "ERROR: One or more Cox model coefficients cannot be estimated due to insufficient information or redundant predictors.")
        } else if (grepl("At least one treatment-by-category cell has zero complete cases", msg, fixed = TRUE)) {
          # The preceding cell-specific message already explains this error.
          next
        } else if (grepl("No Cox complete cases remain", msg, fixed = TRUE)) {
          next
        } else {
          notes <- c(notes, paste0(msg,
            " Review the selected treatment groups, category sizes, event counts, and missing covariates. ",
            "The exact cause may require examining the fitted model and data."))
        }
      }
    }
    notes <- unique(notes)
    if (!length(notes)) return(NULL)
    tags$div(
      style = "margin-top:12px; padding:12px 14px; border-left:4px solid #b45309; background:#fff7ed;",
      tags$strong("Cox model messages"),
      tags$ul(lapply(notes, function(msg) tags$li(msg)))
    )
  })

  ############################################################
  # NONPARAMETRIC RESULTS
  ############################################################
  
  nonparametric_results <- reactive({
    
    dat <- surv_data()
    
    all_curves <- data.frame()
    category_results <- data.frame()
    category_errors <- character(0)
    
    ##########################################################
    # CATEGORY-SPECIFIC LLP VALUES
    ##########################################################
    
    for (
      g in levels(
        dat$strata
      )
    ) {
      
      category_data <- dat %>%
        dplyr::filter(
          strata == g
        )
      
      result <- tryCatch(
        
        make_survival_probability_curve(
          category_data
        ),
        
        error = function(e) {
          category_errors <<- c(
            category_errors,
            paste0(g, ": ", conditionMessage(e))
          )
          NULL
        }
      )
      
      if (
        !is.null(
          result
        )
      ) {
        
        all_curves <- dplyr::bind_rows(
          
          all_curves,
          
          result$curve_points %>%
            dplyr::mutate(
              strata = g
            )
        )
        
        category_results <- dplyr::bind_rows(
          
          category_results,
          
          data.frame(
            category = g,
            LLP = result$LLP,
            CI_lower = result$CI_lower,
            CI_upper = result$CI_upper,
            SE = result$SE,
            variance = result$variance,
            tau = result$tau
          )
        )
      }
    }
    
    list(
      curves = all_curves,
      category_results = category_results,
      category_errors = category_errors
    )
  })
  
  
  ############################################################
  # KM RESULTS
  ############################################################
  
  km_results <- reactive({
    
    make_km_statistics(
      surv_data()
    )
  })
  
  
  ############################################################
  # COX RESULTS
  ############################################################
  
  cox_results <- reactive({
    prep <- cox_prepared()
    messages <- character(0)
    fit_error <- NULL
    if (prep$n_after == 0) {
      return(list(result = NULL, messages = "ERROR: No Cox complete cases remain."))
    }
    if (any(prep$after == 0)) {
      return(list(result = NULL,
                  messages = "ERROR: At least one treatment-by-category cell has zero complete cases. Cox fitting was not attempted."))
    }
    result <- tryCatch(
      withCallingHandlers(
        make_cox_probability_curves(
          dat = prep$data,
          use_modifier = isTRUE(input$use_modifier),
          covariates = prep$covariates,
          combine_categories = NULL
        ),
        warning = function(w) {
          messages <<- c(messages, paste0("WARNING: ", conditionMessage(w)))
          invokeRestart("muffleWarning")
        }
      ),
      error = function(e) {
        fit_error <<- conditionMessage(e)
        NULL
      }
    )
    if (!is.null(fit_error)) messages <- c(messages, paste0("ERROR: ", fit_error))
    if (!is.null(result)) {
      b <- stats::coef(result$fit)
      if (any(!is.finite(b))) {
        messages <- c(messages, "ERROR: Nonfinite Cox coefficients; estimates are not reliable.")
        result <- NULL
      }
    }
    list(result = result, messages = unique(messages))
  })

  ############################################################
  # NONPARAMETRIC TSSPC: CATEGORY-SPECIFIC FAILURE MESSAGE
  ############################################################

  output$llp_category_note <- renderUI({

    req(
      "nonparametric" %in% input$analysis_methods
    )

    object <- nonparametric_results()
    category_errors <- object$category_errors

    if (length(category_errors) == 0) {
      return(NULL)
    }

    tagList(
      div(
        style = paste0(
          "margin-top: 8px; margin-bottom: 20px; ",
          "padding: 12px 14px; ",
          "border-left: 4px solid #777; ",
          "background-color: #f5f5f5; ",
          "font-size: 15px;"
        ),
        tags$strong("Selected category/categories not graphed:"),
        tags$ul(
          lapply(
            category_errors,
            function(msg) tags$li(msg)
          )
        )
      )
    )
  })


  ############################################################
  # NONPARAMETRIC TSSPC
  ############################################################
  
  output$llp_plot <- renderPlot({
    
    req(
      "nonparametric" %in%
        input$analysis_methods
    )
    
    object <- nonparametric_results()
    
    curves <- object$curves
    results <- object$category_results
    category_errors <- object$category_errors

    error_detail <- if (length(category_errors) > 0) {
      paste(category_errors, collapse = "\n")
    } else {
      ""
    }

    # If one or more selected categories cannot be analyzed, keep the
    # valid category curves and explain below the plot why the omitted
    # categories could not be graphed.
    omitted_category_caption <- if (length(category_errors) > 0) {
      paste0(
        "Category/categories not graphed:\n",
        paste0("• ", category_errors, collapse = "\n")
      )
    } else {
      NULL
    }
    
    validate(
      
      need(
        nrow(
          curves
        ) > 0,
        paste0(
          "No valid non-parametric curve could be calculated.",
          if (nzchar(error_detail)) paste0("\n", error_detail) else ""
        )
      ),
      
      need(
        nrow(
          results
        ) > 0,
        paste0(
          "No category-specific LLP result could be calculated.",
          if (nzchar(error_detail)) paste0("\n", error_detail) else ""
        )
      )
    )
    
    if (
      isTRUE(
        input$use_modifier
      )
    ) {
      
      plot_object <- ggplot(
        curves,
        aes(
          x = x,
          y = y,
          color = strata,
          linetype = strata,
          group = strata
        )
      )
      
      legend_title <-
        display_name(input$strata_col, raw_data())
      
      plot_title <-
        paste(
          "KM-Based Two-Sample Survival",
          "Probability Curve by Category"
        )
      
      category_text <- paste0(
        
        results$category,
        
        ": LLP = ",
        
        format_number(
          results$LLP,
          3
        ),
        
        " (95% CI: ",
        
        format_number(
          results$CI_lower,
          3
        ),
        
        ", ",
        
        format_number(
          results$CI_upper,
          3
        ),
        
        ")",
        
        collapse = "\n"
      )
      
      label_text <- category_text
      
    } else {
      
      plot_object <- ggplot(
        curves,
        aes(
          x = x,
          y = y
        )
      )
      
      legend_title <- NULL
      
      plot_title <-
        paste(
          "KM-Based Two-Sample",
          "Survival Probability Curve"
        )
      
      label_text <- paste0(
        
        "LLP = ",
        
        format_number(
          results$LLP[1],
          3
        ),
        
        "\n95% CI: (",
        
        format_number(
          results$CI_lower[1],
          3
        ),
        
        ", ",
        
        format_number(
          results$CI_upper[1],
          3
        ),
        
        ")"
      )
    }
    
    plot_object +
      
      annotate(
        "rect",
        xmin = 0,
        xmax = 1,
        ymin = 0,
        ymax = 1,
        fill = "grey90"
      ) +
      
      annotate(
        "polygon",
        x = c(
          0,
          1,
          1
        ),
        y = c(
          0,
          0,
          1
        ),
        fill = "grey75"
      ) +
      
      geom_abline(
        intercept = 0,
        slope = 1,
        colour = "grey55",
        linewidth = 0.8
      ) +
      
      geom_path(
        linewidth = 0.9
      ) +
      
      coord_cartesian(
        xlim = c(
          0,
          1
        ),
        ylim = c(
          0,
          1
        )
      ) +
      
      labs(
        title = plot_title,
        
        x = paste0(
          "Survival for Control Arm: ",
          input$control_arm
        ),
        
        y = paste0(
          "Survival for Treatment Arm: ",
          input$treatment_arm
        ),
        
        color = legend_title,
        linetype = legend_title
      ) +
      
      annotate(
        "text",
        x = 0.18,
        y = 0.82,
        label =
          "Increasing benefit\nfrom treatment",
        size = 5
      ) +
      
      annotate(
        "segment",
        x = 0.14,
        y = 0.88,
        xend = 0.01,
        yend = 1,
        linetype = "dashed",
        linewidth = 0.7,
        
        arrow = arrow(
          type = "closed",
          length = unit(
            0.10,
            "inches"
          )
        )
      ) +
      
      annotate(
        "text",
        x = 0.78,
        y = 0.18,
        label =
          "Increasing benefit\nfrom control",
        size = 5
      ) +
      
      annotate(
        "segment",
        x = 0.86,
        y = 0.14,
        xend = 1,
        yend = 0.02,
        linetype = "dashed",
        linewidth = 0.7,
        
        arrow = arrow(
          type = "closed",
          length = unit(
            0.10,
            "inches"
          )
        )
      ) +
      
      annotate(
        "text",
        x = 0.47,
        y = 0.45,
        label =
          "No treatment benefit",
        angle = 36.8,
        size = 5
      ) +
      
      annotate(
        "text",
        x = 0.30,
        y = 0.10,
        label = label_text,
        hjust = 0.5,
        vjust = 0,
        size = 3.5,
        fontface = "bold"
      ) +
      
      theme_classic(
        base_size = 16
      ) +
      
      theme(
        
        panel.border = element_rect(
          colour = "black",
          fill = NA,
          linewidth = 1
        ),
        
        axis.line = element_blank(),

        
        legend.position = if (
          isTRUE(
            input$use_modifier
          )
        ) {
          "right"
        } else {
          "none"
        }
      )
  })
  
  
  ############################################################
  # KAPLAN-MEIER PLOT
  ############################################################
  
  output$km_plot <- renderPlot({
    
    req(
      "nonparametric" %in%
        input$analysis_methods
    )
    
    object <- km_results()
    
    curve_data <- object$curves
    statistics <- object$statistics
    
    validate(
      
      need(
        nrow(
          curve_data
        ) > 0,
        paste(
          "No valid Kaplan-Meier",
          "curves could be generated."
        )
      ),
      
      need(
        nrow(
          statistics
        ) > 0,
        paste(
          "Kaplan-Meier statistics",
          "could not be calculated."
        )
      )
    )
    
    if (
      isTRUE(
        input$use_modifier
      )
    ) {
      
      curve_data$plot_group <- paste(
        curve_data$strata,
        curve_data$arm,
        sep = " - "
      )
      
    } else {
      
      curve_data$plot_group <-
        curve_data$arm
    }
    
    statistics_text <- character(0)
    
    for (
      i in seq_len(
        nrow(
          statistics
        )
      )
    ) {
      
      median_control_text <- if (
        is.na(
          statistics$median_control[i]
        )
      ) {
        
        "Not reached"
        
      } else {
        
        format_number(
          statistics$median_control[i],
          2
        )
      }
      
      median_treatment_text <- if (
        is.na(
          statistics$median_treatment[i]
        )
      ) {
        
        "Not reached"
        
      } else {
        
        format_number(
          statistics$median_treatment[i],
          2
        )
      }
      
      HR_text <- if (
        is.na(
          statistics$HR[i]
        ) ||
        is.na(
          statistics$HR_lower[i]
        ) ||
        is.na(
          statistics$HR_upper[i]
        )
      ) {
        
        "NA"
        
      } else {
        
        paste0(
          
          format_number(
            statistics$HR[i],
            3
          ),
          
          " (95% CI: ",
          
          format_number(
            statistics$HR_lower[i],
            3
          ),
          
          ", ",
          
          format_number(
            statistics$HR_upper[i],
            3
          ),
          
          ")"
        )
      }
      
      category_text <- if (
        isTRUE(
          input$use_modifier
        )
      ) {
        
        paste0(
          statistics$category[i],
          ":\n"
        )
        
      } else {
        
        ""
      }
      
      statistics_text <- c(
        
        statistics_text,
        
        paste0(
          
          category_text,
          
          "Median Control = ",
          median_control_text,
          
          "\n",
          
          "Median Treatment = ",
          median_treatment_text,
          
          "\n",
          
          "HR = ",
          HR_text,
          
          "\n",
          
          "Log-rank P-Value = ",
          
          format_p_value(
            statistics$logrank_p[i]
          )
        )
      )
    }
    
    label_text <- paste(
      statistics_text,
      collapse = "\n\n"
    )
    
    # Risk counts use the same survival-valid observations as the KM fit.
    risk_dat <- surv_data()
    risk_dat <- risk_dat[risk_dat$strata %in% statistics$category, , drop = FALSE]
    risk_dat$plot_group <- if (isTRUE(input$use_modifier)) {
      paste(risk_dat$strata, risk_dat$arm, sep = " - ")
    } else as.character(risk_dat$arm)

    groups <- sort(unique(curve_data$plot_group))
    max_time <- max(risk_dat$time, na.rm = TRUE)
    axis_max <- if (max_time > 0) max_time else 1
    time_breaks <- pretty(c(0, axis_max), n = 10)
    time_breaks <- sort(unique(c(0, time_breaks[time_breaks >= 0 & time_breaks <= axis_max])))
    risk_table <- expand.grid(time = time_breaks, plot_group = groups,
                              stringsAsFactors = FALSE)
    risk_table$n_risk <- vapply(seq_len(nrow(risk_table)), function(i) {
      sum(risk_dat$plot_group == risk_table$plot_group[i] &
            risk_dat$time >= risk_table$time[i])
    }, integer(1))
    risk_table$plot_group <- factor(risk_table$plot_group, levels = rev(groups))

    km_figure <- ggplot(
      curve_data,
      aes(
        x = time,
        y = surv,
        color = plot_group,
        linetype = plot_group,
        group = plot_group
      )
    ) +
      
      geom_step(
        linewidth = 1.1,
        direction = "hv"
      ) +
      
      annotate(
        "text",
        x = max_time * 0.58,
        y = 0.97,
        label = label_text,
        hjust = 0,
        vjust = 1,
        size = 3.5,
        fontface = "bold"
      ) +
      
      coord_cartesian(
        xlim = c(
          0,
          axis_max
        ),
        ylim = c(
          0,
          1
        ),
        expand = TRUE
      ) +
      
      scale_x_continuous(breaks = time_breaks, expand = expansion(mult = 0.035)) +

      scale_y_continuous(
        breaks = seq(
          0,
          1,
          by = 0.2
        ),
        expand = expansion(mult = 0)
      ) +
      
      labs(
        
        title =
          "Kaplan-Meier Survival Curves",
        
        subtitle = paste(
          "Median survival, hazard ratio with 95% CI,",
          "and log-rank test"
        ),
        
        x = "Time",
        
        y =
          "Survival probability",
        
        color = "Group",
        
        linetype = "Group"
      ) +
      
      theme_classic(
        base_size = 16
      ) +
      
      theme(
        
        panel.border = element_rect(
          colour = "black",
          fill = NA,
          linewidth = 1
        ),
        
        axis.line = element_blank(),
        
        legend.position = "right"
      )

    # Use identical group colours and time scales in both panels.
    group_colours <- stats::setNames(scales::hue_pal()(length(groups)), groups)
    km_figure <- km_figure +
      scale_color_manual(values = group_colours) +
      theme(legend.position = "right",
            axis.title.x = element_text(), axis.text.x = element_text(),
            axis.ticks.x = element_line(),
            plot.margin = margin(12, 20, 12, 16))

    risk_figure <- ggplot(risk_table, aes(x = time, y = plot_group)) +
      geom_text(aes(label = n_risk), size = 3.7) +
      scale_x_continuous(breaks = time_breaks, expand = expansion(mult = 0.035)) +
      scale_y_discrete(drop = FALSE, expand = expansion(add = 0.6)) +
      coord_cartesian(xlim = c(0, axis_max), expand = TRUE, clip = "on") +
      labs(title = "Number at risk", x = "Time", y = NULL) +
      theme_classic(base_size = 13) +
      theme(axis.line.y = element_line(), axis.ticks.y = element_blank(),
            axis.text.y = element_text(colour = "black", margin = margin(r = 10)),
            axis.title.x = element_text(margin = margin(t = 6)),
            plot.title = element_text(hjust = 0, size = 14),
            plot.margin = margin(8, 20, 12, 16))

    # Align the two plotting panels, including their time axes.
    top <- ggplotGrob(km_figure)
    bottom <- ggplotGrob(risk_figure)
    # Align panel edges independently of the legend's gtable columns.
    panel_parts <- function(g) {
      p <- g$layout[g$layout$name == "panel", , drop = FALSE]
      stopifnot(nrow(p) == 1L)
      list(left = sum(g$widths[seq_len(p$l - 1L)]),
           right = sum(g$widths[seq.int(p$r + 1L, length(g$widths))]))
    }
    tp <- panel_parts(top)
    bp <- panel_parts(bottom)
    left <- grid::unit.pmax(tp$left, bp$left)
    right <- grid::unit.pmax(tp$right, bp$right)
    pad <- function(g, parts) {
      g <- gtable::gtable_add_cols(g, left - parts$left, pos = 0)
      gtable::gtable_add_cols(g, right - parts$right, pos = -1)
    }
    top <- pad(top, tp)
    bottom <- pad(bottom, bp)
    table_height <- 125 + 32 * length(groups)
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(
      2, 1, heights = grid::unit.c(grid::unit(1, "null"),
                                  grid::unit(table_height, "points") * 0.75))))
    grid::pushViewport(grid::viewport(layout.pos.row = 1))
    grid::grid.draw(top)
    grid::popViewport()
    grid::pushViewport(grid::viewport(layout.pos.row = 2))
    grid::grid.draw(bottom)
    grid::popViewport(2)
  }, height = function() {
    groups <- tryCatch(length(unique(paste(km_results()$curves$strata,
                                          km_results()$curves$arm))),
                       error = function(e) 2L)
    700 + 125 + 32 * max(2, groups)
  })
  
  
  ############################################################
  # COX TSSPC PLOT
  ############################################################
  
  output$cox_plot <- renderPlot({
    
    req(
      "semiparametric" %in% input$analysis_methods
    )
    
    fit_info <- cox_results()
    validate(need(!is.null(fit_info$result),
                  paste(c("Cox model results unavailable.", fit_info$messages), collapse = "\n")))
    object <- fit_info$result
    
    curves <- object$curve_points
    results <- object$results
    
    validate(
      need(
        nrow(curves) > 0,
        "No Cox probability curves are available."
      ),
      need(
        nrow(results) > 0,
        "No Cox results are available."
      )
    )
    
    if (isTRUE(input$use_modifier)) {
      
      plot_object <- ggplot(
        curves,
        aes(
          x = x,
          y = y,
          color = strata,
          linetype = strata,
          group = strata
        )
      )
      
      # Category-specific Cox LLP CIs are constructed on the
      # logit scale and transformed back to the LLP scale.
      category_text <- paste0(
        results$category,
        ":\n",
        "Cox LLP = ",
        format_number(results$LLP, 3),
        " (95% CI: ",
        format_number(results$CI_lower, 3),
        ", ",
        format_number(results$CI_upper, 3),
        ")",
        "\n",
        "HR = ",
        format_number(results$HR, 3),
        " (95% CI: ",
        format_number(results$HR_lower, 3),
        ", ",
        format_number(results$HR_upper, 3),
        ")",
        collapse = "\n\n"
      )
      
       label_text <- category_text
      
      legend_title <- display_name(input$strata_col, raw_data())
      
      plot_title <- paste(
        "Cox-Based Survival Probability",
        "Curve by Category"
      )
      
    } else {
      
      plot_object <- ggplot(
        curves,
        aes(x = x, y = y)
      )
      
      label_text <- paste0(
        "Cox LLP = ",
        format_number(results$LLP[1], 3),
        " (95% CI: ",
        format_number(results$CI_lower[1], 3),
        ", ",
        format_number(results$CI_upper[1], 3),
        ")",
        "\n",
        "HR = ",
        format_number(results$HR[1], 3),
        " (95% CI: ",
        format_number(results$HR_lower[1], 3),
        ", ",
        format_number(results$HR_upper[1], 3),
        ")"
      )
      
      legend_title <- NULL
      plot_title <- "Cox-Based Survival Probability Curve"
    }
    
    covariate_subtitle <- NULL
    
    if (
      isTRUE(input$use_covariates) &&
      length(input$covariate_cols) > 0
    ) {
      covariate_subtitle <- paste0(
        "Cox model adjusted for: ",
        paste(display_name(input$covariate_cols, raw_data()), collapse = ", ")
      )
    }
    
    plot_object +
      geom_abline(
        intercept = 0,
        slope = 1,
        color = "grey70",
        linewidth = 0.8
      ) +
      geom_line(linewidth = 1.2) +
      annotate(
        "text",
        x = 0.05,
        y = 0.95,
        label = label_text,
        hjust = 0,
        vjust = 1,
        size = 3.2,
        fontface = "bold"
      ) +
      coord_cartesian(
        xlim = c(0, 1),
        ylim = c(0, 1)
      ) +
      labs(
        title = plot_title,
        subtitle = covariate_subtitle,
        x = paste0(
          "Survival for Control Arm: ",
          input$control_arm
        ),
        y = paste0(
          "Survival for Treatment Arm: ",
          input$treatment_arm
        ),
        color = legend_title,
        linetype = legend_title
      ) +
      theme_classic(base_size = 16) +
      theme(
        panel.border = element_rect(
          colour = "black",
          fill = NA,
          linewidth = 1
        ),
        axis.line = element_blank(),
        legend.position = if (isTRUE(input$use_modifier)) {
          "right"
        } else {
          "none"
        }
      )
  })
  
}


##############################################################
# RUN APPLICATION
##############################################################

shinyApp(
  ui = ui,
  server = server
)
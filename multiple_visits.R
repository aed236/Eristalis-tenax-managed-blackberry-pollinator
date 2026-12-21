# ============================================================
# SINGLE- AND MULTIPLE-VISIT POLLINATION EXPERIMENT
# ============================================================
#
# Blackberry pollination in spring 2023 and winter 2024.
#
# Responses:
#   1. Fruit weight (g)
#   2. Drupelet number
#
# Analyses:
#   1. Pollinator treatment and visitation frequency
#   2. Pairwise comparisons between insect treatments
#   3. Comparisons against hand-pollination controls
#   4. Model diagnostics
#   5. Visualisation and export of results
#
# Pollinator identity and tunnel type are confounded.
# Analyses assume independent fruit-level observations.
# ============================================================


# ============================================================
# 1. LOAD PACKAGES
# ============================================================

library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(glmmTMB)
library(emmeans)
library(car)
library(DHARMa)
library(patchwork)


# ============================================================
# 2. LOAD AND PREPARE DATA
# ============================================================

data_url <- paste0(
  "https://raw.githubusercontent.com/aed236/",
  "Eristalis-tenax-managed-blackberry-pollinator/",
  "main/multiple_visits.csv"
)

raw_data <- read.csv(
  data_url,
  na.strings = c("NA", "")
)

str(raw_data)


# Check expected treatment categories and experimental years.

stopifnot(
  all(raw_data$Year %in% c(2023, 2024)),
  all(raw_data$Tunnel %in% c("bee", "fly")),
  all(
    raw_data$Species %in% c(
      "apis_mellifera",
      "eristalis_tenax",
      "hand_pollination"
    )
  ),
  any(raw_data$Species == "hand_pollination")
)


# Define experimental treatment groups.
#
# Hand-pollination controls are retained independently of
# recorded visitation frequency.

group_levels <- c(
  "bee_hand", "bee_1", "bee_3", "bee_5",
  "fly_hand", "fly_1", "fly_3", "fly_5"
)

visit_data <- raw_data %>%
  mutate(
    Year = as.character(Year),
    
    Hand = Species == "hand_pollination",
    
    Pollinator = factor(
      Tunnel,
      levels = c("bee", "fly"),
      labels = c(
        "Apis mellifera",
        "Eristalis tenax"
      )
    )
  ) %>%
  filter(
    Hand | Visits %in% c(1, 3, 5)
  ) %>%
  mutate(
    
    # Hand pollination is not assigned an insect visit number.
    
    Visits = if_else(
      Hand,
      NA_integer_,
      as.integer(Visits)
    ),
    
    Group = factor(
      if_else(
        Hand,
        paste0(Tunnel, "_hand"),
        paste0(Tunnel, "_", Visits)
      ),
      levels = group_levels
    )
  )


# Report exclusions due to missing/invalid visitation frequencies.

excluded_data <- raw_data %>%
  filter(
    Species != "hand_pollination",
    !Visits %in% c(1, 3, 5)
  )

print(excluded_data)


# ============================================================
# 3. DESCRIPTIVE STATISTICS
# ============================================================

# Reshape data and exclude missing values separately for
# each response variable.

analysis_data <- visit_data %>%
  pivot_longer(
    cols = c(Weight, Drupelets),
    names_to = "Response",
    values_to = "Value"
  ) %>%
  filter(
    is.finite(Value)
  )


# Calculate observed means, SDs, SEs and sample sizes.

summary_data <- analysis_data %>%
  group_by(
    Year,
    Response,
    Pollinator,
    Tunnel,
    Hand,
    Visits
  ) %>%
  summarise(
    n = n(),
    Mean = mean(Value),
    SD = sd(Value),
    SE = SD / sqrt(n),
    .groups = "drop"
  )

print(
  summary_data,
  n = Inf,
  width = Inf
)


# ============================================================
# 4. STATISTICAL ANALYSES
# ============================================================

# Models are fitted independently for each growing season
# and response variable.
#
# Fruit weight: Gaussian linear model.
# Drupelet number: negative binomial GLM.
#
# The insect-only model evaluates pollinator treatment,
# visitation frequency and their interaction.
#
# The all-treatment model is used for planned comparisons
# against hand-pollination controls.


# ------------------------------------------------------------
# 4.1 Function for model fitting and statistical comparisons
# ------------------------------------------------------------

run_analysis <- function(year, response) {
  
  # Select year and response.
  
  d <- analysis_data %>%
    filter(
      Year == .env$year,
      Response == .env$response
    )
  
  
  # Insect-pollination observations only.
  
  insect <- d %>%
    filter(!Hand) %>%
    mutate(
      Visits = factor(
        Visits,
        levels = c(1, 3, 5)
      )
    )
  
  
  # Fit response-specific models.
  
  if (response == "Weight") {
    
    insect_model <- lm(
      Value ~ Pollinator * Visits,
      data = insect
    )
    
    all_model <- lm(
      Value ~ Group,
      data = d
    )
    
  } else {
    
    insect_model <- glmmTMB(
      Value ~ Pollinator * Visits,
      family = nbinom2(),
      data = insect
    )
    
    all_model <- glmmTMB(
      Value ~ Group,
      family = nbinom2(),
      data = d
    )
    
  }
  
  
  # ----------------------------------------------------------
  # Overall effects of pollinator treatment and visits
  # ----------------------------------------------------------
  
  # Type II F-tests for Gaussian models and Wald chi-squared
  # tests for negative binomial models.
  
  model_tests <- as.data.frame(
    car::Anova(
      insect_model,
      type = "II"
    )
  ) %>%
    rownames_to_column("Effect") %>%
    filter(Effect != "Residuals") %>%
    mutate(
      Year = year,
      Response = response,
      .before = 1
    )
  
  
  # ----------------------------------------------------------
  # Pairwise comparisons among visitation frequencies
  # ----------------------------------------------------------
  
  # Compare 1, 3 and 5 visits within each pollinator treatment.
  # Holm adjustment is applied within each treatment.
  
  visit_results <- as_tibble(
    summary(
      pairs(
        emmeans(
          insect_model,
          ~ Visits | Pollinator
        ),
        adjust = "none"
      ),
      type = "response",
      infer = c(TRUE, TRUE),
      adjust = "none"
    )
  ) %>%
    group_by(Pollinator) %>%
    mutate(
      p_adjusted = p.adjust(
        p.value,
        method = "holm"
      )
    ) %>%
    ungroup() %>%
    mutate(
      Year = year,
      Response = response,
      .before = 1
    )
  
  
  # ----------------------------------------------------------
  # Pairwise comparisons between pollinator treatments
  # ----------------------------------------------------------
  
  # Compare E. tenax against A. mellifera at each visit
  # frequency, with Holm correction across three comparisons.
  
  treatment_results <- as_tibble(
    summary(
      pairs(
        emmeans(
          insect_model,
          ~ Pollinator | Visits
        ),
        reverse = TRUE,
        adjust = "none"
      ),
      type = "response",
      infer = c(TRUE, TRUE),
      adjust = "none"
    )
  ) %>%
    mutate(
      p_adjusted = p.adjust(
        p.value,
        method = "holm"
      ),
      Year = year,
      Response = response,
      .before = 1
    )
  
  
  # ----------------------------------------------------------
  # Comparisons against hand-pollination controls
  # ----------------------------------------------------------
  
  # Each insect visitation frequency is compared with the
  # hand-pollination control from the corresponding tunnel.
  
  emm_all <- emmeans(
    all_model,
    ~ Group
  )
  
  emm_groups <- as.character(
    as.data.frame(emm_all)$Group
  )
  
  
  # Define six planned comparisons.
  
  comparison_info <- expand_grid(
    Tunnel = c("bee", "fly"),
    Visits = c(1, 3, 5)
  ) %>%
    mutate(
      contrast = paste(
        Tunnel,
        Visits,
        "vs hand"
      ),
      
      Pollinator = if_else(
        Tunnel == "bee",
        "Apis mellifera",
        "Eristalis tenax"
      )
    )
  
  
  # Construct contrast coefficients.
  #
  # +1: insect visitation treatment
  # -1: corresponding hand-pollination control
  #  0: all other treatments
  
  contrast_list <- lapply(
    seq_len(nrow(comparison_info)),
    function(i) {
      
      tunnel <- comparison_info$Tunnel[i]
      
      visits <- comparison_info$Visits[i]
      
      insect_group <- paste0(
        tunnel,
        "_",
        visits
      )
      
      hand_group <- paste0(
        tunnel,
        "_hand"
      )
      
      stopifnot(
        insect_group %in% emm_groups,
        hand_group %in% emm_groups
      )
      
      as.numeric(emm_groups == insect_group) -
        as.numeric(emm_groups == hand_group)
      
    }
  )
  
  names(contrast_list) <- comparison_info$contrast
  
  
  # Calculate planned contrasts and adjust p-values across
  # the three visitation frequencies within each tunnel.
  
  hand_results <- as_tibble(
    summary(
      contrast(
        emm_all,
        method = contrast_list,
        adjust = "none"
      ),
      type = "response",
      infer = c(TRUE, TRUE),
      adjust = "none"
    )
  ) %>%
    left_join(
      comparison_info,
      by = "contrast"
    ) %>%
    group_by(Tunnel) %>%
    mutate(
      p_adjusted = p.adjust(
        p.value,
        method = "holm"
      )
    ) %>%
    ungroup() %>%
    mutate(
      Year = year,
      Response = response,
      .before = 1
    )
  
  
  return(
    list(
      insect_model = insect_model,
      all_model = all_model,
      model_tests = model_tests,
      visit_results = visit_results,
      treatment_results = treatment_results,
      hand_results = hand_results
    )
  )
  
}


# ------------------------------------------------------------
# 4.2 Fit models for each growing season and response
# ------------------------------------------------------------

results <- list(
  
  weight_2023 = run_analysis(
    "2023", "Weight"
  ),
  
  weight_2024 = run_analysis(
    "2024", "Weight"
  ),
  
  drupelets_2023 = run_analysis(
    "2023", "Drupelets"
  ),
  
  drupelets_2024 = run_analysis(
    "2024", "Drupelets"
  )
  
)


# ============================================================
# 5. MODEL DIAGNOSTICS
# ============================================================

# Diagnose both the insect-only and all-treatment models.
#
# Gaussian models:
#   Residuals versus fitted values and normal Q-Q plots.
#
# Negative binomial models:
#   Simulation-based residual diagnostics.


set.seed(123)

for (model_name in names(results)) {
  
  cat(
    "\nModel:",
    model_name,
    "\n"
  )
  
  models <- results[[model_name]][
    c("insect_model", "all_model")
  ]
  
  for (model_type in names(models)) {
    
    cat(
      "\nModel structure:",
      model_type,
      "\n"
    )
    
    model <- models[[model_type]]
    
    print(summary(model))
    
    if (inherits(model, "lm")) {
      
      plot(
        model,
        which = c(1, 2)
      )
      
    } else {
      
      simulated_residuals <- simulateResiduals(
        fittedModel = model,
        n = 1000
      )
      
      plot(simulated_residuals)
      
      print(
        testUniformity(simulated_residuals)
      )
      
      print(
        testDispersion(simulated_residuals)
      )
      
    }
    
  }
  
}


# ============================================================
# 6. COMBINE STATISTICAL RESULTS
# ============================================================

# Overall treatment and visitation-frequency effects.

model_results <- bind_rows(
  lapply(
    results,
    "[[",
    "model_tests"
  )
) %>%
  as_tibble()

print(
  model_results,
  n = Inf,
  width = Inf
)

# Visitation-frequency comparisons within each treatment.

visit_results <- bind_rows(
  lapply(
    results,
    "[[",
    "visit_results"
  )
)

print(
  visit_results,
  n = Inf,
  width = Inf
)


# Between-pollinator comparisons.

treatment_results <- bind_rows(
  lapply(
    results,
    "[[",
    "treatment_results"
  )
)

print(
  treatment_results,
  n = Inf,
  width = Inf
)


# Insect versus hand-pollination comparisons.

hand_results <- bind_rows(
  lapply(
    results,
    "[[",
    "hand_results"
  )
)

print(
  hand_results,
  n = Inf,
  width = Inf
)


# ============================================================
# 7. SIGNIFICANT PAIRWISE COMPARISONS
# ============================================================

alpha <- 0.05


significant_visits <- visit_results %>%
  filter(p_adjusted < alpha)

significant_treatments <- treatment_results %>%
  filter(p_adjusted < alpha)

significant_hand <- hand_results %>%
  filter(p_adjusted < alpha)


print(
  significant_visits,
  n = Inf
)

print(
  significant_treatments,
  n = Inf
)

print(
  significant_hand,
  n = Inf
)


treatment_results %>%
  select(
    Year,
    Response,
    Visits,
    contrast,
    p.value,
    p_adjusted
  ) %>%
  print(n = Inf, width = Inf)

model_results %>%
  as_tibble() %>%
  print(n = Inf, width = Inf)

# ============================================================
# OVERALL POLLINATOR TREATMENT COMPARISONS
# ============================================================

# Spring 2023: fruit weight

emm_weight_2023 <- emmeans(
  results$weight_2023$insect_model,
  ~ Pollinator,
  weights = "equal"
)

summary(
  emm_weight_2023,
  infer = TRUE,
  type = "response"
)

pairs(
  emm_weight_2023,
  reverse = TRUE
)


# Spring 2023: drupelet number

emm_drupelets_2023 <- emmeans(
  results$drupelets_2023$insect_model,
  ~ Pollinator,
  weights = "equal"
)

summary(
  emm_drupelets_2023,
  infer = TRUE,
  type = "response"
)

summary(
  pairs(
    emm_drupelets_2023,
    reverse = TRUE
  ),
  type = "response",
  infer = TRUE
)

summary(
  pairs(
    emm_weight_2023,
    reverse = TRUE
  ),
  infer = c(TRUE, TRUE)
)

significant_visits %>%
  select(
    Year,
    Response,
    Pollinator,
    contrast,
    ratio,
    p_adjusted
  ) %>%
  print(n = Inf, width = Inf)


# ============================================================
# 8. PREPARE FIGURE DATA
# ============================================================

# Colour palette.

pollinator_colours <- c(
  "Apis mellifera" = "#0072B2",
  "Eristalis tenax" = "#D55E00"
)


# Observed means for insect-pollinated fruits.

plot_data <- summary_data %>%
  filter(!Hand)


# Observed means for corresponding hand-pollinated fruits.

hand_data <- summary_data %>%
  filter(Hand)

# Significant differences from corresponding hand controls.

sig_data <- hand_results %>%
  filter(
    p_adjusted < alpha
  ) %>%
  select(
    Year,
    Response,
    Pollinator,
    Visits,
    p_adjusted
  ) %>%
  left_join(
    plot_data %>%
      select(
        Year,
        Response,
        Pollinator,
        Visits,
        Mean,
        SE
      ),
    by = c(
      "Year",
      "Response",
      "Pollinator",
      "Visits"
    )
  ) %>%
  mutate(
    label = "*"
  )


# ============================================================
# 9. FUNCTION TO GENERATE FIGURE PANELS
# ============================================================

make_panel <- function(
    year,
    response,
    panel_label,
    y_label,
    y_limits,
    y_breaks
) {
  
  # Select relevant insect-pollination data.
  
  d <- plot_data %>%
    filter(
      Year == .env$year,
      Response == .env$response
    )
  
  
  # Select corresponding hand-pollination controls.
  
  h <- hand_data %>%
    filter(
      Year == .env$year,
      Response == .env$response
    )
  
  
  # Position significance annotations.
  
  s <- sig_data %>%
    filter(
      Year == .env$year,
      Response == .env$response
    ) %>%
    mutate(
      y_position = Mean + SE + 0.15 * diff(y_limits)
    )
  
  
  ggplot() +
    
    # Hand-pollination reference means.
    
    geom_hline(
      data = h,
      aes(
        yintercept = Mean,
        colour = Pollinator
      ),
      linetype = "dashed",
      linewidth = 0.7,
      alpha = 0.8
    ) +
    
    # Lines connecting insect-pollination means.
    
    geom_line(
      data = d,
      aes(
        x = Visits,
        y = Mean,
        colour = Pollinator,
        group = Pollinator
      ),
      linewidth = 0.8
    ) +
    
    # Mean ± standard error.
    
    geom_errorbar(
      data = d,
      aes(
        x = Visits,
        ymin = Mean - SE,
        ymax = Mean + SE,
        colour = Pollinator
      ),
      width = 0.12,
      linewidth = 0.6
    ) +
    
    geom_point(
      data = d,
      aes(
        x = Visits,
        y = Mean,
        colour = Pollinator
      ),
      size = 3
    ) +
    
    # Asterisks indicate significant differences from the
    # hand-pollination control after Holm correction.
    
    geom_text(
      data = s,
      aes(
        x = Visits,
        y = y_position,
        label = label,
        colour = Pollinator
      ),
      size = 7,
      fontface = "bold",
      show.legend = FALSE
    ) +
    
    scale_x_continuous(
      breaks = c(1, 3, 5)
    ) +
    
    scale_y_continuous(
      breaks = y_breaks,
      expand = expansion(
        mult = c(0, 0.03)
      )
    ) +
    
    coord_cartesian(
      xlim = c(0.3, 5.7),
      ylim = y_limits
    ) +
    
    scale_colour_manual(
      values = pollinator_colours,
      
      labels = c(
        "Apis mellifera" =
          expression(italic("Apis mellifera")),
        
        "Eristalis tenax" =
          expression(italic("Eristalis tenax"))
      )
    ) +
    
    labs(
      title = year,
      x = "Number of floral visits",
      y = y_label,
      tag = panel_label,
      colour = NULL
    ) +
    
    theme_classic(
      base_size = 20
    ) +
    
    theme(
      plot.title = element_text(
        face = "bold",
        hjust = 0.5,
        size = 20
      ),
      
      plot.tag = element_text(
        size = 20,
        face = "plain"
      ),
      
      axis.title = element_text(size = 20),
      
      axis.text = element_text(size = 20),
      
      axis.line = element_line(linewidth = 0.8),
      
      axis.ticks = element_line(linewidth = 0.8),
      
      legend.position = "bottom",
      
      legend.text = element_text(size = 20),
      
      plot.margin = margin(12, 12, 12, 12)
    )
  
}

# ============================================================
# 10. GENERATE MANUSCRIPT FIGURE
# ============================================================

# Panel A: 2023 fruit weight.

p_A <- make_panel(
  year = "2023",
  response = "Weight",
  panel_label = "A",
  y_label = "Mean fruit weight (g)",
  y_limits = c(0, 14),
  y_breaks = seq(0, 14, 2)
)


# Panel B: 2024 fruit weight.

p_B <- make_panel(
  year = "2024",
  response = "Weight",
  panel_label = "B",
  y_label = "Mean fruit weight (g)",
  y_limits = c(0, 14),
  y_breaks = seq(0, 14, 2)
)


# Panel C: 2023 drupelet number.

p_C <- make_panel(
  year = "2023",
  response = "Drupelets",
  panel_label = "C",
  y_label = "Mean drupelet number",
  y_limits = c(0, 130),
  y_breaks = seq(0, 120, 20)
)


# Panel D: 2024 drupelet number.

p_D <- make_panel(
  year = "2024",
  response = "Drupelets",
  panel_label = "D",
  y_label = "Mean drupelet number",
  y_limits = c(0, 130),
  y_breaks = seq(0, 120, 20)
)


# Combine panels and collect the common legend.

final_figure <- (
  p_A + p_B
) / (
  p_C + p_D
) +
  plot_layout(
    guides = "collect"
  ) &
  theme(
    legend.position = "bottom"
  )


print(final_figure)


# ============================================================
# 11. EXPORT FIGURE AND STATISTICAL RESULTS
# ============================================================

output_dir <- file.path(
  "outputs",
  "multiple_visits"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# Export publication figure.

ggsave(
  filename = file.path(
    output_dir,
    "Figure_4.tiff"
  ),
  plot = final_figure,
  width = 12,
  height = 8,
  units = "in",
  dpi = 600,
  compression = "lzw",
  bg = "white"
)


# Export statistical results.

output_tables <- list(
  
  summary_statistics = summary_data,
  
  model_results = model_results,
  
  visitation_frequency_comparisons = visit_results,
  
  pollinator_treatment_comparisons = treatment_results,
  
  hand_pollination_comparisons = hand_results
  
)


for (table_name in names(output_tables)) {
  
  write.csv(
    output_tables[[table_name]],
    file.path(
      output_dir,
      paste0(table_name, ".csv")
    ),
    row.names = FALSE
  )
  
}


# ============================================================
# 12. REPRODUCIBILITY INFORMATION
# ============================================================

sessionInfo()


# ============================================================
# END OF SCRIPT
# ============================================================
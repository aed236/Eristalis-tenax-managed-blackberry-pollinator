# ============================================================
# SPATIAL VISITATION AND MICROCLIMATE
# ============================================================
#
# Analyses of pollinator visitation and microclimatic conditions
# in tunnels during spring and winter.
#
# Analyses:
#   1. Spatial variation in temperature and humidity
#   2. Spatial variation in pollinator visitation
#   3. Associations between visitation and microclimate
#   4. Model predictions and visualisation
#   5. Spatial visitation patterns
#   6. Microclimatic conditions across the day
#
# Input:
#   data/spatial_visitation.csv
#
# Output:
#   outputs/figures/
#
# Pollinator identity represents tunnel treatment and should
# not be interpreted independently of tunnel type.
# ============================================================


# ============================================================
# 1. LOAD PACKAGES
# ============================================================

library(glmmTMB)
library(lme4)
library(dplyr)
library(ggplot2)
library(car)
library(ggeffects)


# ============================================================
# 2. LOAD AND PREPARE DATA
# ============================================================

# Load data directly from GitHub

data_url <- paste0(
  "https://raw.githubusercontent.com/aed236/",
  "Eristalis-tenax-managed-blackberry-pollinator/",
  "main/spatial_visitation.csv"
)

spatial_data <- read.csv(data_url)

str(spatial_data)

# ------------------------------------------------------------
# Check required variables
# ------------------------------------------------------------

required_columns <- c(
  "season",
  "pollinator",
  "Row",
  "Side",
  "temporal",
  "x_pos",
  "visits",
  "temperature",
  "humidity"
)

missing_columns <- setdiff(
  required_columns,
  names(spatial_data)
)

if (length(missing_columns) > 0) {
  stop(
    "Missing required columns: ",
    paste(missing_columns, collapse = ", ")
  )
}


# ------------------------------------------------------------
# Define variable types
# ------------------------------------------------------------

spatial_data <- spatial_data %>%
  mutate(
    across(
      c(season, pollinator, Row, Side, temporal, x_pos),
      factor
    ),
    visits = as.numeric(visits),
    x_pos_num = as.numeric(as.character(x_pos)),
    Row_num = as.numeric(as.character(Row)),
    temp_sc = as.numeric(scale(temperature))
  )

str(spatial_data)


# ------------------------------------------------------------
# Prepare season-specific datasets
# ------------------------------------------------------------

# Temperature and humidity are standardised separately
# within each season.

spring_data <- spatial_data %>%
  filter(season == "Spring") %>%
  mutate(
    temp_sc = as.numeric(scale(temperature)),
    humid_sc = as.numeric(scale(humidity))
  )

winter_data <- spatial_data %>%
  filter(season == "Winter") %>%
  mutate(
    temp_sc = as.numeric(scale(temperature)),
    humid_sc = as.numeric(scale(humidity))
  )


# ------------------------------------------------------------
# Define pollinator colour palette
# ------------------------------------------------------------

pollinator_colours <- c(
  "Bee" = "#835F17",
  "Fly" = "#18AD80"
)


# ============================================================
# 3. SPATIAL VARIATION IN MICROCLIMATE
# ============================================================

# Linear mixed-effects models were used to examine differences
# in temperature and humidity between pollinator treatments
# and among spatial positions within each season.
#
# Spatial position was included as a categorical fixed effect,
# with sampling side nested within row as a random effect.


# ------------------------------------------------------------
# 3.1 Spring: temperature
# ------------------------------------------------------------

temp_spring_mod <- lmer(
  temperature ~ pollinator + x_pos +
    (1 | Row/Side),
  data = spring_data
)

anova(temp_spring_mod)
summary(temp_spring_mod)


# ------------------------------------------------------------
# 3.2 Spring: humidity
# ------------------------------------------------------------

hum_spring_mod <- lmer(
  humidity ~ pollinator + x_pos +
    (1 | Row/Side),
  data = spring_data
)

anova(hum_spring_mod)
summary(hum_spring_mod)


# ------------------------------------------------------------
# 3.3 Winter: temperature
# ------------------------------------------------------------

temp_winter_mod <- lmer(
  temperature ~ pollinator + x_pos +
    (1 | Row/Side),
  data = winter_data
)

anova(temp_winter_mod)
summary(temp_winter_mod)


# ------------------------------------------------------------
# 3.4 Winter: humidity
# ------------------------------------------------------------

hum_winter_mod <- lmer(
  humidity ~ pollinator + x_pos +
    (1 | Row/Side),
  data = winter_data
)

anova(hum_winter_mod)
summary(hum_winter_mod)


# ============================================================
# 4. SPATIAL VARIATION IN POLLINATOR VISITATION
# ============================================================

# A negative binomial generalised linear mixed-effects model
# was used to examine spatial variation in visitation between
# pollinator treatments while accounting for temperature.
#
# Position was included as a continuous fixed effect.
# Spatial position, row and sampling side were included as
# nested random effects.
#
# This model pools observations across both seasons.


visit_mod_temp <- glmmTMB(
  visits ~ pollinator * x_pos_num + temp_sc +
    (1 | x_pos/Row/Side),
  family = nbinom2,
  data = spatial_data
)

summary(visit_mod_temp)


# ------------------------------------------------------------
# 4.1 Summarise visitation by spatial position
# ------------------------------------------------------------

summary_spatial <- spatial_data %>%
  group_by(
    pollinator,
    season,
    x_pos,
    x_pos_num
  ) %>%
  summarise(
    mean_visits = mean(visits, na.rm = TRUE),
    se_visits = sd(visits, na.rm = TRUE) / sqrt(n()),
    n_surveys = n(),
    .groups = "drop"
  )


# ------------------------------------------------------------
# 4.2 Visualise spatial variation in visitation
# ------------------------------------------------------------

p_spatial_diagnostic <- ggplot(
  summary_spatial,
  aes(
    x = x_pos_num,
    y = mean_visits,
    colour = pollinator
  )
) +

  geom_point() +

  geom_errorbar(
    aes(
      ymin = mean_visits - se_visits,
      ymax = mean_visits + se_visits
    ),
    width = 0.15
  ) +

  scale_colour_manual(
    values = pollinator_colours
  ) +

  facet_wrap(~ season) +

  labs(
    x = "Position along tunnel",
    y = "Mean visits ± SE",
    colour = "Pollinator"
  ) +

  theme_minimal()

print(p_spatial_diagnostic)

# ============================================================
# 5. ASSOCIATIONS BETWEEN VISITATION AND MICROCLIMATE
# ============================================================

# Negative binomial generalised linear mixed-effects models
# were fitted separately for temperature and humidity within
# each season.
#
# Each model included:
#   - Pollinator treatment
#   - Standardised microclimatic variable
#   - Pollinator × microclimate interaction
#   - Time of day
#
# Spatial position, row and sampling side were included as
# nested random effects.


# ------------------------------------------------------------
# 5.1 Spring: temperature
# ------------------------------------------------------------

visit_mod_temp_spring <- glmmTMB(
  visits ~ pollinator * temp_sc + temporal +
    (1 | x_pos/Row/Side),
  family = nbinom2,
  data = spring_data
)

summary(visit_mod_temp_spring)

car::Anova(
  visit_mod_temp_spring,
  type = "III"
)


# ------------------------------------------------------------
# 5.2 Winter: temperature
# ------------------------------------------------------------

visit_mod_temp_winter <- glmmTMB(
  visits ~ pollinator * temp_sc + temporal +
    (1 | x_pos/Row/Side),
  family = nbinom2,
  data = winter_data
)

summary(visit_mod_temp_winter)

car::Anova(
  visit_mod_temp_winter,
  type = "III"
)


# ------------------------------------------------------------
# 5.3 Spring: humidity
# ------------------------------------------------------------

visit_mod_humid_spring <- glmmTMB(
  visits ~ pollinator * humid_sc + temporal +
    (1 | x_pos/Row/Side),
  family = nbinom2,
  data = spring_data
)

summary(visit_mod_humid_spring)

car::Anova(
  visit_mod_humid_spring,
  type = "III"
)


# ------------------------------------------------------------
# 5.4 Winter: humidity
# ------------------------------------------------------------

visit_mod_humid_winter <- glmmTMB(
  visits ~ pollinator * humid_sc + temporal +
    (1 | x_pos/Row/Side),
  family = nbinom2,
  data = winter_data
)

summary(visit_mod_humid_winter)

car::Anova(
  visit_mod_humid_winter,
  type = "III"
)


# ------------------------------------------------------------
# 5.5 Correlation between temperature and humidity
# ------------------------------------------------------------

# Pearson correlations were calculated separately for
# each season.

cor(
  spring_data$temperature,
  spring_data$humidity
)

cor(
  winter_data$temperature,
  winter_data$humidity
)


# ============================================================
# 6. MODEL PREDICTIONS
# ============================================================

# Generate model-predicted visitation across the observed
# range of each microclimatic variable.
#
# Standardised predictors are back-transformed to their
# original measurement units for visualisation.


# ------------------------------------------------------------
# 6.1 Function to generate model predictions
# ------------------------------------------------------------

make_predictions <- function(
    model,
    data,
    scaled_var,
    original_var,
    season
) {

  predictions <- as.data.frame(
    ggpredict(
      model,
      terms = c(
        paste0(scaled_var, " [all]"),
        "pollinator"
      )
    )
  )

  predictor_mean <- mean(
    data[[original_var]],
    na.rm = TRUE
  )

  predictor_sd <- sd(
    data[[original_var]],
    na.rm = TRUE
  )

  predictions <- predictions %>%
    mutate(
      x_value = x * predictor_sd + predictor_mean,
      season = .env$season
    )

  return(predictions)

}


# ------------------------------------------------------------
# 6.2 Temperature predictions
# ------------------------------------------------------------

pred_spring_temp <- make_predictions(
  model = visit_mod_temp_spring,
  data = spring_data,
  scaled_var = "temp_sc",
  original_var = "temperature",
  season = "Spring"
)

pred_winter_temp <- make_predictions(
  model = visit_mod_temp_winter,
  data = winter_data,
  scaled_var = "temp_sc",
  original_var = "temperature",
  season = "Winter"
)

pred_temp_all <- bind_rows(
  pred_spring_temp,
  pred_winter_temp
)


# ------------------------------------------------------------
# 6.3 Humidity predictions
# ------------------------------------------------------------

pred_spring_hum <- make_predictions(
  model = visit_mod_humid_spring,
  data = spring_data,
  scaled_var = "humid_sc",
  original_var = "humidity",
  season = "Spring"
)

pred_winter_hum <- make_predictions(
  model = visit_mod_humid_winter,
  data = winter_data,
  scaled_var = "humid_sc",
  original_var = "humidity",
  season = "Winter"
)

pred_hum_all <- bind_rows(
  pred_spring_hum,
  pred_winter_hum
)


# ============================================================
# 7. MICROCLIMATE PREDICTION FIGURES
# ============================================================

# Predicted visitation is presented with 95% confidence
# intervals for each pollinator treatment and season.


# ------------------------------------------------------------
# 7.1 Common figure theme
# ------------------------------------------------------------

prediction_theme <- theme_bw() +

  theme(
    strip.text = element_text(
      size = 20,
      face = "bold"
    ),
    axis.title = element_text(
      size = 20,
      face = "bold"
    ),
    axis.text = element_text(size = 18),
    legend.title = element_text(
      size = 18,
      face = "bold"
    ),
    legend.text = element_text(size = 16),
    legend.position = "bottom"
  )


# ------------------------------------------------------------
# 7.2 Function to visualise model predictions
# ------------------------------------------------------------

plot_microclimate_predictions <- function(data, x_label) {

  ggplot(
    data,
    aes(
      x = x_value,
      y = predicted,
      colour = group,
      fill = group
    )
  ) +

    geom_ribbon(
      aes(
        ymin = conf.low,
        ymax = conf.high
      ),
      alpha = 0.25,
      colour = NA
    ) +

    geom_line(
      linewidth = 1.4
    ) +

    scale_colour_manual(
      values = pollinator_colours
    ) +

    scale_fill_manual(
      values = pollinator_colours
    ) +

    facet_wrap(
      ~ season,
      nrow = 1
    ) +

    labs(
      x = x_label,
      y = "Model-predicted visitation\n(per survey)",
      colour = "Pollinator",
      fill = "Pollinator"
    ) +

    prediction_theme

}


# ------------------------------------------------------------
# 7.3 Temperature figure
# ------------------------------------------------------------

p_temperature <- plot_microclimate_predictions(
  data = pred_temp_all,
  x_label = "Temperature (°C)"
)

print(p_temperature)

ggsave(
  filename = file.path(
    figure_dir,
    "visitation_temperature.pdf"
  ),
  plot = p_temperature,
  width = 12,
  height = 6,
  units = "in"
)


# ------------------------------------------------------------
# 7.4 Humidity figure
# ------------------------------------------------------------

p_humidity <- plot_microclimate_predictions(
  data = pred_hum_all,
  x_label = "Humidity (%)"
)

print(p_humidity)

ggsave(
  filename = file.path(
    figure_dir,
    "visitation_humidity.pdf"
  ),
  plot = p_humidity,
  width = 12,
  height = 6,
  units = "in"
)


# ============================================================
# 8. SPATIAL VISITATION FIGURE
# ============================================================

# Visitation was summarised across groups of three adjacent
# tunnel rows at each spatial position.
#
# Bubble area represents mean visitation, with an outer ring
# indicating mean visitation plus one standard error.
#
# Bubble colour represents pollinator treatment.
# Black squares indicate the fly deployment location.


# ------------------------------------------------------------
# 8.1 Prepare spatial summaries
# ------------------------------------------------------------

fig_spatial_data <- spatial_data %>%
  mutate(
    row_group = ceiling(Row_num / 3)
  ) %>%
  group_by(
    season,
    pollinator,
    x_pos_num,
    row_group
  ) %>%
  summarise(
    mean_visits = mean(visits, na.rm = TRUE),
    se_visits = sd(visits, na.rm = TRUE) / sqrt(n()),
    n_surveys = n(),
    .groups = "drop"
  ) %>%
  mutate(
    distance_m = x_pos_num * 7,

    # Offset pollinator treatments vertically to improve
    # their visual separation.

    y_offset = case_when(
      pollinator == "Bee" ~ -0.008,
      pollinator == "Fly" ~  0.008,
      TRUE ~ NA_real_
    )
  )


# ------------------------------------------------------------
# 8.2 Define plotting scales
# ------------------------------------------------------------

x_breaks <- sort(
  unique(fig_spatial_data$distance_m)
)

y_breaks <- sort(
  unique(fig_spatial_data$row_group)
)

max_visits <- max(
  c(
    fig_spatial_data$mean_visits,
    fig_spatial_data$mean_visits +
      fig_spatial_data$se_visits
  ),
  na.rm = TRUE
)

row_labels <- paste0(
  "Rows ",
  3 * y_breaks - 2,
  "–",
  3 * y_breaks
)


# ------------------------------------------------------------
# 8.3 Define fly deployment location
# ------------------------------------------------------------

deploy_box <- data.frame(
  season = c("Spring", "Winter"),
  distance_m = 66.5,
  row_group = median(y_breaks)
)


# ------------------------------------------------------------
# 8.4 Create spatial visitation figure
# ------------------------------------------------------------

p_spatial <- ggplot(
  fig_spatial_data,
  aes(
    x = distance_m,
    y = row_group + y_offset,
    size = mean_visits,
    fill = pollinator
  )
) +

  # Outer ring representing mean + SE.

  geom_point(
    aes(
      size = mean_visits + se_visits
    ),
    shape = 21,
    fill = NA,
    colour = "black",
    alpha = 0.3,
    stroke = 0.6,
    show.legend = FALSE
  ) +

  # Mean visitation.

  geom_point(
    shape = 21,
    colour = "black",
    stroke = 0.6,
    alpha = 0.9
  ) +

  scale_size_area(
    name = "Mean visitation",
    max_size = 8,
    limits = c(0, max_visits)
  ) +

  scale_fill_manual(
    name = "Pollinator",
    values = pollinator_colours
  ) +

  scale_x_continuous(
    name = "Distance along tunnel (m)",
    breaks = x_breaks
  ) +

  scale_y_continuous(
    name = "Tunnel rows",
    breaks = y_breaks,
    labels = row_labels
  ) +

  coord_cartesian(
    ylim = range(y_breaks) + c(-0.08, 0.08)
  ) +

  # Fly deployment location.

  geom_point(
    data = deploy_box,
    aes(
      x = distance_m,
      y = row_group + 0.008
    ),
    inherit.aes = FALSE,
    shape = 15,
    size = 4,
    colour = "black"
  ) +

  facet_wrap(
    ~ season,
    nrow = 1
  ) +

  guides(
    size = guide_legend(order = 1),
    fill = guide_legend(order = 2)
  ) +

  theme(

    strip.text.x = element_text(
      size = 25,
      face = "bold"
    ),

    axis.title.x = element_text(
      size = 25,
      face = "bold"
    ),

    axis.title.y = element_text(
      size = 25,
      face = "bold"
    ),

    axis.text.x = element_text(size = 20),

    axis.text.y = element_text(size = 20),

    legend.position = "bottom",

    legend.title = element_text(
      size = 25,
      face = "bold"
    ),

    legend.text = element_text(size = 25),

    legend.key.size = grid::unit(2, "lines"),

    legend.box = "vertical",

    panel.spacing = grid::unit(2.2, "lines"),

    plot.margin = margin(25, 35, 25, 35)

  )

print(p_spatial)


# ------------------------------------------------------------
# 8.5 Export spatial visitation figure
# ------------------------------------------------------------

ggsave(
  filename = file.path(
    figure_dir,
    "Fig1_spatial_visitation.pdf"
  ),
  plot = p_spatial,
  width = 14,
  height = 6,
  units = "in"
)


# ============================================================
# 9. MICROCLIMATIC CONDITIONS ACROSS THE DAY
# ============================================================

# Temperature and humidity were summarised by pollinator
# treatment, season and time of day.
#
# Points represent means, error bars represent standard errors,
# and sample sizes represent the number of surveys.


# ------------------------------------------------------------
# 9.1 Prepare plotting data
# ------------------------------------------------------------

# Time-of-day levels are reordered for visualisation only.

temporal_data <- spatial_data %>%
  mutate(
    temporal = factor(
      temporal,
      levels = c(
        "Morning",
        "Midday",
        "Afternoon"
      )
    )
  )


# Calculate the number of surveys in each panel.

n_by_panel <- temporal_data %>%
  group_by(
    season,
    temporal,
    pollinator
  ) %>%
  summarise(
    n_surveys = n(),
    .groups = "drop"
  )


# ------------------------------------------------------------
# 9.2 Common figure theme
# ------------------------------------------------------------

temporal_theme <- theme_bw() +

  theme(

    strip.text.x = element_text(
      size = 20,
      face = "bold"
    ),

    strip.text.y = element_text(
      size = 20,
      face = "bold"
    ),

    axis.title.x = element_text(
      size = 20,
      face = "bold"
    ),

    axis.title.y = element_text(
      size = 20,
      face = "bold"
    ),

    axis.text.x = element_text(size = 20),

    axis.text.y = element_text(size = 20),

    legend.position = "bottom"

  )


# ------------------------------------------------------------
# 9.3 Function to visualise temporal microclimate
# ------------------------------------------------------------

plot_temporal_microclimate <- function(
    variable,
    y_label,
    y_limits,
    label_y
) {

  ggplot(
    temporal_data,
    aes(
      x = pollinator,
      y = .data[[variable]]
    )
  ) +

    stat_summary(
      fun = mean,
      geom = "point",
      size = 2
    ) +

    stat_summary(
      fun.data = mean_se,
      geom = "errorbar",
      width = 0.2
    ) +

    facet_grid(
      season ~ temporal
    ) +

    labs(
      x = "Pollinator treatment",
      y = y_label
    ) +

    coord_cartesian(
      ylim = y_limits
    ) +

    geom_text(
      data = n_by_panel,
      aes(
        x = pollinator,
        label = paste0("n=", n_surveys)
      ),
      y = label_y,
      inherit.aes = FALSE,
      size = 3
    ) +

    temporal_theme

}


# ------------------------------------------------------------
# 9.4 Temperature across the day
# ------------------------------------------------------------

p_temporal_temperature <- plot_temporal_microclimate(
  variable = "temperature",
  y_label = "Temperature (°C)",
  y_limits = c(0, 40),
  label_y = 5
)

print(p_temporal_temperature)

ggsave(
  filename = file.path(
    figure_dir,
    "SupFig1_temp.pdf"
  ),
  plot = p_temporal_temperature,
  width = 12,
  height = 6,
  units = "in"
)


# ------------------------------------------------------------
# 9.5 Humidity across the day
# ------------------------------------------------------------

p_temporal_humidity <- plot_temporal_microclimate(
  variable = "humidity",
  y_label = "Humidity (%)",
  y_limits = c(0, 100),
  label_y = 25
)

print(p_temporal_humidity)

ggsave(
  filename = file.path(
    figure_dir,
    "SupFig2_humidity.pdf"
  ),
  plot = p_temporal_humidity,
  width = 12,
  height = 6,
  units = "in"
)


# ============================================================
# 10. REPRODUCIBILITY INFORMATION
# ============================================================

# Record R version, operating system and package versions.

sessionInfo()

# ============================================================
# END OF SCRIPT
# ============================================================


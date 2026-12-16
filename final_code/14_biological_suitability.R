library(tidyverse)
library(sf)
library(spdep)
library(spatialreg)

bio_spatial_data <- readRDS("processed_data/spatial_reg_data.rds")

bio_queen_neighbors <- readRDS("results/queen_neighbors.rds")

bio_queen_weights <- readRDS("results/queen_weights.rds")

bio_spatial_geometry <- readRDS("processed_data/histoplasmosis_spatial.rds")

bio_climate_annual <- read_csv(
  "processed_data/climate_annual_1971_2016.csv",
  col_types = cols(county_code = col_character()),
  show_col_types = FALSE
)

bio_previous_sem <- readRDS("results/spatial_sem_centered.rds")

bio_suitability_variables <- c(
  "historical_favorable_months",
  "recent_favorable_months",
  "favorable_months_change",
  "historical_favorable_precip",
  "recent_favorable_precip",
  "favorable_precip_change"
)

# Reconstructed input diagnostics
bio_variable_check <- tibble(Predictor = bio_suitability_variables,
                             Present = Predictor %in% names(bio_spatial_data))
stopifnot(all(bio_variable_check$Present))
bio_missing_check <- tibble(Predictor = bio_suitability_variables,
  Missing = map_int(Predictor, function(x) sum(is.na(bio_spatial_data[[x]]))))
bio_predictor_summary <- bio_spatial_data %>%
  dplyr::select(all_of(bio_suitability_variables)) %>%
  pivot_longer(everything(), names_to = "Predictor", values_to = "Value") %>%
  group_by(Predictor) %>%
  summarise(
    N = n(),
    Mean = mean(Value),
    SD = sd(Value),
    Minimum = min(Value),
    Q05 = quantile(Value, 0.05),
    Q25 = quantile(Value, 0.25),
    Median = median(Value),
    Q75 = quantile(Value, 0.75),
    Q95 = quantile(Value, 0.95),
    Maximum = max(Value),
    .groups = "drop"
  )

bio_calculation_check <- bio_spatial_data %>% as_tibble() %>%
  summarise(
    Invalid_recent_months = sum(recent_favorable_months < 0 |
                                  recent_favorable_months > 12),
    
    Invalid_historical_months = sum(
      historical_favorable_months < 0 |
        historical_favorable_months > 12
    ),
    
    Negative_recent_favorable_precip = sum(recent_favorable_precip < 0),
    
    Negative_historical_favorable_precip = sum(historical_favorable_precip < 0),
    
    Recent_precip_exceeds_total = sum(recent_favorable_precip > recent_precip + 1e-8),
    
    Historical_precip_exceeds_total = sum(historical_favorable_precip >
                                            historical_precip + 1e-8),
    
    Months_change_error = max(abs(
      favorable_months_change -
        (recent_favorable_months -
           historical_favorable_months)
    )),
    
    Precip_change_error = max(abs(
      favorable_precip_change -
        (recent_favorable_precip -
           historical_favorable_precip)
    )),
    
    Log_incidence_error = max(abs(log_incidence - log1p(incidence)))
  )

bio_suitability_change_summary <- bio_spatial_data %>%
  dplyr::select(favorable_months_change, favorable_precip_change) %>%
  pivot_longer(everything(), names_to = "Predictor", values_to = "Change") %>%
  group_by(Predictor) %>%
  summarise(
    N_counties = n(),
    
    Increased = sum(Change > 1e-8),
    
    Decreased = sum(Change < -1e-8),
    
    Unchanged = sum(abs(Change) <= 1e-8),
    
    Percent_increased = 100 * Increased / N_counties,
    
    Percent_decreased = 100 * Decreased / N_counties,
    
    Percent_unchanged = 100 * Unchanged / N_counties,
    
    Mean_change = mean(Change),
    
    Median_change = median(Change),
    
    .groups = "drop"
  )

bio_predictor_labels <- c(
  recent_favorable_months =
    "Contemporary favorable months (months/year)",
  
  recent_favorable_precip =
    "Contemporary favorable precipitation (mm/year)",
  
  favorable_months_change =
    "Historical change in favorable months (months/year)",
  
  favorable_precip_change =
    "Historical change in favorable precipitation (mm/year)"
)

bio_distribution_data <- bio_spatial_data %>%
  dplyr::select(all_of(names(bio_predictor_labels))) %>%
  pivot_longer(everything(), names_to = "Predictor", values_to = "Value") %>%
  mutate(Predictor = factor(
    Predictor,
    levels = names(bio_predictor_labels),
    labels = unname(bio_predictor_labels)
  ))

bio_distribution_plot <- ggplot(bio_distribution_data, aes(x = Value)) +
  geom_histogram(
    bins = 35,
    fill = "#21836E",
    color = "white",
    linewidth = 0.2
  ) +
  facet_wrap(~ Predictor, scales = "free", ncol = 2) +
  labs(
    title = "Distribution of Biological Climate Suitability",
    subtitle = "Contemporary conditions and historical changes across 3,104 counties",
    x = NULL,
    y = "Number of counties",
    caption = paste(
      "Favorable months are defined using",
      "monthly mean temperatures of 18–28°C."
    )
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold"),
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

bio_distribution_plot

ggsave(
  "figures/bio_suitability_distributions.png",
  bio_distribution_plot,
  width = 12,
  height = 8,
  dpi = 300
)

bio_correlation_variables <- c(
  "log_incidence",
  "recent_temp",
  "recent_precip",
  "temp_change",
  "precip_change",
  "recent_favorable_months",
  "recent_favorable_precip",
  "favorable_months_change",
  "favorable_precip_change"
)

bio_correlation_matrix <- bio_spatial_data %>%
  dplyr::select(all_of(bio_correlation_variables)) %>%
  cor(method = "pearson")

bio_hypothesis_correlations <- tibble(
  Hypothesis = c("H1", "H2", "H3", "H4"),
  
  Predictor = c(
    "recent_favorable_months",
    "recent_favorable_precip",
    "favorable_months_change",
    "favorable_precip_change"
  )
) %>%
  mutate(Pearson_r = map_dbl(
    Predictor,
    ~ cor(bio_spatial_data[[.x]], bio_spatial_data$log_incidence)
  ),
  
  Spearman_rho = map_dbl(
    Predictor,
    ~ cor(bio_spatial_data[[.x]], bio_spatial_data$log_incidence, method = "spearman")
  ))

bio_correlation_long <- as.data.frame(as.table(bio_correlation_matrix)) %>%
  as_tibble() %>%
  rename(Predictor1 = Var1,
         Predictor2 = Var2,
         Correlation = Freq)

bio_correlation_plot <- ggplot(bio_correlation_long,
                               aes(x = Predictor1, y = Predictor2, fill = Correlation)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.2f", Correlation)), size = 3.5) +
  scale_fill_gradient2(
    low = "#B74646",
    mid = "white",
    high = "#21836E",
    midpoint = 0,
    limits = c(-1, 1)
  ) +
  coord_equal() +
  labs(
    title = "Correlation Among Biological Climate Predictors",
    subtitle = "Conventional climate and biological suitability variables",
    x = NULL,
    y = NULL,
    fill = "Pearson r"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank()
  )

bio_correlation_plot

ggsave(
  "figures/bio_suitability_correlations.png",
  bio_correlation_plot,
  width = 12,
  height = 10,
  dpi = 300
)

write_csv(bio_variable_check, "results/bio_variable_check.csv")

write_csv(bio_missing_check, "results/bio_missing_check.csv")

write_csv(bio_predictor_summary, "results/bio_predictor_summary.csv")

write_csv(bio_calculation_check, "results/bio_calculation_check.csv")

write_csv(bio_suitability_change_summary,
          "results/bio_suitability_change_summary.csv")

write_csv(bio_hypothesis_correlations,
          "results/bio_hypothesis_correlations.csv")

write_csv(bio_correlation_long, "results/bio_correlation_matrix.csv")

bio_model_data <- bio_spatial_data %>%
  mutate(
    # Conventional contemporary climate
    
    bio_temp_c =
      recent_temp - mean(recent_temp),
    
    bio_precip_c =
      (recent_precip - mean(recent_precip)) / 100,
    
    # Conventional historical climate changes
    
    bio_temp_change_c =
      temp_change - mean(temp_change),
    
    bio_precip_change_c =
      (precip_change - mean(precip_change)) / 100,
    
    # Contemporary biological suitability
    
    bio_months_c =
      recent_favorable_months -
      mean(recent_favorable_months),
    
    bio_fav_precip_c =
      (recent_favorable_precip -
         mean(recent_favorable_precip)) / 100,
    
    # Historical biological suitability changes
    
    bio_months_change_c =
      favorable_months_change -
      mean(favorable_months_change),
    
    bio_fav_precip_change_c =
      (favorable_precip_change -
         mean(favorable_precip_change)) / 100
  )

bio_centering_check <- bio_model_data %>%
  dplyr::select(
    bio_temp_c,
    bio_precip_c,
    bio_temp_change_c,
    bio_precip_change_c,
    bio_months_c,
    bio_fav_precip_c,
    bio_months_change_c,
    bio_fav_precip_change_c
  ) %>%
  pivot_longer(everything(), names_to = "Predictor", values_to = "Value") %>%
  group_by(Predictor) %>%
  summarise(
    Mean = mean(Value),
    SD = sd(Value),
    Minimum = min(Value),
    Maximum = max(Value),
    Nonfinite = sum(!is.finite(Value)),
    .groups = "drop"
  )

bio_formulas <- list(
  BIO0 = log_incidence ~
    bio_temp_c +
    I(bio_temp_c^2) +
    bio_precip_c +
    I(bio_precip_c^2),
  
  BIO1a = log_incidence ~
    bio_months_c +
    bio_precip_c +
    I(bio_precip_c^2),
  
  BIO1 = log_incidence ~
    bio_months_c +
    bio_fav_precip_c,
  
  BIO2 = log_incidence ~
    bio_months_c +
    bio_fav_precip_c +
    bio_months_change_c +
    bio_fav_precip_change_c,
  
  BIO3a = log_incidence ~
    bio_temp_c +
    I(bio_temp_c^2) +
    bio_precip_c +
    I(bio_precip_c^2) +
    bio_months_change_c,
  
  # H4: favorable precipitation change,
  # controlling for conventional contemporary climate
  
  BIO3b = log_incidence ~
    bio_temp_c +
    I(bio_temp_c^2) +
    bio_precip_c +
    I(bio_precip_c^2) +
    bio_fav_precip_change_c,
  
  BIO3 = log_incidence ~
    bio_temp_c +
    I(bio_temp_c^2) +
    bio_precip_c +
    I(bio_precip_c^2) +
    bio_months_change_c +
    bio_fav_precip_change_c,
  
  BIO4 = log_incidence ~
    bio_temp_c +
    I(bio_temp_c^2) +
    bio_precip_c +
    I(bio_precip_c^2) +
    bio_months_c +
    bio_fav_precip_c +
    bio_months_change_c +
    bio_fav_precip_change_c,
  
  BIO5 = log_incidence ~
    bio_temp_c +
    I(bio_temp_c^2) +
    bio_precip_c +
    I(bio_precip_c^2) +
    bio_temp_change_c +
    I(bio_temp_change_c^2) +
    bio_precip_change_c +
    I(bio_precip_change_c^2) +
    bio_months_change_c +
    bio_fav_precip_change_c
)

bio_ols_models <- map(bio_formulas,
                      ~ lm(
                        formula = .x,
                        data = bio_model_data,
                        na.action = na.fail
                      ))

bio_vif_results <- imap_dfr(bio_ols_models, function(model, model_name) {
  vif_values <- car::vif(model)
  
  tibble(
    Model = model_name,
    Predictor = names(vif_values),
    VIF = as.numeric(vif_values)
  )
})

bio_vif_summary <- bio_vif_results %>%
  group_by(Model) %>%
  summarise(
    N_predictors = n(),
    Mean_VIF = mean(VIF),
    Median_VIF = median(VIF),
    Maximum_VIF = max(VIF),
    N_above_5 = sum(VIF > 5),
    N_above_10 = sum(VIF > 10),
    .groups = "drop"
  ) %>%
  arrange(Maximum_VIF)

bio_high_vif <- bio_vif_results %>%
  filter(VIF > 5) %>%
  arrange(desc(VIF))

bio_vif_plot <- ggplot(bio_vif_summary,
                       aes(
                         x = reorder(Model, Maximum_VIF),
                         y = Maximum_VIF,
                         fill = Maximum_VIF > 5
                       )) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 5,
             linetype = "dashed",
             color = "#D29B40") +
  geom_hline(yintercept = 10,
             linetype = "dashed",
             color = "#B74646") +
  geom_text(aes(label = sprintf("%.2f", Maximum_VIF)), hjust = -0.15, size = 4) +
  scale_fill_manual(values = c("FALSE" = "#21836E", "TRUE" = "#B74646"),
                    guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  coord_flip() +
  labs(
    title = "Multicollinearity in Biological Suitability Models",
    subtitle = "Maximum variance inflation factor by model",
    x = NULL,
    y = "Maximum VIF",
    caption = "Dashed lines indicate diagnostic thresholds of 5 and 10."
  ) +
  theme_minimal(base_size = 13) +
  theme(plot.title = element_text(face = "bold"),
        panel.grid.minor = element_blank())

bio_vif_plot

ggsave(
  "figures/bio_suitability_vif.png",
  bio_vif_plot,
  width = 10,
  height = 6,
  dpi = 300
)

bio_sem_models <- imap(bio_formulas, function(model_formula, model_name) {
  message("Fitting spatial error model: ", model_name)
  
  spatialreg::errorsarlm(
    formula = model_formula,
    data = bio_model_data,
    listw = bio_queen_weights,
    method = "Matrix",
    zero.policy = TRUE,
    na.action = na.fail
  )
})

bio_sem_fit_check <- imap_dfr(bio_sem_models, function(model, model_name) {
  tibble(
    Model = model_name,
    N_observations = length(residuals(model)),
    N_coefficients = length(model$coefficients),
    Lambda = model$lambda,
    Nonfinite_coefficients = sum(!is.finite(model$coefficients)),
    Nonfinite_residuals = sum(!is.finite(residuals(model))),
    AIC = AIC(model)
  )
})


bio_sem_comparison <- imap_dfr(bio_sem_models, function(model, model_name) {
  tibble(
    Model = model_name,
    N = length(residuals(model)),
    N_parameters = attr(logLik(model), "df"),
    AIC = AIC(model),
    BIC = BIC(model),
    Log_likelihood = as.numeric(logLik(model)),
    Lambda = model$lambda
  )
}) %>%
  mutate(
    Delta_AIC = AIC - min(AIC),
    Delta_BIC = BIC - min(BIC),
    
    AIC_improvement_over_BIO0 =
      AIC[Model == "BIO0"] - AIC
  ) %>%
  arrange(AIC)

bio_sem_coefficients <- imap_dfr(bio_sem_models, function(model, model_name) {
  coefficient_table <- summary(model)$Coef
  
  tibble(
    Model = model_name,
    Predictor = rownames(coefficient_table),
    Estimate = coefficient_table[, 1],
    SE = coefficient_table[, 2],
    Z = coefficient_table[, 3],
    P_value = coefficient_table[, 4],
    
    Lower_CI = Estimate - 1.96 * SE,
    Upper_CI = Estimate + 1.96 * SE
  )
})

bio_suitability_coefficients <- bio_sem_coefficients %>%
  filter(
    Predictor %in% c(
      "bio_months_c",
      "bio_fav_precip_c",
      "bio_months_change_c",
      "bio_fav_precip_change_c"
    )
  )

saveRDS(bio_model_data, "processed_data/bio_model_data.rds")

saveRDS(bio_formulas, "results/bio_formulas.rds")

saveRDS(bio_ols_models, "models/bio_ols_models.rds")

saveRDS(bio_sem_models, "models/bio_sem_models.rds")

write_csv(bio_centering_check, "results/bio_centering_check.csv")

write_csv(bio_vif_results, "results/bio_vif_results.csv")

write_csv(bio_vif_summary, "results/bio_vif_summary.csv")

write_csv(bio_sem_fit_check, "results/bio_sem_fit_check.csv")

write_csv(bio_sem_comparison, "results/bio_sem_comparison.csv")

write_csv(bio_sem_coefficients, "results/bio_sem_coefficients.csv")

write_csv(bio_suitability_coefficients,
          "results/bio_suitability_coefficients.csv")

bio_primary_hypothesis_plan <- tribble(
  ~ Hypothesis,
  ~ Model,
  ~ Predictor,
  "H1",
  "BIO1a",
  "bio_months_c",
  "H2",
  "BIO1",
  "bio_fav_precip_c",
  "H3",
  "BIO3a",
  "bio_months_change_c",
  "H4",
  "BIO3b",
  "bio_fav_precip_change_c"
)

bio_primary_hypothesis_tests <-
  bio_primary_hypothesis_plan %>%
  left_join(
    bio_sem_coefficients,
    by = c("Model", "Predictor"),
    relationship = "one-to-one"
  ) %>%
  mutate(
    P_adjusted = p.adjust(P_value, method = "BH"),
    
    Expected_direction = "Positive",
    
    Observed_direction = case_when(Estimate > 0 ~ "Positive", Estimate < 0 ~ "Negative", TRUE ~ "Zero"),
    
    Significant = P_adjusted < 0.05,
    
    Primary_test_result = case_when(
      Significant & Estimate > 0 ~
        "Supported",
      
      Significant & Estimate < 0 ~
        "Opposite direction",
      
      TRUE ~ "Not statistically supported"
    )
  )

bio_primary_effect_sizes <-
  bio_primary_hypothesis_tests %>%
  mutate(
    Increment = case_when(
      Hypothesis == "H1" ~ 1,
      Hypothesis == "H2" ~ 1,
      Hypothesis == "H3" ~ 0.25,
      Hypothesis == "H4" ~ 0.5
    ),
    
    Effect_unit = case_when(
      Hypothesis == "H1" ~
        "1 additional favorable month/year",
      
      Hypothesis == "H2" ~
        "100 mm additional favorable precipitation",
      
      Hypothesis == "H3" ~
        "0.25-month increase in favorable duration",
      
      Hypothesis == "H4" ~
        "50 mm increase in favorable precipitation"
    ),
    
    Scaled_estimate = Estimate * Increment,
    
    Multiplicative_effect =
      exp(Scaled_estimate),
    
    Percent_change =
      100 * (exp(Scaled_estimate) - 1),
    
    Lower_percent =
      100 * (exp(Lower_CI * Increment) - 1),
    
    Upper_percent =
      100 * (exp(Upper_CI * Increment) - 1)
  )

print(
  bio_primary_effect_sizes %>%
    dplyr::select(
      Hypothesis,
      Effect_unit,
      Percent_change,
      Lower_percent,
      Upper_percent,
      P_value,
      P_adjusted,
      Primary_test_result
    ),
  n = Inf,
  width = Inf
)

bio_primary_effect_plot <-
  bio_primary_effect_sizes %>%
  mutate(
    Hypothesis_label = case_when(
      Hypothesis == "H1" ~
        "H1: Contemporary favorable months",
      
      Hypothesis == "H2" ~
        "H2: Contemporary favorable precipitation",
      
      Hypothesis == "H3" ~
        "H3: Historical favorable months change",
      
      Hypothesis == "H4" ~
        "H4: Historical favorable precipitation change"
    ),
    
    Hypothesis_label = factor(Hypothesis_label, levels = rev(Hypothesis_label)),
    
    Significance = if_else(P_adjusted < 0.05, "Significant", "Not significant")
  ) %>%
  ggplot(aes(x = Percent_change, y = Hypothesis_label, color = Significance)) +
  geom_vline(xintercept = 0,
             linetype = "dashed",
             color = "grey45") +
  geom_errorbar(
    aes(xmin = Lower_percent, xmax = Upper_percent),
    orientation = "y",
    width = 0.15,
    linewidth = 0.8
  ) +
  geom_point(size = 3.5) +
  scale_color_manual(values = c(
    "Significant" = "#21836E",
    "Not significant" = "#858585"
  )) +
  labs(
    title = "Biological Climate Suitability and Histoplasmosis",
    subtitle = "Hypothesis-specific spatial error models",
    x = "Difference in geometric incidence-plus-one (%)",
    y = NULL,
    color = "BH-adjusted significance",
    caption = paste(
      "Intervals represent pointwise 95% confidence intervals.",
      "Reporting increments differ among hypotheses.",
      sep = "\n"
    )
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    legend.position = "bottom"
  )

bio_primary_effect_plot

ggsave(
  "figures/bio_primary_hypothesis_effects.png",
  bio_primary_effect_plot,
  width = 12,
  height = 6,
  dpi = 300
)

bio_conventional_history_formula <-
  log_incidence ~
  bio_temp_c +
  I(bio_temp_c^2) +
  bio_precip_c +
  I(bio_precip_c^2) +
  bio_temp_change_c +
  I(bio_temp_change_c^2) +
  bio_precip_change_c +
  I(bio_precip_change_c^2)

bio_conventional_history_sem <-
  spatialreg::errorsarlm(
    formula = bio_conventional_history_formula,
    data = bio_model_data,
    listw = bio_queen_weights,
    method = "Matrix",
    zero.policy = TRUE,
    na.action = na.fail
  )

AIC(bio_conventional_history_sem)
BIC(bio_conventional_history_sem)

bio_lrt_models <- c(bio_sem_models,
                    list(BIO_history = bio_conventional_history_sem))

bio_lrt_plan <- tribble(
  ~ Comparison,
  ~ Reduced,
  ~ Full,
  
  "Historical suitability changes",
  "BIO1",
  "BIO2",
  
  "Historical favorable months change",
  "BIO0",
  "BIO3a",
  
  "Historical favorable precipitation change",
  "BIO0",
  "BIO3b",
  
  "Joint historical suitability changes",
  "BIO0",
  "BIO3",
  
  "All biological suitability predictors",
  "BIO0",
  "BIO4",
  
  "Conventional historical climate changes",
  "BIO0",
  "BIO_history",
  
  "Additional biological historical changes",
  "BIO_history",
  "BIO5"
)

bio_lrt_results <- pmap_dfr(bio_lrt_plan, function(Comparison, Reduced, Full) {
  reduced_model <- bio_lrt_models[[Reduced]]
  full_model <- bio_lrt_models[[Full]]
  
  reduced_ll <- logLik(reduced_model)
  full_ll <- logLik(full_model)
  
  stopifnot(length(residuals(reduced_model)) ==
              length(residuals(full_model)))
  
  lr_statistic <- 2 * (as.numeric(full_ll) -
                         as.numeric(reduced_ll))
  
  df_difference <-
    attr(full_ll, "df") -
    attr(reduced_ll, "df")
  
  stopifnot(df_difference > 0, lr_statistic >= -1e-6)
  
  tibble(
    Comparison = Comparison,
    Reduced = Reduced,
    Full = Full,
    LR = lr_statistic,
    DF = df_difference,
    
    P_value = pchisq(lr_statistic, df = df_difference, lower.tail = FALSE),
    
    AIC_improvement =
      AIC(reduced_model) -
      AIC(full_model),
    
    BIC_improvement =
      BIC(reduced_model) -
      BIC(full_model)
  )
}) %>%
  mutate(P_adjusted = p.adjust(P_value, method = "BH"),
         
         Significant = P_adjusted < 0.05)

print(bio_lrt_results, n = Inf, width = Inf)

set.seed(123)

bio_residual_moran <- imap_dfr(bio_lrt_models, function(model, model_name) {
  model_residuals <- residuals(model)
  
  moran_result <- spdep::moran.mc(
    model_residuals,
    listw = bio_queen_weights,
    nsim = 9999,
    alternative = "two.sided",
    zero.policy = TRUE
  )
  
  tibble(
    Model = model_name,
    
    Moran_I = as.numeric(moran_result$statistic),
    
    P_value = moran_result$p.value,
    
    Lambda = model$lambda,
    
    N = length(model_residuals)
  )
}) %>%
  mutate(P_adjusted = p.adjust(P_value, method = "BH"),
         
         Significant = P_adjusted < 0.05) %>%
  arrange(desc(abs(Moran_I)))

print(bio_residual_moran, n = Inf, width = Inf)

bio_residual_moran_plot <-
  ggplot(bio_residual_moran,
         aes(
           x = reorder(Model, Moran_I),
           y = Moran_I,
           fill = Significant
         )) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 0,
             linetype = "dashed",
             color = "grey40") +
  scale_fill_manual(
    values = c("TRUE" = "#B74646", "FALSE" = "#21836E"),
    labels = c("TRUE" = "Significant", "FALSE" = "Not significant")
  ) +
  coord_flip() +
  labs(
    title = "Residual Spatial Autocorrelation",
    subtitle = "Biological climate suitability spatial error models",
    x = NULL,
    y = "Residual Moran's I",
    fill = "BH-adjusted significance",
    caption = "9,999 permutations per model."
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    legend.position = "bottom"
  )

bio_residual_moran_plot

ggsave(
  "figures/bio_residual_moran.png",
  bio_residual_moran_plot,
  width = 10,
  height = 6,
  dpi = 300
)

bio_hypothesis_sensitivity <-
  bio_suitability_coefficients %>%
  mutate(
    Hypothesis = case_when(
      Predictor == "bio_months_c" ~ "H1",
      
      Predictor == "bio_fav_precip_c" ~ "H2",
      
      Predictor == "bio_months_change_c" ~ "H3",
      
      Predictor == "bio_fav_precip_change_c" ~ "H4"
    )
  ) %>%
  left_join(
    bio_primary_hypothesis_plan %>%
      mutate(Primary_test = TRUE),
    
    by = c("Hypothesis", "Model", "Predictor")
  ) %>%
  mutate(
    Primary_test = replace_na(Primary_test, FALSE),
    
    Direction = case_when(Estimate > 0 ~ "Positive", Estimate < 0 ~ "Negative", TRUE ~ "Zero")
  ) %>%
  arrange(Hypothesis, Model)

bio_sensitivity_summary <-
  bio_hypothesis_sensitivity %>%
  group_by(Hypothesis) %>%
  summarise(
    N_models = n(),
    
    Positive_coefficients =
      sum(Estimate > 0),
    
    Negative_coefficients =
      sum(Estimate < 0),
    
    Positive_significant_raw =
      sum(Estimate > 0 & P_value < 0.05),
    
    Negative_significant_raw =
      sum(Estimate < 0 & P_value < 0.05),
    
    Minimum_estimate = min(Estimate),
    
    Maximum_estimate = max(Estimate),
    
    Direction_consistent =
      all(Estimate > 0) |
      all(Estimate < 0),
    
    .groups = "drop"
  )

print(bio_hypothesis_sensitivity, n = Inf, width = Inf)

print(bio_sensitivity_summary, n = Inf, width = Inf)

bio_sensitivity_plot <-
  ggplot(bio_hypothesis_sensitivity,
         aes(x = Estimate, y = Model, color = Primary_test)) +
  geom_vline(xintercept = 0,
             linetype = "dashed",
             color = "grey45") +
  geom_errorbar(
    aes(xmin = Lower_CI, xmax = Upper_CI),
    orientation = "y",
    width = 0.15,
    linewidth = 0.7
  ) +
  geom_point(size = 3) +
  facet_wrap(~ Hypothesis, scales = "free_y", ncol = 2) +
  scale_color_manual(
    values = c("TRUE" = "#21836E", "FALSE" = "#858585"),
    labels = c("TRUE" = "Primary model", "FALSE" = "Alternative model")
  ) +
  labs(
    title = "Sensitivity of Biological Climate Associations",
    subtitle = "Coefficient estimates across spatial model specifications",
    x = "Regression coefficient on log(1 + incidence) scale",
    y = NULL,
    color = "Model role",
    caption = paste(
      "Intervals represent pointwise 95% confidence intervals.",
      "Predictor units differ across hypotheses.",
      sep = "\n"
    )
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold"),
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    legend.position = "bottom"
  )

bio_sensitivity_plot

ggsave(
  "figures/bio_hypothesis_sensitivity.png",
  bio_sensitivity_plot,
  width = 12,
  height = 8,
  dpi = 300
)

write_csv(bio_primary_hypothesis_plan,
          "results/bio_primary_hypothesis_plan.csv")

write_csv(bio_primary_hypothesis_tests,
          "results/bio_primary_hypothesis_tests.csv")

write_csv(bio_primary_effect_sizes,
          "results/bio_primary_effect_sizes.csv")

write_csv(bio_lrt_results, "results/bio_lrt_results.csv")

write_csv(bio_residual_moran, "results/bio_residual_moran.csv")

write_csv(bio_hypothesis_sensitivity,
          "results/bio_hypothesis_sensitivity.csv")

write_csv(bio_sensitivity_summary,
          "results/bio_sensitivity_summary.csv")

saveRDS(bio_conventional_history_sem,
        "models/bio_conventional_history_sem.rds")

saveRDS(bio_lrt_models, "models/bio_lrt_models.rds")

saveRDS(
  bio_conventional_history_formula,
  "results/bio_conventional_history_formula.rds"
)



bio_primary_hypothesis_tests <-
  bio_primary_hypothesis_tests %>%
  mutate(
    P_value = 2 * pnorm(abs(Z), lower.tail = FALSE),
    P_adjusted = p.adjust(P_value, method = "BH")
  )

bio_primary_effect_sizes <-
  bio_primary_effect_sizes %>%
  dplyr::select(-P_value, -P_adjusted) %>%
  left_join(
    bio_primary_hypothesis_tests %>%
      dplyr::select(Hypothesis, P_value, P_adjusted),
    by = "Hypothesis",
    relationship = "one-to-one"
  )

print(
  bio_primary_hypothesis_tests %>%
    dplyr::select(Hypothesis, Z, P_value, P_adjusted),
  width = Inf
)

write_csv(bio_primary_hypothesis_tests,
          "results/bio_primary_hypothesis_tests.csv")

write_csv(bio_primary_effect_sizes,
          "results/bio_primary_effect_sizes.csv")
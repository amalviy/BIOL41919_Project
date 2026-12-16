library(tidyverse)
library(sf)
library(spdep)
library(spatialreg)

set.seed(123)

climate_annual <- read_csv(
  "processed_data/climate_annual_1971_2016.csv",
  col_types = cols(county_code = col_character())
)

climate_county <- read_csv(
  "processed_data/climate_county_predictors.csv",
  col_types = cols(county_code = col_character())
)

spatial_reg_data <- readRDS("processed_data/spatial_reg_data.rds")

temporal_data <- read_csv("processed_data/temporal_analysis_data.csv",
                          col_types = cols(fips = col_character()))


queen_nb_final <- readRDS("results/queen_neighbors.rds")

queen_weights <- readRDS("results/queen_weights.rds")


previous_temporal_comparison <- read_csv("results/temporal_model_comparison.csv")

previous_antecedent_comparison <- read_csv("results/antecedent_model_comparison.csv")

colnames(climate_county)[str_detect(colnames(climate_county),
                                    "prior|historical|recent|lag|antecedent")]

colnames(temporal_data)[str_detect(colnames(temporal_data),
                                   "prior|historical|recent|lag|antecedent")]

colnames(spatial_reg_data)[str_detect(colnames(spatial_reg_data),
                                      "prior|historical|recent|lag|antecedent")]


spatial_validation <- tibble(
  n_counties = nrow(spatial_reg_data),
  n_neighbors = length(queen_nb_final),
  n_weights = length(queen_weights$neighbours),
  connected_components = n.comp.nb(queen_nb_final)$nc,
  isolated_counties = sum(card(queen_nb_final) == 0),
  county_order_matches = identical(as.character(spatial_reg_data$fips), as.character(
    attr(queen_weights$neighbours, "region.id")
  ))
)

climate_annual %>%
  summarise(
    first_year = min(year),
    last_year = max(year),
    n_counties = n_distinct(county_code),
    n_observations = n()
  )

climate_annual %>%
  group_by(county_code) %>%
  summarise(n_years = n_distinct(year), .groups = "drop") %>%
  count(n_years)


climate_prior3 <- climate_annual %>%
  filter(between(year, 2004, 2006)) %>%
  group_by(county_code) %>%
  summarise(
    n_years = n_distinct(year),
    prior3_temp = mean(annual_temp),
    prior3_precip = mean(annual_precip),
    .groups = "drop"
  )

spatial_temporal_data <- spatial_reg_data %>%
  mutate(county_code = as.character(county_code)) %>%
  left_join(climate_prior3 %>%
              select(-n_years),
            by = "county_code",
            relationship = "many-to-one")


exposure_variables <- c(
  "historical_temp",
  "historical_precip",
  "prior10_temp",
  "prior10_precip",
  "prior5_temp",
  "prior5_precip",
  "prior3_temp",
  "prior3_precip",
  "prior1_temp",
  "prior1_precip",
  "recent_temp",
  "recent_precip",
  "log_incidence"
)

spatial_temporal_data %>%
  summarise(across(all_of(exposure_variables), ~ sum(!is.finite(.x)))) %>%
  pivot_longer(everything(), names_to = "Variable", values_to = "Missing_or_nonfinite") %>%
  print(n = Inf)

exposure_windows <- tribble(
  ~ Model,
  ~ Period,
  ~ Temp_variable,
  ~ Precip_variable,
  
  "ST0",
  "Historical (1971-2000)",
  "historical_temp",
  "historical_precip",
  
  "ST1",
  "Prior 10 years (1997-2006)",
  "prior10_temp",
  "prior10_precip",
  
  "ST2",
  "Prior 5 years (2002-2006)",
  "prior5_temp",
  "prior5_precip",
  
  "ST3",
  "Prior 3 years (2004-2006)",
  "prior3_temp",
  "prior3_precip",
  
  "ST4",
  "Prior 1 year (2006)",
  "prior1_temp",
  "prior1_precip",
  
  "ST5",
  "Contemporary (2007-2016)",
  "recent_temp",
  "recent_precip"
)

exposure_summary <- exposure_windows %>%
  rowwise() %>%
  mutate(
    Mean_temp = mean(spatial_temporal_data[[Temp_variable]]),
    
    SD_temp = sd(spatial_temporal_data[[Temp_variable]]),
    
    Mean_precip = mean(spatial_temporal_data[[Precip_variable]]),
    
    SD_precip = sd(spatial_temporal_data[[Precip_variable]])
  ) %>%
  ungroup()

temp_exposure_cor <- spatial_temporal_data %>%
  select(all_of(exposure_windows$Temp_variable)) %>%
  cor()


precip_exposure_cor <- spatial_temporal_data %>%
  select(all_of(exposure_windows$Precip_variable)) %>%
  cor()

fit_temporal_sem <- function(temp_variable, precip_variable) {
  model_data <- spatial_temporal_data %>%
    mutate(
      exposure_temp_c =
        .data[[temp_variable]] -
        mean(.data[[temp_variable]]),
      
      exposure_precip_c =
        (.data[[precip_variable]] -
           mean(.data[[precip_variable]])) / 100
    )
  
  model <- errorsarlm(
    log_incidence ~
      exposure_temp_c +
      I(exposure_temp_c^2) +
      exposure_precip_c +
      I(exposure_precip_c^2),
    
    data = model_data,
    listw = queen_weights,
    method = "Matrix",
    zero.policy = TRUE,
    na.action = na.fail
  )
  
  return(model)
}

spatial_temporal_models <- list()

for (i in seq_len(nrow(exposure_windows))) {
  model_name <- exposure_windows$Model[i]
  
  message("Fitting ", model_name, ": ", exposure_windows$Period[i])
  
  spatial_temporal_models[[model_name]] <-
    fit_temporal_sem(
      temp_variable =
        exposure_windows$Temp_variable[i],
      
      precip_variable =
        exposure_windows$Precip_variable[i]
    )
}

names(spatial_temporal_models)

saveRDS(spatial_temporal_models,
        "results/spatial_temporal_models.rds")

saveRDS(spatial_temporal_data,
        "processed_data/spatial_temporal_data.rds")

write_csv(exposure_summary, "results/spatial_exposure_summary.csv")

spatial_temporal_comparison <- imap_dfr(spatial_temporal_models, function(model, model_name) {
  tibble(
    Model = model_name,
    
    N = length(residuals(model)),
    
    AIC = AIC(model),
    
    BIC = BIC(model),
    
    Lambda = model$lambda,
    
    RMSE_log = sqrt(mean(residuals(model)^2)),
    
    MAE_log = mean(abs(residuals(model)))
  )
}) %>%
  left_join(exposure_windows %>%
              select(Model, Period), by = "Model") %>%
  mutate(Delta_AIC = AIC - min(AIC),
         Delta_BIC = BIC - min(BIC)) %>%
  arrange(AIC) %>%
  select(Model, Period, everything())

write_csv(spatial_temporal_comparison,
          "results/spatial_temporal_model_comparison.csv")

set.seed(123)

spatial_temporal_moran <- imap_dfr(spatial_temporal_models, function(model, model_name) {
  moran_result <- moran.mc(
    residuals(model),
    listw = queen_weights,
    nsim = 9999,
    zero.policy = TRUE,
    alternative = "two.sided"
  )
  
  tibble(
    Model = model_name,
    Moran_I = as.numeric(moran_result$statistic),
    P_value = moran_result$p.value
  )
}) %>%
  mutate(Adjusted_P = p.adjust(P_value, method = "BH"))

spatial_temporal_comparison <-
  spatial_temporal_comparison %>%
  left_join(spatial_temporal_moran, by = "Model")

write_csv(spatial_temporal_comparison,
          "results/spatial_temporal_model_comparison.csv")

p_temporal_aic <- spatial_temporal_comparison %>%
  ggplot(aes(
    x = Delta_AIC,
    y = fct_reorder(Period, -Delta_AIC),
    fill = Model == "ST5"
  )) +
  geom_col(width = 0.7) +
  geom_text(aes(label = round(Delta_AIC, 1)), hjust = -0.2, size = 4) +
  scale_fill_manual(values = c("TRUE" = "#315F85", "FALSE" = "grey65"),
                    guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(
    title = "Comparison of Historical Climate Exposure Windows",
    subtitle = "Spatial error regression models",
    x = expression(Delta * AIC),
    y = NULL,
    caption = "All models fitted using the same 3,104 counties."
  ) +
  theme_minimal(base_size = 13) +
  theme(plot.title = element_text(face = "bold"))

p_temporal_aic

ggsave(
  "figures/spatial_temporal_aic.png",
  p_temporal_aic,
  width = 10,
  height = 6,
  dpi = 300,
  bg = "white"
)

p_temporal_moran <- spatial_temporal_comparison %>%
  ggplot(aes(x = Moran_I, y = fct_reorder(Period, Moran_I))) +
  geom_vline(xintercept = 0,
             linetype = "dashed",
             color = "grey50") +
  geom_point(size = 4, color = "#315F85") +
  labs(
    title = "Residual Spatial Autocorrelation",
    subtitle = "Comparison across climate exposure windows",
    x = "Residual Moran's I",
    y = NULL
  ) +
  theme_minimal(base_size = 13) +
  theme(plot.title = element_text(face = "bold"))

p_temporal_moran

ggsave(
  "figures/spatial_temporal_residual_moran.png",
  p_temporal_moran,
  width = 10,
  height = 6,
  dpi = 300,
  bg = "white"
)

spatial_antecedent_data <- spatial_temporal_data %>%
  mutate(
    recent_temp_c =
      recent_temp - mean(recent_temp),
    
    recent_precip_c =
      (recent_precip - mean(recent_precip)) / 100,
    
    diff1_temp = recent_temp - prior1_temp,
    diff3_temp = recent_temp - prior3_temp,
    diff5_temp = recent_temp - prior5_temp,
    diff10_temp = recent_temp - prior10_temp,
    diff30_temp = recent_temp - historical_temp,
    
    diff1_precip =
      (recent_precip - prior1_precip) / 100,
    
    diff3_precip =
      (recent_precip - prior3_precip) / 100,
    
    diff5_precip =
      (recent_precip - prior5_precip) / 100,
    
    diff10_precip =
      (recent_precip - prior10_precip) / 100,
    
    diff30_precip =
      (recent_precip - historical_precip) / 100
  ) %>%
  mutate(across(starts_with("diff"), ~ .x - mean(.x), .names = "{.col}_c"))


antecedent_base_formula <- log_incidence ~
  recent_temp_c +
  I(recent_temp_c^2) +
  recent_precip_c +
  I(recent_precip_c^2)

spatial_antecedent_formulas <- list(
  SA0 = antecedent_base_formula,
  
  SA1 = update(antecedent_base_formula, . ~ . +
                 diff1_temp_c +
                 diff1_precip_c),
  
  SA3 = update(antecedent_base_formula, . ~ . +
                 diff3_temp_c +
                 diff3_precip_c),
  
  SA5 = update(antecedent_base_formula, . ~ . +
                 diff5_temp_c +
                 diff5_precip_c),
  
  SA10 = update(antecedent_base_formula, . ~ . +
                  diff10_temp_c +
                  diff10_precip_c),
  
  SA30 = update(antecedent_base_formula, . ~ . +
                  diff30_temp_c +
                  diff30_precip_c)
)

spatial_antecedent_formulas

library(car)

spatial_antecedent_vif <- imap_dfr(spatial_antecedent_formulas, function(model_formula, model_name) {
  ols_model <- lm(model_formula, data = spatial_antecedent_data, na.action = na.fail)
  
  vif_values <- car::vif(ols_model)
  
  tibble(
    Model = model_name,
    Predictor = names(vif_values),
    VIF = as.numeric(vif_values)
  )
})

spatial_antecedent_vif_summary <-
  spatial_antecedent_vif %>%
  group_by(Model) %>%
  summarise(
    Max_VIF = max(VIF),
    Mean_VIF = mean(VIF),
    N_above_5 = sum(VIF > 5),
    N_above_10 = sum(VIF > 10),
    .groups = "drop"
  )

write_csv(spatial_antecedent_vif,
          "results/spatial_antecedent_vif.csv")

spatial_antecedent_models <- list()

for (model_name in names(spatial_antecedent_formulas)) {
  message("Fitting ", model_name)
  
  spatial_antecedent_models[[model_name]] <-
    errorsarlm(
      formula =
        spatial_antecedent_formulas[[model_name]],
      
      data = spatial_antecedent_data,
      
      listw = queen_weights,
      
      method = "Matrix",
      
      zero.policy = TRUE,
      
      na.action = na.fail
    )
}

names(spatial_antecedent_models)

saveRDS(spatial_antecedent_models,
        "results/spatial_antecedent_models.rds")

saveRDS(spatial_antecedent_data,
        "processed_data/spatial_antecedent_data.rds")

saveRDS(spatial_antecedent_formulas,
        "results/spatial_antecedent_formulas.rds")

spatial_antecedent_comparison <- imap_dfr(spatial_antecedent_models, function(model, model_name) {
  tibble(
    Model = model_name,
    N = length(residuals(model)),
    AIC = AIC(model),
    BIC = BIC(model),
    Lambda = model$lambda,
    RMSE_log = sqrt(mean(residuals(model)^2)),
    MAE_log = mean(abs(residuals(model)))
  )
}) %>%
  mutate(
    Delta_AIC = AIC - min(AIC),
    Delta_BIC = BIC - min(BIC),
    
    AIC_improvement_vs_base =
      AIC[Model == "SA0"] - AIC
  ) %>%
  arrange(AIC)

print(spatial_antecedent_comparison,
      n = Inf,
      width = Inf)

write_csv(
  spatial_antecedent_comparison,
  "results/spatial_antecedent_model_comparison.csv"
)

base_model <- spatial_antecedent_models[["SA0"]]

spatial_antecedent_joint_tests <- imap_dfr(
  spatial_antecedent_models[names(spatial_antecedent_models) != "SA0"],
  function(model, model_name) {
    ll_base <- logLik(base_model)
    ll_full <- logLik(model)
    LR <- 2 * (as.numeric(ll_full) - as.numeric(ll_base))
    df <- attr(ll_full, "df") - attr(ll_base, "df")
    tibble(Model = model_name, LR_statistic = LR, DF = df,
           P_value = pchisq(LR, df = df, lower.tail = FALSE),
           AIC_improvement = AIC(base_model) - AIC(model),
           BIC_improvement = BIC(base_model) - BIC(model))
  }) %>%
  mutate(Adjusted_P = p.adjust(P_value, method = "BH"),
         Significant = Adjusted_P < 0.05) %>% arrange(Adjusted_P)

write_csv(spatial_antecedent_joint_tests,
          "results/spatial_antecedent_joint_tests.csv")

spatial_antecedent_coefficients <- imap_dfr(spatial_antecedent_models, function(model, model_name) {
  coef_table <- summary(model)$Coef
  
  tibble(
    Model = model_name,
    
    Predictor = rownames(coef_table),
    
    Estimate = coef_table[, 1],
    
    SE = coef_table[, 2],
    
    Z_value = coef_table[, 3],
    
    P_value = coef_table[, 4]
  )
}) %>%
  mutate(Lower_CI = Estimate - 1.96 * SE, Upper_CI = Estimate + 1.96 * SE)

print(spatial_antecedent_coefficients,
      n = Inf,
      width = Inf)

write_csv(spatial_antecedent_coefficients,
          "results/spatial_antecedent_coefficients.csv")

antecedent_effects <- spatial_antecedent_coefficients %>%
  filter(str_detect(Predictor, "^diff")) %>%
  mutate(
    Adjusted_P = p.adjust(P_value, method = "BH"),
    Significant = Adjusted_P < 0.05,
    Climate_variable = case_when(
      str_detect(Predictor, "temp") ~ "Temperature",
      str_detect(Predictor, "precip") ~ "Precipitation"
    )
  )

print(antecedent_effects, n = Inf, width = Inf)

write_csv(antecedent_effects,
          "results/spatial_antecedent_effects.csv")

spatial_antecedent_effect_sizes <- antecedent_effects %>%
  mutate(
    Multiplicative_effect = exp(Estimate),
    
    Percent_change =
      100 * (exp(Estimate) - 1),
    
    Lower_percent =
      100 * (exp(Lower_CI) - 1),
    
    Upper_percent =
      100 * (exp(Upper_CI) - 1),
    
    Unit = case_when(
      Climate_variable == "Temperature" ~
        "Per 1 degree C",
      
      Climate_variable == "Precipitation" ~
        "Per 100 mm"
    )
  )

spatial_antecedent_effect_sizes %>%
  select(
    Model,
    Climate_variable,
    Estimate,
    Percent_change,
    Lower_percent,
    Upper_percent,
    Adjusted_P,
    Significant,
    Unit
  ) %>%
  print(n = Inf, width = Inf)

write_csv(spatial_antecedent_effect_sizes,
          "results/spatial_antecedent_effect_sizes.csv")

set.seed(123)

spatial_antecedent_moran <- imap_dfr(spatial_antecedent_models, function(model, model_name) {
  moran_result <- moran.mc(
    residuals(model),
    
    listw = queen_weights,
    
    nsim = 9999,
    
    zero.policy = TRUE,
    
    alternative = "two.sided"
  )
  
  tibble(
    Model = model_name,
    
    Moran_I =
      as.numeric(moran_result$statistic),
    
    P_value = moran_result$p.value
  )
}) %>%
  mutate(Adjusted_P = p.adjust(P_value, method = "BH"))

print(spatial_antecedent_moran, n = Inf, width = Inf)

write_csv(spatial_antecedent_moran,
          "results/spatial_antecedent_moran.csv")

spatial_antecedent_climate_fit <- imap_dfr(spatial_antecedent_models, function(model, model_name) {
  model_formula <-
    spatial_antecedent_formulas[[model_name]]
  X <- model.matrix(model_formula, data = spatial_antecedent_data)
  beta <- model$coefficients
  X <- X[, names(beta), drop = FALSE]
  predicted <- as.numeric(X %*% beta)
  
  observed <- spatial_antecedent_data$log_incidence
  
  tibble(
    Model = model_name,
    
    Climate_RMSE_log =
      sqrt(mean((
        observed - predicted
      )^2)),
    
    Climate_MAE_log =
      mean(abs(observed - predicted)),
    
    Climate_R2_log =
      1 - sum((observed - predicted)^2) /
      sum((observed - mean(observed))^2)
  )
})

print(spatial_antecedent_climate_fit,
      n = Inf,
      width = Inf)

write_csv(spatial_antecedent_climate_fit,
          "results/spatial_antecedent_climate_fit.csv")

spatial_antecedent_final_comparison <-
  spatial_antecedent_comparison %>%
  left_join(
    spatial_antecedent_moran %>%
      rename(Moran_P = P_value, Moran_Adjusted_P = Adjusted_P),
    by = "Model"
  ) %>%
  left_join(spatial_antecedent_climate_fit, by = "Model") %>%
  left_join(
    spatial_antecedent_joint_tests %>%
      select(Model, LR_statistic, DF, P_value, Adjusted_P, Significant),
    by = "Model"
  ) %>%
  arrange(AIC)

print(spatial_antecedent_final_comparison,
      n = Inf,
      width = Inf)

write_csv(
  spatial_antecedent_final_comparison,
  "results/spatial_antecedent_final_comparison.csv"
)

p_antecedent_improvement <-
  spatial_antecedent_joint_tests %>%
  ggplot(aes(
    x = AIC_improvement,
    y = fct_reorder(Model, AIC_improvement),
    fill = Significant
  )) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_col(width = 0.7) +
  geom_text(aes(label = round(AIC_improvement, 1)), hjust = -0.2, size = 4) +
  scale_fill_manual(
    values = c("TRUE" = "#315F85", "FALSE" = "grey65"),
    labels = c("TRUE" = "Significant", "FALSE" = "Not significant")
  ) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  labs(
    title = "Additional Explanatory Value of Antecedent Climate",
    subtitle = "Spatial error models relative to contemporary climate alone",
    x = "Reduction in AIC",
    y = NULL,
    fill = "Joint likelihood ratio test",
    caption = "P-values adjusted using the Benjamini-Hochberg method."
  ) +
  theme_minimal(base_size = 13) +
  theme(plot.title = element_text(face = "bold"),
        legend.position = "bottom")

p_antecedent_improvement

ggsave(
  "figures/spatial_antecedent_aic_improvement.png",
  p_antecedent_improvement,
  width = 10,
  height = 6,
  dpi = 300,
  bg = "white"
)

library(dplyr)
p_spatial_antecedent_effects <-
  spatial_antecedent_effect_sizes %>%
  mutate(
    Period = dplyr::recode(
      Model,
      "SA1" = "Prior 1 year",
      "SA3" = "Prior 3 years",
      "SA5" = "Prior 5 years",
      "SA10" = "Prior 10 years",
      "SA30" = "Historical baseline"
    ),
    
    Period = factor(Period, levels = rev(
      c(
        "Prior 1 year",
        "Prior 3 years",
        "Prior 5 years",
        "Prior 10 years",
        "Historical baseline"
      )
    )),
    
    Climate_variable = dplyr::recode(
      Climate_variable,
      "Temperature" = "Temperature (per 1°C)",
      "Precipitation" = "Precipitation (per 100 mm)"
    )
  ) %>%
  ggplot(aes(x = Percent_change, y = Period, color = Significant)) +
  geom_vline(xintercept = 0,
             linetype = "dashed",
             color = "grey50") +
  geom_errorbar(
    aes(xmin = Lower_percent, xmax = Upper_percent),
    orientation = "y",
    width = 0.2
  ) +
  geom_point(size = 3.5) +
  facet_wrap(~ Climate_variable, scales = "free_x") +
  scale_color_manual(values = c("TRUE" = "#315F85", "FALSE" = "grey60")) +
  labs(
    title = "Spatially Adjusted Antecedent Climate Associations",
    subtitle = "Controlling for contemporary temperature and precipitation",
    x = "Estimated percentage change in geometric scale of incidence + 1",
    y = NULL,
    color = "BH-adjusted significance",
    caption = "Error bars represent pointwise 95% confidence intervals."
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold"),
    strip.text = element_text(face = "bold"),
    legend.position = "bottom"
  )

p_spatial_antecedent_effects

ggsave(
  "figures/spatial_antecedent_effect_sizes.png",
  p_spatial_antecedent_effects,
  width = 12,
  height = 6,
  dpi = 300,
  bg = "white"
)

saveRDS(spatial_temporal_models,
        "results/spatial_temporal_models.rds")

saveRDS(spatial_antecedent_models,
        "results/spatial_antecedent_models.rds")

saveRDS(spatial_antecedent_formulas,
        "results/spatial_antecedent_formulas.rds")

saveRDS(spatial_temporal_data,
        "processed_data/spatial_temporal_data.rds")

saveRDS(spatial_antecedent_data,
        "processed_data/spatial_antecedent_data.rds")

saveRDS(spatial_antecedent_models[["SA3"]],
        "results/spatial_antecedent_best_model.rds")

saveRDS(
  spatial_antecedent_final_comparison,
  "results/spatial_antecedent_final_comparison.rds"
)

antecedent_difference_summary <-
  spatial_antecedent_data %>%
  select(matches("^diff(1|3|5|10|30)_(temp|precip)$")) %>%
  pivot_longer(everything(), names_to = "Predictor", values_to = "Value") %>%
  group_by(Predictor) %>%
  summarise(
    Mean = mean(Value),
    SD = sd(Value),
    Minimum = min(Value),
    Q05 = quantile(Value, 0.05),
    Median = median(Value),
    Q95 = quantile(Value, 0.95),
    Maximum = max(Value),
    .groups = "drop"
  )

print(antecedent_difference_summary,
      n = Inf,
      width = Inf)

write_csv(
  antecedent_difference_summary,
  "results/spatial_antecedent_difference_summary.csv"
)

spatial_antecedent_effect_sizes_scaled <-
  spatial_antecedent_effect_sizes %>%
  mutate(
    Scale_factor = if_else(Climate_variable == "Temperature", 0.1, 1),
    
    Scaled_estimate = Estimate * Scale_factor,
    
    Multiplicative_effect = exp(Scaled_estimate),
    
    Percent_change =
      100 * (exp(Scaled_estimate) - 1),
    
    Lower_percent =
      100 * (exp(Lower_CI * Scale_factor) - 1),
    
    Upper_percent =
      100 * (exp(Upper_CI * Scale_factor) - 1),
    
    Unit = case_when(
      Climate_variable == "Temperature" ~ "Per 0.1°C",
      Climate_variable == "Precipitation" ~ "Per 100 mm"
    )
  )

spatial_antecedent_effect_sizes_scaled %>%
  select(
    Model,
    Climate_variable,
    Percent_change,
    Lower_percent,
    Upper_percent,
    Adjusted_P,
    Significant,
    Unit
  ) %>%
  print(n = Inf, width = Inf)

write_csv(
  spatial_antecedent_effect_sizes_scaled,
  "results/spatial_antecedent_effect_sizes_scaled.csv"
)

p_spatial_antecedent_effects_scaled <-
  spatial_antecedent_effect_sizes_scaled %>%
  mutate(
    Period = dplyr::recode(
      Model,
      "SA1" = "Prior 1 year",
      "SA3" = "Prior 3 years",
      "SA5" = "Prior 5 years",
      "SA10" = "Prior 10 years",
      "SA30" = "Historical baseline"
    ),
    
    Period = factor(Period, levels = rev(
      c(
        "Prior 1 year",
        "Prior 3 years",
        "Prior 5 years",
        "Prior 10 years",
        "Historical baseline"
      )
    )),
    
    Climate_variable = dplyr::recode(
      Climate_variable,
      "Temperature" = "Temperature (per 0.1°C)",
      "Precipitation" = "Precipitation (per 100 mm)"
    )
  ) %>%
  ggplot(aes(x = Percent_change, y = Period, color = Significant)) +
  geom_vline(xintercept = 0,
             linetype = "dashed",
             color = "grey50") +
  geom_errorbar(
    aes(xmin = Lower_percent, xmax = Upper_percent),
    orientation = "y",
    width = 0.2
  ) +
  geom_point(size = 3.5) +
  facet_wrap(~ Climate_variable, scales = "free_x") +
  scale_color_manual(
    values = c("TRUE" = "#315F85", "FALSE" = "grey60"),
    breaks = c("TRUE", "FALSE"),
    labels = c("Significant", "Not significant")
  ) +
  labs(
    title = "Spatially Adjusted Antecedent Climate Associations",
    subtitle = "Climate differences: contemporary minus antecedent conditions",
    x = "Estimated percentage change in geometric mean of incidence + 1",
    y = NULL,
    color = "BH-adjusted significance",
    caption = paste(
      "Models control for contemporary temperature and precipitation.",
      "\nError bars represent unadjusted pointwise 95% confidence intervals."
    )
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold"),
    strip.text = element_text(face = "bold"),
    legend.position = "bottom"
  )

p_spatial_antecedent_effects_scaled

ggsave(
  "figures/spatial_antecedent_effect_sizes_scaled.png",
  p_spatial_antecedent_effects_scaled,
  width = 12,
  height = 6,
  dpi = 300,
  bg = "white"
)

# Objects already loaded in the environment from previous code
# Originally the same file, separated for book keeping purposes

climate_annual %>%
  group_by(year) %>%
  summarise(n_counties = n_distinct(county_code), .groups = "drop")

climate_prior1 <- climate_annual %>%
  filter(year == 2006) %>%
  group_by(county_code) %>%
  summarise(
    prior1_temp = mean(annual_temp),
    prior1_precip = mean(annual_precip),
    .groups = "drop"
  )

climate_prior5 <- climate_annual %>%
  filter(between(year, 2002, 2006)) %>%
  group_by(county_code) %>%
  summarise(
    n_years = n_distinct(year),
    prior5_temp = mean(annual_temp),
    prior5_precip = mean(annual_precip),
    .groups = "drop"
  ) %>%
  filter(n_years == 5) %>%
  dplyr::select(-n_years)

climate_prior10 <- climate_annual %>%
  filter(between(year, 1997, 2006)) %>%
  group_by(county_code) %>%
  summarise(
    n_years = n_distinct(year),
    prior10_temp = mean(annual_temp),
    prior10_precip = mean(annual_precip),
    .groups = "drop"
  ) %>%
  filter(n_years == 10) %>%
  dplyr::select(-n_years)

climate_lagged <- climate_prior1 %>%
  inner_join(climate_prior5, by = "county_code", relationship = "one-to-one") %>%
  inner_join(climate_prior10, by = "county_code", relationship = "one-to-one")

lag_correlations <- climate_lagged %>%
  dplyr::select(-county_code) %>%
  cor(use = "complete.obs")

round(lag_correlations, 3)

library(tidyverse)
library(glm2)
library(broom)

temporal_data <- final_data %>%
  dplyr::select(-any_of(
    c(
      "prior1_temp",
      "prior1_precip",
      "prior5_temp",
      "prior5_precip",
      "prior10_temp",
      "prior10_precip"
    )
  )) %>%
  left_join(climate_lagged, by = "county_code", relationship = "many-to-one")

colSums(is.na(
  temporal_data %>%
    dplyr::select(
      prior1_temp,
      prior1_precip,
      prior5_temp,
      prior5_precip,
      prior10_temp,
      prior10_precip
    )
))

temporal_correlations <- temporal_data %>%
  dplyr::select(
    incidence,
    historical_temp,
    historical_precip,
    prior10_temp,
    prior10_precip,
    prior5_temp,
    prior5_precip,
    prior1_temp,
    prior1_precip,
    recent_temp,
    recent_precip
  ) %>%
  cor(use = "complete.obs")

round(temporal_correlations, 3)

temporal_correlation_summary <- tibble(
  Period = c(
    "Historical (1971-2000)",
    "Prior 10 years",
    "Prior 5 years",
    "Prior 1 year",
    "Contemporary (2007-2016)"
  ),
  Temperature = c(
    cor(temporal_data$incidence, temporal_data$historical_temp),
    cor(temporal_data$incidence, temporal_data$prior10_temp),
    cor(temporal_data$incidence, temporal_data$prior5_temp),
    cor(temporal_data$incidence, temporal_data$prior1_temp),
    cor(temporal_data$incidence, temporal_data$recent_temp)
  ),
  Precipitation = c(
    cor(temporal_data$incidence, temporal_data$historical_precip),
    cor(temporal_data$incidence, temporal_data$prior10_precip),
    cor(temporal_data$incidence, temporal_data$prior5_precip),
    cor(temporal_data$incidence, temporal_data$prior1_precip),
    cor(temporal_data$incidence, temporal_data$recent_precip)
  )
)

temporal_correlation_summary

p_temporal_cor <- temporal_correlation_summary %>%
  pivot_longer(
    cols = c(Temperature, Precipitation),
    names_to = "Predictor",
    values_to = "Correlation"
  ) %>%
  mutate(Period = factor(Period, levels = temporal_correlation_summary$Period)) %>%
  ggplot(aes(
    x = Period,
    y = Correlation,
    color = Predictor,
    group = Predictor
  )) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  scale_color_manual(values = c(
    "Temperature" = "firebrick",
    "Precipitation" = "steelblue"
  )) +
  labs(
    title = "Climate Exposure Windows and Histoplasmosis",
    subtitle = "County-level Pearson correlations",
    x = "Climate exposure period",
    y = "Correlation with incidence",
    color = "Climate variable"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

p_temporal_cor

ggsave(
  "figures/temporal_correlations.png",
  p_temporal_cor,
  width = 9,
  height = 6,
  dpi = 300
)

library(tidyverse)
library(glm2)
library(broom)

temporal_windows <- tibble(
  Model = c("T0", "T1", "T2", "T3", "T4"),
  Period = c(
    "Historical (1971-2000)",
    "Prior 10 years (1997-2006)",
    "Prior 5 years (2002-2006)",
    "Prior 1 year (2006)",
    "Contemporary (2007-2016)"
  ),
  Temperature = c(
    "historical_temp",
    "prior10_temp",
    "prior5_temp",
    "prior1_temp",
    "recent_temp"
  ),
  Precipitation = c(
    "historical_precip",
    "prior10_precip",
    "prior5_precip",
    "prior1_precip",
    "recent_precip"
  )
)

temporal_windows
fit_temporal_model <- function(data, temp_variable, precip_variable) {
  model_data <- data %>%
    mutate(
      exposure_temp = .data[[temp_variable]],
      exposure_precip = .data[[precip_variable]],
      exposure_temp_c =
        exposure_temp - mean(exposure_temp),
      exposure_precip_c =
        (exposure_precip - mean(exposure_precip)) / 100,
      recorded_positive =
        as.integer(incidence > 0)
    )
  logistic_model <- glm(
    recorded_positive ~
      exposure_temp_c + I(exposure_temp_c^2) +
      exposure_precip_c + I(exposure_precip_c^2),
    family = binomial(link = "logit"),
    data = model_data
  )
  gamma_model <- glm2::glm2(
    incidence ~
      exposure_temp_c + I(exposure_temp_c^2) +
      exposure_precip_c + I(exposure_precip_c^2),
    family = Gamma(link = "log"),
    data = model_data %>%
      filter(incidence > 0),
    control = glm.control(maxit = 500, epsilon = 1e-8)
  )
  if (!logistic_model$converged ||
      !gamma_model$converged) {
    stop("One or both models failed to converge.")
  }
  model_data <- model_data %>%
    mutate(
      probability_positive = predict(logistic_model, newdata = model_data, type = "response"),
      predicted_positive = predict(gamma_model, newdata = model_data, type = "response"),
      predicted_incidence =
        probability_positive * predicted_positive,
      residual =
        incidence - predicted_incidence
    )
  list(logistic = logistic_model,
       gamma = gamma_model,
       predictions = model_data)
}
temporal_models <- purrr::pmap(list(
  temporal_windows$Temperature,
  temporal_windows$Precipitation
), function(temp, precip) {
  fit_temporal_model(
    data = temporal_data,
    temp_variable = temp,
    precip_variable = precip
  )
})

names(temporal_models) <- temporal_windows$Model
names(temporal_models)

temporal_convergence <- imap_dfr(temporal_models, function(model, model_name) {
  tibble(
    Model = model_name,
    Logistic_converged =
      model$logistic$converged,
    Logistic_iterations =
      model$logistic$iter,
    Gamma_converged =
      model$gamma$converged,
    Gamma_iterations =
      model$gamma$iter,
    Gamma_boundary =
      model$gamma$boundary,
    Nonfinite_predictions =
      sum(!is.finite(
        model$predictions$predicted_incidence
      ))
  )
})

temporal_convergence
temporal_model_comparison <- imap_dfr(temporal_models, function(model, model_name) {
  pred <- model$predictions
  tibble(
    Model = model_name,
    N = nrow(pred),
    Logistic_AIC = AIC(model$logistic),
    Gamma_AIC = AIC(model$gamma),
    Combined_AIC =
      AIC(model$logistic) +
      AIC(model$gamma),
    RMSE = sqrt(mean(
      (pred$incidence -
         pred$predicted_incidence)^2
    )),
    MAE = mean(abs(
      pred$incidence -
        pred$predicted_incidence
    )),
    R2 = 1 -
      sum((
        pred$incidence -
          pred$predicted_incidence
      )^2) /
      sum((pred$incidence -
             mean(pred$incidence))^2)
  )
}) %>%
  left_join(temporal_windows %>%
              dplyr::select(Model, Period), by = "Model") %>%
  relocate(Period, .after = Model) %>%
  arrange(RMSE)
temporal_model_comparison %>%
  mutate(across(where(is.numeric), ~ round(.x, 3)))
temporal_full_comparison <- bind_rows(
  temporal_model_comparison %>%
    dplyr::select(Model, Period, RMSE, MAE, R2),
  two_part_metrics %>%
    mutate(Model = "Full", Period = "Contemporary + historical change") %>%
    dplyr::select(Model, Period, RMSE, MAE, R2)
) %>%
  arrange(RMSE)

temporal_full_comparison

p_temporal_rmse <- temporal_model_comparison %>%
  mutate(Period = factor(Period, levels = temporal_windows$Period)) %>%
  ggplot(aes(x = Period, y = RMSE)) +
  geom_col(fill = "steelblue", width = 0.7) +
  geom_text(aes(label = round(RMSE, 1)), vjust = -0.5, size = 4) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(
    title = "Comparison of Climate Exposure Windows",
    subtitle = "Two-part logistic-Gamma regression",
    x = "Climate exposure period",
    y = "Training RMSE"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

p_temporal_rmse

ggsave(
  "figures/temporal_model_rmse.png",
  p_temporal_rmse,
  width = 9,
  height = 6,
  dpi = 300
)

temporal_predictions <- imap_dfr(temporal_models, function(model, model_name) {
  model$predictions %>%
    transmute(fips,
              state,
              county,
              incidence,
              predicted_incidence,
              residual,
              Model = model_name)
}) %>%
  left_join(temporal_windows %>%
              dplyr::select(Model, Period), by = "Model") %>%
  mutate(Period = factor(Period, levels = temporal_windows$Period))
p_temporal_predictions <- ggplot(temporal_predictions,
                                 aes(x = incidence, y = predicted_incidence)) +
  geom_point(color = "steelblue",
             alpha = 0.2,
             size = 0.8) +
  geom_abline(
    slope = 1,
    intercept = 0,
    color = "red",
    linetype = "dashed"
  ) +
  facet_wrap( ~ Period, ncol = 2) +
  labs(
    title = "Observed vs. Predicted Incidence",
    subtitle = "Comparison of climate exposure windows",
    x = "Observed incidence",
    y = "Predicted incidence"
  ) +
  theme_minimal()

p_temporal_predictions

ggsave(
  "figures/temporal_predictions.png",
  p_temporal_predictions,
  width = 10,
  height = 10,
  dpi = 300
)

write_csv(temporal_model_comparison,
          "results/temporal_model_comparison.csv")

write_csv(temporal_correlation_summary,
          "results/temporal_correlations.csv")

write_csv(temporal_predictions,
          "processed_data/temporal_predictions.csv")

saveRDS(temporal_models, "results/temporal_models.rds")

temporal_data <- temporal_data %>%
  mutate(
    prior1_temp_diff =
      prior1_temp - recent_temp,
    prior5_temp_diff =
      prior5_temp - recent_temp,
    prior10_temp_diff =
      prior10_temp - recent_temp,
    prior1_precip_diff =
      (prior1_precip - recent_precip) / 100,
    prior5_precip_diff =
      (prior5_precip - recent_precip) / 100,
    prior10_precip_diff =
      (prior10_precip - recent_precip) / 100
  )
temporal_data %>%
  dplyr::select(
    prior1_temp_diff,
    prior5_temp_diff,
    prior10_temp_diff,
    prior1_precip_diff,
    prior5_precip_diff,
    prior10_precip_diff
  ) %>%
  summary()
deviation_correlations <- temporal_data %>%
  dplyr::select(
    recent_temp,
    recent_precip,
    prior1_temp_diff,
    prior5_temp_diff,
    prior10_temp_diff,
    prior1_precip_diff,
    prior5_precip_diff,
    prior10_precip_diff
  ) %>%
  cor(use = "complete.obs")

round(deviation_correlations, 3)

fit_antecedent_model <- function(data, temp_diff, precip_diff) {
  model_data <- data %>%
    mutate(
      temp_c =
        recent_temp - mean(recent_temp),
      precip_c =
        (recent_precip - mean(recent_precip)) / 100,
      antecedent_temp =
        .data[[temp_diff]],
      antecedent_precip =
        .data[[precip_diff]],
      recorded_positive =
        as.integer(incidence > 0)
    )
  logistic_model <- glm(
    recorded_positive ~
      temp_c + I(temp_c^2) +
      precip_c + I(precip_c^2) +
      antecedent_temp +
      antecedent_precip,
    family = binomial(link = "logit"),
    data = model_data
  )
  gamma_model <- glm2::glm2(
    incidence ~
      temp_c + I(temp_c^2) +
      precip_c + I(precip_c^2) +
      antecedent_temp +
      antecedent_precip,
    family = Gamma(link = "log"),
    data = model_data %>%
      filter(incidence > 0),
    control = glm.control(maxit = 500, epsilon = 1e-8)
  )
  if (!logistic_model$converged ||
      !gamma_model$converged) {
    stop("Model failed to converge.")
  }
  model_data <- model_data %>%
    mutate(
      probability_positive = predict(logistic_model, newdata = model_data, type = "response"),
      predicted_positive = predict(gamma_model, newdata = model_data, type = "response"),
      predicted_incidence =
        probability_positive *
        predicted_positive,
      residual =
        incidence - predicted_incidence
    )
  stopifnot(all(is.finite(model_data$predicted_incidence)))
  list(logistic = logistic_model,
       gamma = gamma_model,
       predictions = model_data)
}
antecedent_models <- list(
  A1 = fit_antecedent_model(temporal_data, "prior1_temp_diff", "prior1_precip_diff"),
  A5 = fit_antecedent_model(temporal_data, "prior5_temp_diff", "prior5_precip_diff"),
  A10 = fit_antecedent_model(temporal_data, "prior10_temp_diff", "prior10_precip_diff")
)

antecedent_comparison <- imap_dfr(antecedent_models, function(model, model_name) {
  pred <- model$predictions
  tibble(
    Model = model_name,
    N = nrow(pred),
    Logistic_converged =
      model$logistic$converged,
    Gamma_converged =
      model$gamma$converged,
    Combined_AIC =
      AIC(model$logistic) +
      AIC(model$gamma),
    RMSE = sqrt(mean(
      (pred$incidence -
         pred$predicted_incidence)^2
    )),
    MAE = mean(abs(
      pred$incidence -
        pred$predicted_incidence
    )),
    R2 = 1 -
      sum((
        pred$incidence -
          pred$predicted_incidence
      )^2) /
      sum((pred$incidence -
             mean(pred$incidence))^2)
  )
})

antecedent_comparison
antecedent_full_comparison <- bind_rows(
  temporal_model_comparison %>%
    filter(Model == "T4") %>%
    dplyr::select(Model, Combined_AIC, RMSE, MAE, R2),
  antecedent_comparison %>%
    dplyr::select(Model, Combined_AIC, RMSE, MAE, R2),
  two_part_metrics %>%
    mutate(
      Model = "Full",
      Combined_AIC =
        AIC(logistic_final) +
        AIC(gamma_mod4)
    ) %>%
    dplyr::select(Model, Combined_AIC, RMSE, MAE, R2)
) %>%
  arrange(RMSE)

antecedent_full_comparison

antecedent_coefficients <- imap_dfr(antecedent_models, function(model, model_name) {
  bind_rows(
    broom::tidy(model$logistic, conf.int = TRUE) %>%
      mutate(Component = "Logistic"),
    broom::tidy(model$gamma, conf.int = TRUE) %>%
      mutate(Component = "Gamma")
  ) %>%
    filter(term %in% c("antecedent_temp", "antecedent_precip")) %>%
    mutate(Model = model_name)
})

antecedent_coefficients %>%
  dplyr::select(Model,
                Component,
                term,
                estimate,
                std.error,
                p.value,
                conf.low,
                conf.high) %>%
  print(n = Inf)

write_csv(antecedent_full_comparison,
          "results/antecedent_model_comparison.csv")

write_csv(antecedent_coefficients,
          "results/antecedent_coefficients.csv")

saveRDS(antecedent_models, "results/antecedent_models.rds")

antecedent_coefficients <- imap_dfr(antecedent_models, function(model, model_name) {
  logistic_coef <- broom::tidy(model$logistic, conf.int = FALSE) %>%
    mutate(
      Component = "Logistic",
      critical_value = qnorm(0.975),
      conf.low =
        estimate - critical_value * std.error,
      conf.high =
        estimate + critical_value * std.error
    )
  gamma_coef <- broom::tidy(model$gamma, conf.int = FALSE) %>%
    mutate(
      Component = "Gamma",
      critical_value = qt(0.975, df = df.residual(model$gamma)),
      conf.low =
        estimate - critical_value * std.error,
      conf.high =
        estimate + critical_value * std.error
    )
  bind_rows(logistic_coef, gamma_coef) %>%
    filter(term %in% c("antecedent_temp", "antecedent_precip")) %>%
    mutate(Model = model_name)
})

antecedent_coefficients %>%
  dplyr::select(Model,
                Component,
                term,
                estimate,
                std.error,
                p.value,
                conf.low,
                conf.high) %>%
  print(n = Inf)

antecedent_effects <- antecedent_coefficients %>%
  mutate(
    Unit_change = case_when(term == "antecedent_temp" ~ 0.1, term == "antecedent_precip" ~ 1),
    Effect = exp(estimate * Unit_change),
    Effect_lower = exp(conf.low * Unit_change),
    Effect_upper = exp(conf.high * Unit_change),
    Percent_change = (Effect - 1) * 100,
    Effect_type = case_when(
      Component == "Logistic" ~ "Odds ratio",
      Component == "Gamma" ~ "Incidence ratio"
    )
  )
antecedent_effects %>%
  dplyr::select(
    Model,
    Component,
    term,
    Effect_type,
    Effect,
    Effect_lower,
    Effect_upper,
    Percent_change,
    p.value
  ) %>%
  print(n = Inf)
install.packages("car")
library(car)
antecedent_vif <- imap_dfr(antecedent_models, function(model, model_name) {
  bind_rows(
    enframe(
      car::vif(model$logistic),
      name = "Predictor",
      value = "VIF"
    ) %>%
      mutate(Component = "Logistic"),
    enframe(car::vif(model$gamma), name = "Predictor", value = "VIF") %>%
      mutate(Component = "Gamma")
  ) %>%
    mutate(Model = model_name)
})

antecedent_vif %>%
  arrange(desc(VIF)) %>%
  print(n = Inf)
p_antecedent <- antecedent_full_comparison %>%
  mutate(Model = factor(
    Model,
    levels = c("T4", "A1", "A5", "A10", "Full"),
    labels = c(
      "Contemporary only",
      "Contemporary + prior 1 year",
      "Contemporary + prior 5 years",
      "Contemporary + prior 10 years",
      "Contemporary + historical change"
    )
  )) %>%
  ggplot(aes(x = Model, y = R2)) +
  geom_col(fill = "steelblue", width = 0.7) +
  geom_text(aes(label = round(R2, 3)), hjust = -0.2, size = 4) +
  coord_flip() +
  scale_y_continuous(limits = c(0, 0.4), expand = expansion(mult = c(0, 0.02))) +
  labs(
    title = "Contribution of Antecedent Climate",
    subtitle = "Two-part logistic-Gamma regression",
    x = NULL,
    y = expression(Training ~ R^2)
  ) +
  theme_minimal()

p_antecedent

ggsave(
  "figures/antecedent_model_comparison.png",
  p_antecedent,
  width = 9,
  height = 5,
  dpi = 300
)
p_antecedent_effects <- antecedent_effects %>%
  mutate(
    Predictor = recode(
      term,
      antecedent_temp = "Temperature (0.1°C)",
      antecedent_precip = "Precipitation (100 mm)"
    ),
    Model = factor(
      Model,
      levels = c("A1", "A5", "A10"),
      labels = c("Prior 1 year", "Prior 5 years", "Prior 10 years")
    )
  ) %>%
  ggplot(aes(x = Model, y = Effect, color = Predictor)) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  geom_point(position = position_dodge(width = 0.5), size = 3) +
  geom_errorbar(
    aes(ymin = Effect_lower, ymax = Effect_upper),
    position = position_dodge(width = 0.5),
    width = 0.15
  ) +
  facet_wrap( ~ Component) +
  scale_y_log10() +
  scale_color_manual(values = c(
    "Temperature (0.1°C)" = "firebrick",
    "Precipitation (100 mm)" = "steelblue"
  )) +
  labs(
    title = "Associations with Antecedent Climate",
    subtitle = "Adjusted for contemporary temperature and precipitation",
    x = "Antecedent exposure window",
    y = "Effect ratio (95% Wald CI)",
    color = "Climate deviation",
    caption = "Confidence intervals are not adjusted for spatial dependence."
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

p_antecedent_effects

ggsave(
  "figures/antecedent_effect_sizes.png",
  p_antecedent_effects,
  width = 10,
  height = 6,
  dpi = 300
)

write_csv(antecedent_coefficients,
          "results/antecedent_coefficients.csv")
write_csv(antecedent_effects, "results/antecedent_effect_sizes.csv")
write_csv(antecedent_vif, "results/antecedent_vif.csv")
write_csv(temporal_data, "processed_data/temporal_analysis_data.csv")

install.packages("styler")
styler::style_file("08_temporal_Analysis_new.R")

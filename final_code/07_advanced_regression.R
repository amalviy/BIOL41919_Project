# Objects already loaded in the environment from previous code
# Originally the same file, separated for book keeping purposes

final_data <- final_data %>%
  mutate(positive_incidence = as.integer(incidence > 0))

final_data %>%
  count(positive_incidence) %>%
  mutate(percentage = n / sum(n) * 100)

positive_data <- final_data %>%
  filter(incidence > 0)

bin_mod1 <- glm(
  positive_incidence ~ temp_c + precip_c,
  family = binomial(link = "logit"),
  data = final_data
)

summary(bin_mod1)

bin_mod2 <- glm(
  positive_incidence ~
    temp_c + I(temp_c^2) +
    precip_c + I(precip_c^2),
  family = binomial(link = "logit"),
  data = final_data
)

bin_mod3 <- glm(
  positive_incidence ~
    temp_c + I(temp_c^2) +
    precip_c + I(precip_c^2) +
    temp_change + precip_change,
  family = binomial(link = "logit"),
  data = final_data
)

bin_mod4 <- glm(
  positive_incidence ~
    temp_c + I(temp_c^2) +
    precip_c + I(precip_c^2) +
    temp_change + I(temp_change^2) +
    precip_change + I(precip_change^2),
  family = binomial(link = "logit"),
  data = final_data
)

AIC(bin_mod1, bin_mod2, bin_mod3, bin_mod4)

BIC(bin_mod1, bin_mod2, bin_mod3, bin_mod4)

summary(bin_mod4)

anova(bin_mod1, bin_mod2, bin_mod3, bin_mod4, test = "Chisq")

library(tidymodels)

binary_predictions <- final_data %>%
  mutate(
    predicted_probability = predict(bin_mod4, type = "response"),
    truth = factor(positive_incidence, levels = c(0, 1))
  )

binary_predictions %>%
  roc_auc(truth = truth,
          predicted_probability,
          event_level = "second")


gamma_mod1 <- glm(incidence ~ temp_c + precip_c,
                  family = Gamma(link = "log"),
                  data = positive_data)

gamma_mod2 <- glm(
  incidence ~
    temp_c + I(temp_c^2) +
    precip_c + I(precip_c^2),
  family = Gamma(link = "log"),
  data = positive_data
)

gamma_mod3 <- glm(
  incidence ~
    temp_c + I(temp_c^2) +
    precip_c + I(precip_c^2) +
    temp_change + precip_change,
  family = Gamma(link = "log"),
  data = positive_data
)

gamma_mod4 <- glm(
  incidence ~
    temp_c + I(temp_c^2) +
    precip_c + I(precip_c^2) +
    temp_change + I(temp_change^2) +
    precip_change + I(precip_change^2),
  family = Gamma(link = "log"),
  data = positive_data
)

AIC(gamma_mod1, gamma_mod2, gamma_mod3, gamma_mod4)

BIC(gamma_mod1, gamma_mod2, gamma_mod3, gamma_mod4)

summary(gamma_mod4)


anova(gamma_mod1, gamma_mod2, gamma_mod3, gamma_mod4, test = "F")

two_part_predictions <- final_data %>%
  mutate(
    probability_positive = predict(bin_mod4, newdata = final_data, type = "response"),
    
    conditional_incidence = predict(gamma_mod4, newdata = final_data, type = "response"),
    
    predicted_incidence =
      probability_positive * conditional_incidence
  )

two_part_predictions %>%
  summarise(
    minimum_prediction = min(predicted_incidence),
    maximum_prediction = max(predicted_incidence),
    mean_prediction = mean(predicted_incidence),
    negative_predictions = sum(predicted_incidence < 0),
    infinite_predictions = sum(is.infinite(predicted_incidence)),
    missing_predictions = sum(is.na(predicted_incidence))
  )

two_part_predictions %>%
  summarise(RMSE = sqrt(mean((
    incidence - predicted_incidence
  )^2)), MAE = mean(abs(incidence - predicted_incidence)))

p_two_part <- ggplot(two_part_predictions,
                     aes(x = incidence, y = predicted_incidence)) +
  geom_point(alpha = 0.25, color = "steelblue") +
  geom_abline(
    intercept = 0,
    slope = 1,
    color = "red",
    linetype = "dashed"
  ) +
  coord_equal() +
  labs(
    title = "Observed vs. Predicted Histoplasmosis Incidence",
    subtitle = "Two-part regression model",
    x = "Observed incidence",
    y = "Predicted incidence"
  ) +
  theme_minimal()

p_two_part

ggsave(
  "figures/two_part_observed_predicted.png",
  plot = p_two_part,
  width = 8,
  height = 7,
  dpi = 300,
  bg = "white"
)

data_conus <- final_data %>%
  filter(!state %in% c("Alaska", "Hawaii"))
mod5_conus <- lm(formula(mod5_reduced), data = data_conus)

log_mod4_conus <- lm(formula(log_mod4), data = data_conus)

sensitivity_comparison <- tibble(
  predictor = names(coef(mod5_reduced)),
  full_dataset = unname(coef(mod5_reduced)),
  contiguous_US = unname(coef(mod5_conus))
)

sensitivity_comparison

summary(mod5_conus)

summary(log_mod4_conus)

AIC(bin_mod1, bin_mod2, bin_mod3, bin_mod4)
summary(bin_mod4)

AIC(gamma_mod1, gamma_mod2, gamma_mod3, gamma_mod4)
summary(gamma_mod4)

sensitivity_comparison

install.packages("glm2")
library(glm2)

gamma_mod2_stable <- glm2::glm2(
  incidence ~ temp_c + I(temp_c^2) +
    precip_c + I(precip_c^2),
  family = Gamma(link = "log"),
  data = positive_data,
  control = glm.control(maxit = 500, epsilon = 1e-8)
)

gamma_mod2_stable$converged
gamma_mod2_stable$iter

summary(gamma_mod2_stable)

gamma_mod2_conus <- glm(
  incidence ~ temp_c + I(temp_c^2) +
    precip_c + I(precip_c^2),
  family = Gamma(link = "log"),
  data = positive_data %>%
    filter(!state %in% c("Alaska", "Hawaii")),
  control = glm.control(maxit = 500, epsilon = 1e-8)
)

gamma_mod2_conus$converged
gamma_mod2_conus$iter

summary(gamma_mod2_conus)

gamma_mod2_failed <- gamma_mod2

gamma_mod2 <- gamma_mod2_stable

gamma_names <- ls(pattern = "^gamma_mod[0-9]+$")

gamma_models <- mget(gamma_names)

gamma_convergence <- purrr::imap_dfr(gamma_models, function(model, model_name) {
  tibble(
    Model = model_name,
    Converged = model$converged,
    Iterations = model$iter,
    Boundary = model$boundary,
    Deviance = deviance(model),
    AIC = AIC(model),
    N = nobs(model)
  )
})

gamma_convergence
temp_optimum <- mean(final_data$recent_temp) -
  coef(gamma_mod2_stable)["temp_c"] /
  (2 * coef(gamma_mod2_stable)["I(temp_c^2)"])

temp_optimum

precip_optimum <- mean(final_data$recent_precip) -
  100 * coef(gamma_mod2_stable)["precip_c"] /
  (2 * coef(gamma_mod2_stable)["I(precip_c^2)"])

precip_optimum

par(mfrow = c(1, 1))
summary(fitted(gamma_mod2))

sum(!is.finite(fitted(gamma_mod2)))

sum(fitted(gamma_mod2) <= 0)

gamma_comparison <- purrr::imap_dfr(gamma_models, function(model, model_name) {
  predicted <- predict(model, newdata = positive_data, type = "response")
  
  observed <- positive_data$incidence
  
  tibble(
    Model = model_name,
    AIC = AIC(model),
    BIC = BIC(model),
    RMSE = sqrt(mean((
      observed - predicted
    )^2)),
    MAE = mean(abs(observed - predicted)),
  )
})

gamma_comparison <- gamma_comparison %>%
  mutate(Delta_AIC = AIC - min(AIC)) %>%
  arrange(AIC)

gamma_comparison %>%
  mutate(across(where(is.numeric), ~ round(.x, 3)))

gamma_comparison %>%
  ggplot(aes(x = reorder(Model, -RMSE), y = RMSE)) +
  geom_col(fill = "steelblue") +
  geom_text(aes(label = round(RMSE, 1)), vjust = -0.5) +
  labs(
    title = "Comparison of Gamma Regression Models",
    subtitle = "Counties with positive recorded incidence",
    x = "Model",
    y = "Training RMSE"
  ) +
  theme_minimal()

positive_conus <- positive_data %>%
  filter(!state %in% c("Alaska", "Hawaii"))

gamma_mod4_conus <- glm2::glm2(
  formula(gamma_mod4),
  family = Gamma(link = "log"),
  data = positive_conus,
  control = glm.control(maxit = 500, epsilon = 1e-8)
)

gamma_mod4_conus$converged

summary(gamma_mod4_conus)
gamma_sensitivity <- tibble(
  Predictor = names(coef(gamma_mod4)),
  Full_dataset = unname(coef(gamma_mod4)),
  Contiguous_US = unname(coef(gamma_mod4_conus))
) %>%
  mutate(
    Difference = Contiguous_US - Full_dataset,
    Same_direction =
      sign(Full_dataset) == sign(Contiguous_US)
  )

gamma_sensitivity

summary(gamma_mod4)

broom::tidy(gamma_mod4, conf.int = TRUE)

g4_coef <- coef(gamma_mod4)

g4_turning_points <- tibble(
  Predictor = c(
    "Recent temperature (C)",
    "Recent precipitation (mm)",
    "Temperature change (C)",
    "Precipitation change (mm)"
  ),
  
  Turning_point = c(
    mean(final_data$recent_temp) -
      g4_coef["temp_c"] /
      (2 * g4_coef["I(temp_c^2)"]),
    
    mean(final_data$recent_precip) -
      100 * g4_coef["precip_c"] /
      (2 * g4_coef["I(precip_c^2)"]),-g4_coef["temp_change"] /
      (2 * g4_coef["I(temp_change^2)"]),-g4_coef["precip_change"] /
      (2 * g4_coef["I(precip_change^2)"])
  ),
  
  Turning_point_type = c("Maximum", "Maximum", "Maximum", "Minimum")
)

g4_turning_points

final_data %>%
  summarise(across(
    c(recent_temp, recent_precip, temp_change, precip_change),
    list(
      min = min,
      q05 = ~ quantile(.x, 0.05),
      median = median,
      q95 = ~ quantile(.x, 0.95),
      max = max
    )
  )) %>%
  pivot_longer(everything())

final_data <- final_data %>%
  mutate(recorded_positive = as.integer(incidence > 0))

table(final_data$recorded_positive)

logistic_final <- glm(
  recorded_positive ~
    temp_c + I(temp_c^2) +
    precip_c + I(precip_c^2) +
    temp_change + I(temp_change^2) +
    precip_change + I(precip_change^2),
  
  family = binomial(link = "logit"),
  data = final_data
)

summary(logistic_final)

logistic_final$converged

final_data <- final_data %>%
  mutate(
    probability_positive = predict(logistic_final, newdata = final_data, type = "response"),
    
    predicted_positive_incidence = predict(gamma_mod4, newdata = final_data, type = "response"),
    
    predicted_two_part =
      probability_positive *
      predicted_positive_incidence,
    
    residual_two_part =
      incidence - predicted_two_part
  )

final_data %>%
  summarise(
    min_prediction = min(predicted_two_part),
    max_prediction = max(predicted_two_part),
    mean_prediction = mean(predicted_two_part),
    mean_observed = mean(incidence),
    nonfinite_predictions =
      sum(!is.finite(predicted_two_part)),
    negative_predictions =
      sum(predicted_two_part < 0)
  )

two_part_metrics <- final_data %>%
  summarise(
    RMSE = sqrt(mean((
      incidence - predicted_two_part
    )^2)),
    
    MAE = mean(abs(incidence - predicted_two_part)),
    
    R2 = 1 -
      sum((incidence - predicted_two_part)^2) /
      sum((incidence - mean(incidence))^2),
  )

two_part_metrics
two_part_comparison <- bind_rows(
  model_comparison %>%
    dplyr::select(Model, R2, RMSE, MAE),
  
  two_part_metrics %>%
    mutate(Model = "Two-part Logistic-Gamma") %>%
    dplyr::select(Model, R2, RMSE, MAE)
  
) %>%
  arrange(RMSE)

two_part_comparison

p_two_part <- ggplot(final_data, aes(x = incidence, y = predicted_two_part)) +
  geom_point(color = "steelblue", alpha = 0.3) +
  geom_abline(
    slope = 1,
    intercept = 0,
    color = "red",
    linetype = "dashed"
  ) +
  coord_equal() +
  labs(
    title = "Observed vs. Predicted Incidence",
    subtitle = "Two-part logistic-Gamma regression",
    x = "Observed incidence",
    y = "Predicted incidence"
  ) +
  theme_minimal()

p_two_part

ggsave(
  "figures/final_two_part_predictions.png",
  p_two_part,
  width = 8,
  height = 7,
  dpi = 300
)

p_residual <- ggplot(final_data, aes(x = predicted_two_part, y = residual_two_part)) +
  geom_point(color = "steelblue", alpha = 0.3) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_smooth(method = "loess",
              color = "red",
              se = TRUE) +
  labs(
    title = "Residuals vs. Predicted Incidence",
    subtitle = "Two-part logistic-Gamma regression",
    x = "Predicted incidence",
    y = "Residuals"
  ) +
  theme_minimal()

p_residual

ggsave(
  "figures/final_two_part_residuals.png",
  p_residual,
  width = 8,
  height = 6,
  dpi = 300
)

dir.create("results", showWarnings = FALSE)

saveRDS(logistic_final, "results/logistic_final.rds")

saveRDS(gamma_mod4, "results/gamma_final.rds")

write_csv(final_data, "processed_data/histoplasmosis_predictions.csv")

write_csv(two_part_comparison,
          "results/two_part_model_comparison.csv")


logistic_no_temp <- update(logistic_final, . ~ . - temp_c - I(temp_c^2))

logistic_no_precip <- update(logistic_final, . ~ . - precip_c - I(precip_c^2))

logistic_no_temp_change <- update(logistic_final, . ~ . - temp_change - I(temp_change^2))

logistic_no_precip_change <- update(logistic_final, . ~ . - precip_change - I(precip_change^2))

anova(logistic_no_temp, logistic_final, test = "Chisq")

anova(logistic_no_precip, logistic_final, test = "Chisq")

anova(logistic_no_temp_change, logistic_final, test = "Chisq")

anova(logistic_no_precip_change, logistic_final, test = "Chisq")

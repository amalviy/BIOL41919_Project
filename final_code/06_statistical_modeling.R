# Objects already loaded in the environment from previous code
# Originally the same file, separated for book keeping purposes

mod0 <- lm(incidence ~ 1, data = final_data)

summary(mod0)

mod1 <- lm(incidence ~ recent_temp + recent_precip, data = final_data)

summary(mod1)

final_data <- final_data %>%
  mutate(
    temp_c = recent_temp - mean(recent_temp),
    precip_c = (recent_precip - mean(recent_precip)) / 100
  )

mod2 <- lm(incidence ~ temp_c + I(temp_c^2) +
             precip_c + I(precip_c^2), data = final_data)

summary(mod2)


mod3 <- lm(incidence ~ temp_c * precip_c +
             I(temp_c^2) + I(precip_c^2), data = final_data)

summary(mod3)

mod4 <- lm(
  incidence ~ temp_c * precip_c +
    I(temp_c^2) + I(precip_c^2) +
    temp_change + precip_change,
  data = final_data
)

summary(mod4)

mod5 <- lm(
  incidence ~ temp_c * precip_c +
    I(temp_c^2) + I(precip_c^2) +
    temp_change + I(temp_change^2) +
    precip_change + I(precip_change^2),
  data = final_data
)

summary(mod5)
AIC(mod0, mod1, mod2, mod3, mod4, mod5)

library(modelr)
library(broom)

models <- list(
  "M0: Null" = mod0,
  "M1: Linear climate" = mod1,
  "M2: Quadratic climate" = mod2,
  "M3: Climate interaction" = mod3,
  "M4: Historical change" = mod4,
  "M5: Nonlinear historical change" = mod5
)

model_comparison <- imap_dfr(models, function(model, model_name) {
  tibble(
    Model = model_name,
    R2 = summary(model)$r.squared,
    Adjusted_R2 = summary(model)$adj.r.squared,
    AIC = AIC(model),
    BIC = BIC(model),
    RMSE = rmse(model, final_data),
    MAE = mae(model, final_data)
  )
})

model_comparison %>%
  mutate(across(where(is.numeric), ~ round(.x, 3)))

anova(mod1, mod2)
anova(mod2, mod3)
anova(mod3, mod4)
anova(mod4, mod5)

mod5_diagnostics <- final_data %>%
  mutate(
    fitted_incidence = fitted(mod5),
    residual = residuals(mod5),
    standardized_residual = rstandard(mod5),
    leverage = hatvalues(mod5),
    cooks_distance = cooks.distance(mod5)
  )

mod5_diagnostics %>%
  arrange(desc(cooks_distance)) %>%
  dplyr::select(
    state,
    county,
    incidence,
    fitted_incidence,
    recent_temp,
    recent_precip,
    temp_change,
    precip_change,
    standardized_residual,
    leverage,
    cooks_distance
  ) %>%
  head(15) %>%
  print(width = Inf)

mod5_diagnostics %>%
  slice(78, 86, 87, 1024, 1091, 2431) %>%
  dplyr::select(
    state,
    county,
    incidence,
    fitted_incidence,
    recent_temp,
    recent_precip,
    temp_change,
    precip_change,
    cooks_distance
  ) %>%
  print(width = Inf)

mod5_diagnostics %>%
  summarise(
    negative_predictions = sum(fitted_incidence < 0),
    percent_negative = mean(fitted_incidence < 0) * 100,
    minimum_prediction = min(fitted_incidence),
    maximum_prediction = max(fitted_incidence)
  )

mod5_diagnostics %>%
  filter(fitted_incidence < 0) %>%
  count(state, sort = TRUE)

mod4_reduced <- lm(
  incidence ~ temp_c + I(temp_c^2) +
    precip_c + I(precip_c^2) +
    temp_change + precip_change,
  data = final_data
)

mod5_reduced <- lm(
  incidence ~ temp_c + I(temp_c^2) +
    precip_c + I(precip_c^2) +
    temp_change + I(temp_change^2) +
    precip_change + I(precip_change^2),
  data = final_data
)

AIC(mod2, mod4, mod4_reduced, mod5, mod5_reduced)

BIC(mod2, mod4, mod4_reduced, mod5, mod5_reduced)

anova(mod4_reduced, mod5_reduced)

summary(mod5_reduced)

log_mod1 <- lm(log_incidence ~ temp_c + precip_c, data = final_data)

log_mod2 <- lm(log_incidence ~ temp_c + I(temp_c^2) +
                 precip_c + I(precip_c^2),
               data = final_data)

log_mod3 <- lm(
  log_incidence ~ temp_c + I(temp_c^2) +
    precip_c + I(precip_c^2) +
    temp_change + precip_change,
  data = final_data
)

log_mod4 <- lm(
  log_incidence ~ temp_c + I(temp_c^2) +
    precip_c + I(precip_c^2) +
    temp_change + I(temp_change^2) +
    precip_change + I(precip_change^2),
  data = final_data
)

log_models <- list(
  "L1: Linear climate" = log_mod1,
  "L2: Quadratic climate" = log_mod2,
  "L3: Historical change" = log_mod3,
  "L4: Nonlinear historical change" = log_mod4
)

log_comparison <- imap_dfr(log_models, function(model, model_name) {
  tibble(
    Model = model_name,
    R2 = summary(model)$r.squared,
    Adjusted_R2 = summary(model)$adj.r.squared,
    AIC = AIC(model),
    BIC = BIC(model),
    RMSE = rmse(model, final_data),
    MAE = mae(model, final_data)
  )
})

log_comparison %>%
  mutate(across(where(is.numeric), ~ round(.x, 3)))

summary(log_mod4)

anova(log_mod1, log_mod2)
anova(log_mod2, log_mod3)
anova(log_mod3, log_mod4)

par(mfrow = c(2, 2))
plot(log_mod4)
par(mfrow = c(1, 1))
png(
  "figures/log_mod4_diagnostics.png",
  width = 2400,
  height = 2000,
  res = 250,
  bg = "white"
)

par(mfrow = c(2, 2))
plot(log_mod4)
dev.off()

par(mfrow = c(1, 1))

temp_peak <- mean(final_data$recent_temp) -
  coef(mod2)["temp_c"] /
  (2 * coef(mod2)["I(temp_c^2)"])

precip_peak <- mean(final_data$recent_precip) +
  100 * (-coef(mod2)["precip_c"] /
           (2 * coef(mod2)["I(precip_c^2)"]))

tibble(
  temperature_peak_C = unname(temp_peak),
  precipitation_peak_mm = unname(precip_peak),
  precipitation_peak_inches = unname(precip_peak / 25.4)
)
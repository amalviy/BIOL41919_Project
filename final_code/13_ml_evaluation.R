library(tidyverse)
library(tidymodels)
library(sf)
library(spdep)
library(ranger)
library(rpart)

set.seed(123)

ml_final_fits <- readRDS("models/ml_final_fits.rds")

ml_final_baseline <- readRDS("models/ml_final_baseline.rds")

ml_primary_model <- readRDS("models/ml_primary_model.rds")

ml_best_by_algorithm <- readRDS("models/ml_best_by_algorithm.rds")

ml_cv_final_comparison <- read_csv("results/ml_cv_final_comparison.csv", show_col_types = FALSE)

ml_all_cv_predictions <- read_csv("results/ml_all_cv_predictions.csv", show_col_types = FALSE)

ml_all_fold_metrics <- read_csv("results/ml_all_fold_metrics.csv", show_col_types = FALSE)


queen_nb_final <- readRDS("results/queen_neighbors.rds")

queen_weights <- readRDS("results/queen_weights.rds")

histo_spatial <- readRDS("processed_data/histoplasmosis_spatial.rds")

spatial_reg_data <- readRDS("processed_data/spatial_reg_data.rds")

ml_test_evaluation_plan <- tribble(
  ~ Role,
  ~ Model,
  ~ Feature_set,
  "Primary",
  "Random Forest",
  "FS4",
  "Alternative",
  "Linear Regression",
  "FS4",
  "Tree comparator",
  "Decision Tree",
  "FS2",
  "Reference",
  "Baseline",
  "None"
)

print(ml_test_evaluation_plan)

write_csv(ml_test_evaluation_plan,
          "results/ml_test_evaluation_plan.csv")

ml_test_metrics <- yardstick::metric_set(yardstick::rmse, yardstick::mae, yardstick::rsq_trad)

ml_data <- readRDS("processed_data/ml_data.rds")

ml_train <- readRDS("processed_data/ml_train.rds")

ml_test <- readRDS("processed_data/ml_test.rds")

ml_split <- readRDS("results/ml_split.rds")

ml_folds <- readRDS("results/ml_folds.rds")

ml_feature_sets <- readRDS("results/ml_feature_sets.rds")

ml_partition_lookup <- read_csv("results/ml_partition_lookup.csv",
                                col_types = cols(fips = col_character()))

# Reconstructed partition diagnostics
ml_test_partition_check <- tibble(
  train_n = nrow(ml_train), test_n = nrow(ml_test),
  shared_states = length(base::intersect(ml_train$state, ml_test$state)),
  shared_fips = length(base::intersect(ml_train$fips, ml_test$fips)))
stopifnot(ml_test_partition_check$shared_states == 0, ml_test_partition_check$shared_fips == 0)
map_int(ml_feature_sets, length)

all_ml_predictors <- unique(unlist(ml_feature_sets, use.names = FALSE))

ml_test_predictor_check <- ml_test %>%
  dplyr::select(all_of(all_ml_predictors)) %>%
  summarise(across(everything(), ~ sum(!is.finite(.x)))) %>%
  pivot_longer(everything(), names_to = "Predictor", values_to = "Nonfinite_values")

ml_final_baseline

ml_test_baseline_predictions <- ml_test %>%
  transmute(
    fips,
    state,
    county,
    incidence,
    log_incidence,
    
    .pred = as.numeric(ml_final_baseline),
    
    Model = "Baseline",
    Feature_set = "None"
  )

generate_test_predictions <- function(fitted_model, model_name, feature_set) {
  predictions <- predict(fitted_model, new_data = ml_test)
  
  stopifnot(nrow(predictions) == nrow(ml_test), all(is.finite(predictions$.pred)))
  
  ml_test %>%
    dplyr::select(fips, state, county, incidence, log_incidence) %>%
    bind_cols(predictions) %>%
    mutate(Model = model_name, Feature_set = feature_set)
}

ml_linear_test_predictions <- imap_dfr(ml_final_fits$Linear_Regression, function(fitted_model, feature_set) {
  generate_test_predictions(fitted_model,
                            model_name = "Linear Regression",
                            feature_set = feature_set)
  
})

ml_tree_test_predictions <- imap_dfr(ml_final_fits$Decision_Tree, function(fitted_model, feature_set) {
  generate_test_predictions(fitted_model,
                            model_name = "Decision Tree",
                            feature_set = feature_set)
  
})

ml_rf_test_predictions <- imap_dfr(ml_final_fits$Random_Forest, function(fitted_model, feature_set) {
  generate_test_predictions(fitted_model,
                            model_name = "Random Forest",
                            feature_set = feature_set)
  
})

ml_all_test_predictions <- bind_rows(
  ml_test_baseline_predictions,
  ml_linear_test_predictions,
  ml_tree_test_predictions,
  ml_rf_test_predictions
  
) %>%
  mutate(
    Model_ID = paste(Model, Feature_set),
    
    Residual = log_incidence - .pred,
    
    Absolute_error = abs(Residual),
    
    Squared_error = Residual^2
    
  )

ml_test_prediction_check <- ml_all_test_predictions %>%
  group_by(Model, Feature_set) %>%
  summarise(
    N_predictions = n(),
    
    Unique_counties = n_distinct(fips),
    
    Missing_predictions = sum(is.na(.pred)),
    
    Nonfinite_predictions = sum(!is.finite(.pred)),
    
    Negative_log_predictions = sum(.pred < 0),
    
    Minimum_prediction = min(.pred),
    
    Maximum_prediction = max(.pred),
    
    .groups = "drop"
    
  )

ml_test_metrics_long <- ml_all_test_predictions %>%
  group_by(Model, Feature_set) %>%
  ml_test_metrics(truth = log_incidence, estimate = .pred) %>%
  ungroup()

ml_test_comparison <- ml_test_metrics_long %>%
  dplyr::select(Model, Feature_set, .metric, .estimate) %>%
  pivot_wider(names_from = .metric, values_from = .estimate) %>%
  rename(Test_RMSE = rmse,
         Test_MAE = mae,
         Test_R2 = rsq_trad) %>%
  arrange(Test_RMSE) %>%
  mutate(Test_rank = row_number(), .before = 1)

test_baseline_rmse <- ml_test_comparison %>%
  filter(Model == "Baseline") %>%
  pull(Test_RMSE)

test_baseline_mae <- ml_test_comparison %>%
  filter(Model == "Baseline") %>%
  pull(Test_MAE)

ml_test_comparison <- ml_test_comparison %>%
  mutate(
    RMSE_reduction =
      test_baseline_rmse - Test_RMSE,
    
    RMSE_improvement_percent =
      100 * RMSE_reduction / test_baseline_rmse,
    
    MAE_improvement_percent =
      100 * (test_baseline_mae - Test_MAE) /
      test_baseline_mae
    
  )

ml_selected_test_comparison <- ml_test_evaluation_plan %>%
  left_join(
    ml_test_comparison,
    by = c("Model", "Feature_set"),
    relationship = "one-to-one"
  )

ml_cv_test_comparison <- ml_cv_final_comparison %>%
  dplyr::select(
    Model,
    Feature_set,
    
    CV_rank = Rank,
    
    Mean_fold_RMSE,
    Mean_fold_R2,
    
    CV_RMSE = Pooled_RMSE,
    CV_MAE = Pooled_MAE,
    CV_R2 = Pooled_R2
    
  ) %>%
  left_join(
    ml_test_comparison,
    by = c("Model", "Feature_set"),
    relationship = "one-to-one"
  ) %>%
  mutate(
    RMSE_gap = Test_RMSE - CV_RMSE,
    
    RMSE_gap_percent =
      100 * RMSE_gap / CV_RMSE,
    
    MAE_gap = Test_MAE - CV_MAE,
    
    R2_gap = Test_R2 - CV_R2,
    
    Rank_change = Test_rank - CV_rank
    
  ) %>%
  arrange(CV_rank)

ml_cv_test_plot_data <- ml_cv_test_comparison %>%
  mutate(
    Model_ID = if_else(Model == "Baseline", "Baseline", paste(Model, Feature_set)),
    
    Model_ID = fct_reorder(Model_ID, CV_rank, .desc = TRUE)
    
  ) %>%
  dplyr::select(Model_ID, CV_RMSE, Test_RMSE) %>%
  pivot_longer(
    cols = c(CV_RMSE, Test_RMSE),
    names_to = "Evaluation",
    values_to = "RMSE"
  ) %>%
  mutate(
    Evaluation = dplyr::recode(Evaluation, "CV_RMSE" = "Cross-validation", "Test_RMSE" = "Held-out testing")
  )

p_ml_cv_test_comparison <- ggplot(ml_cv_test_plot_data, aes(x = RMSE, y = Model_ID)) +
  
  geom_line(aes(group = Model_ID),
            color = "grey75",
            linewidth = 0.8) +
  
  geom_point(aes(color = Evaluation), size = 3.5) +
  
  scale_color_manual(values = c(
    "Cross-validation" = "#315F85",
    "Held-out testing" = "#D39A42"
  )) +
  
  labs(
    title = "Cross-Validation and Held-Out Predictive Performance",
    
    subtitle = paste("Geographic evaluation across", "13 model configurations"),
    
    x = "RMSE (log-incidence scale)",
    
    y = NULL,
    
    color = NULL,
    
    caption = paste(
      "Models are ordered by their original",
      "cross-validation selection rank."
    )
  ) +
  
  theme_minimal(base_size = 13) +
  
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )

p_ml_cv_test_comparison

write_csv(ml_test_partition_check,
          "results/ml_test_partition_check.csv")

write_csv(ml_test_predictor_check,
          "results/ml_test_predictor_check.csv")

write_csv(ml_all_test_predictions,
          "results/ml_all_test_predictions.csv")

write_csv(ml_test_prediction_check,
          "results/ml_test_prediction_check.csv")

write_csv(ml_test_metrics_long, "results/ml_test_metrics_long.csv")

write_csv(ml_test_comparison, "results/ml_test_comparison.csv")

write_csv(ml_selected_test_comparison,
          "results/ml_selected_test_comparison.csv")

write_csv(ml_cv_test_comparison, "results/ml_cv_test_comparison.csv")

saveRDS(ml_all_test_predictions,
        "processed_data/ml_all_test_predictions.rds")

ggsave(
  "figures/ml_cv_test_comparison.png",
  plot = p_ml_cv_test_comparison,
  width = 12,
  height = 8,
  dpi = 300,
  bg = "white"
)

ml_test_feature_improvement <- ml_test_comparison %>%
  filter(Model != "Baseline") %>%
  arrange(Model, Feature_set) %>%
  group_by(Model) %>%
  mutate(
    Previous_RMSE = dplyr::lag(Test_RMSE),
    
    Incremental_RMSE_reduction =
      Previous_RMSE - Test_RMSE,
    
    Incremental_percent_improvement =
      100 * Incremental_RMSE_reduction /
      Previous_RMSE,
    
    Improvement_over_FS1 =
      100 * (first(Test_RMSE) - Test_RMSE) /
      first(Test_RMSE),
    
    R2_gain_over_FS1 =
      Test_R2 - first(Test_R2)
    
  ) %>%
  ungroup()

ml_feature_generalization <- ml_cv_test_comparison %>%
  filter(Model != "Baseline") %>%
  arrange(Model, Feature_set) %>%
  group_by(Model) %>%
  mutate(
    CV_improvement_over_FS1 =
      100 * (first(CV_RMSE) - CV_RMSE) /
      first(CV_RMSE),
    
    Test_improvement_over_FS1 =
      100 * (first(Test_RMSE) - Test_RMSE) /
      first(Test_RMSE)
    
  ) %>%
  ungroup() %>%
  dplyr::select(
    Model,
    Feature_set,
    CV_RMSE,
    Test_RMSE,
    CV_improvement_over_FS1,
    Test_improvement_over_FS1
  )

p_ml_test_feature_improvement <- ggplot(
  ml_test_feature_improvement,
  
  aes(
    x = Feature_set,
    y = Test_RMSE,
    color = Model,
    group = Model
  )
  
) +
  
  geom_hline(yintercept = test_baseline_rmse,
             linetype = "dashed",
             color = "grey50") +
  
  geom_line(linewidth = 1.1) +
  
  geom_point(size = 4) +
  
  scale_color_manual(
    values = c(
      "Linear Regression" = "#315F85",
      "Decision Tree" = "#D39A42",
      "Random Forest" = "#21836E"
    )
  ) +
  
  scale_x_discrete(
    labels = c(
      "FS1" = "FS1\nContemporary",
      "FS2" = "FS2\nHistorical change",
      "FS3" = "FS3\nAntecedent",
      "FS4" = "FS4\nComprehensive"
    )
  ) +
  
  labs(
    title = "Held-Out Predictive Value of Historical Climate",
    
    subtitle = "Evaluation across 625 geographically held-out counties",
    
    x = "Climate predictor set",
    
    y = "Held-out RMSE (log-incidence scale)",
    
    color = "Model",
    
    caption = "Dashed line represents training-mean baseline performance."
  ) +
  
  theme_minimal(base_size = 13) +
  
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )

p_ml_test_feature_improvement

ml_selected_test_predictions <- ml_all_test_predictions %>%
  inner_join(
    ml_test_evaluation_plan %>%
      dplyr::select(Model, Feature_set, Role),
    
    by = c("Model", "Feature_set"),
    
    relationship = "many-to-one"
    
  ) %>%
  mutate(Model_label = if_else(Model == "Baseline", "Baseline", paste(Model, Feature_set)))

ml_selected_test_predictions %>%
  count(Model_label, Role)

p_ml_test_observed_predicted <- ggplot(ml_selected_test_predictions, aes(x = log_incidence, y = .pred)) +
  
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    color = "grey40"
  ) +
  
  geom_point(alpha = 0.45,
             size = 1.6,
             color = "#315F85") +
  
  facet_wrap(~ Model_label, ncol = 2) +
  
  coord_equal() +
  
  labs(
    title = "Observed and Predicted Histoplasmosis Incidence",
    
    subtitle = "Performance of preselected models in held-out states",
    
    x = "Observed log(1 + incidence)",
    
    y = "Predicted log(1 + incidence)",
    
    caption = "The dashed line represents perfect prediction."
    
  ) +
  
  theme_minimal(base_size = 13) +
  
  theme(
    plot.title = element_text(face = "bold"),
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

p_ml_test_observed_predicted

ml_primary_test_predictions <- ml_selected_test_predictions %>%
  filter(Role == "Primary")

ml_primary_test_summary <- ml_primary_test_predictions %>%
  summarise(
    N_counties = n(),
    
    Observed_mean = mean(log_incidence),
    
    Predicted_mean = mean(.pred),
    
    Mean_residual = mean(Residual),
    
    Median_residual = median(Residual),
    
    Residual_SD = sd(Residual),
    
    Minimum_residual = min(Residual),
    
    Maximum_residual = max(Residual),
    
    Underpredicted_counties = sum(Residual > 0),
    
    Overpredicted_counties = sum(Residual < 0),
    
    Exact_predictions = sum(Residual == 0)
    
  )

p_ml_test_residuals <- ggplot(ml_primary_test_predictions, aes(x = .pred, y = Residual)) +
  
  geom_hline(yintercept = 0,
             linetype = "dashed",
             color = "grey40") +
  
  geom_point(alpha = 0.5, color = "#315F85") +
  
  geom_smooth(
    method = "loess",
    formula = y ~ x,
    se = FALSE,
    color = "#B94A48"
  ) +
  
  labs(
    title = "Held-Out Random Forest Prediction Residuals",
    
    subtitle = "Primary model: Random Forest FS4",
    
    x = "Predicted log(1 + incidence)",
    
    y = "Observed minus predicted log-incidence"
    
  ) +
  
  theme_minimal(base_size = 13) +
  
  theme(plot.title = element_text(face = "bold"),
        panel.grid.minor = element_blank())

p_ml_test_residuals

ml_primary_incidence_group_performance <-
  ml_primary_test_predictions %>%
  
  mutate(
    Incidence_group = if_else(
      incidence == 0,
      "Zero-coded incidence",
      "Positive recorded incidence"
    )
  ) %>%
  
  group_by(Incidence_group) %>%
  
  summarise(
    N_counties = n(),
    
    Observed_mean = mean(log_incidence),
    
    Predicted_mean = mean(.pred),
    
    Mean_residual = mean(Residual),
    
    RMSE = sqrt(mean(Squared_error)),
    
    MAE = mean(Absolute_error),
    
    .groups = "drop"
    
  )

library(sf)

histo_spatial <- readRDS("processed_data/histoplasmosis_spatial.rds")

ml_map_reference <- histo_spatial %>%
  mutate(fips = as.character(fips)) %>%
  filter(fips %in% ml_data$fips) %>%
  dplyr::select(fips, geometry)

ml_test_spatial <- ml_map_reference %>%
  left_join(ml_primary_test_predictions,
            by = "fips",
            relationship = "one-to-one") %>%
  mutate(Partition = if_else(is.na(.pred), "Training", "Testing"))

ml_test_map_long <- ml_test_spatial %>%
  mutate(Observed = log_incidence, Predicted = .pred) %>%
  pivot_longer(
    cols = c(Observed, Predicted),
    names_to = "Measurement",
    values_to = "Log_incidence"
  ) %>%
  mutate(Measurement = factor(Measurement, levels = c("Observed", "Predicted")))

p_ml_test_incidence_maps <- ggplot(ml_test_map_long) +
  
  geom_sf(aes(fill = Log_incidence), color = NA) +
  
  facet_wrap(~ Measurement, ncol = 1) +
  
  scale_fill_viridis_c(option = "magma",
                       na.value = "grey90",
                       name = "Log(1 + incidence)") +
  
  coord_sf(crs = 5070) +
  
  labs(title = "Observed and Predicted Histoplasmosis Incidence",
       
       subtitle = "Random Forest FS4 predictions in geographically held-out states",
       
       caption = "Grey counties belong to the training dataset.") +
  
  theme_void(base_size = 13) +
  
  theme(
    plot.title = element_text(face = "bold"),
    strip.text = element_text(face = "bold"),
    legend.position = "bottom"
  )

p_ml_test_incidence_maps

ml_test_residual_limit <- max(abs(ml_primary_test_predictions$Residual))

p_ml_test_residual_map <- ggplot(ml_test_spatial) +
  
  geom_sf(aes(fill = Residual), color = NA) +
  
  scale_fill_gradient2(
    low = "#2166AC",
    
    mid = "white",
    
    high = "#B2182B",
    
    midpoint = 0,
    
    limits = c(-ml_test_residual_limit, ml_test_residual_limit),
    
    na.value = "grey85",
    
    name = "Prediction residual"
    
  ) +
  
  coord_sf(crs = 5070) +
  
  labs(
    title = "Geographic Distribution of Held-Out Prediction Errors",
    
    subtitle = "Random Forest FS4",
    
    caption = paste(
      "Red = underprediction;",
      "blue = overprediction;",
      "grey = training counties."
    )
    
  ) +
  
  theme_void(base_size = 13) +
  
  theme(plot.title = element_text(face = "bold"),
        legend.position = "bottom")

p_ml_test_residual_map

ml_state_test_performance <- ml_all_test_predictions %>%
  group_by(Model, Feature_set, state) %>%
  summarise(
    N_counties = n(),
    
    RMSE = sqrt(mean(Squared_error)),
    
    MAE = mean(Absolute_error),
    
    Mean_residual = mean(Residual),
    
    Observed_mean = mean(log_incidence),
    
    Predicted_mean = mean(.pred),
    
    .groups = "drop"
    
  )

ml_state_baseline <- ml_state_test_performance %>%
  filter(Model == "Baseline") %>%
  transmute(state, Baseline_RMSE = RMSE, Baseline_MAE = MAE)

ml_primary_state_performance <- ml_state_test_performance %>%
  filter(Model == "Random Forest", Feature_set == "FS4") %>%
  left_join(ml_state_baseline, by = "state", relationship = "one-to-one") %>%
  mutate(
    RMSE_improvement_percent =
      100 * (Baseline_RMSE - RMSE) /
      Baseline_RMSE,
    
    Outperformed_baseline =
      RMSE < Baseline_RMSE
    
  ) %>%
  arrange(RMSE)

ml_primary_state_summary <- ml_primary_state_performance %>%
  summarise(
    N_states = n(),
    
    States_outperforming_baseline =
      sum(Outperformed_baseline),
    
    Percent_states_outperforming_baseline =
      100 * mean(Outperformed_baseline),
    
    Mean_state_RMSE = mean(RMSE),
    
    Median_state_RMSE = median(RMSE),
    
    Minimum_state_RMSE = min(RMSE),
    
    Maximum_state_RMSE = max(RMSE)
    
  )

ml_primary_state_summary

p_ml_state_performance <- ggplot(
  ml_primary_state_performance,
  
  aes(
    x = RMSE_improvement_percent,
    y = fct_reorder(state, RMSE_improvement_percent),
    fill = Outperformed_baseline
  )
  
) +
  
  geom_vline(xintercept = 0,
             linetype = "dashed",
             color = "grey40") +
  
  geom_col(width = 0.7) +
  
  scale_fill_manual(
    values = c("TRUE" = "#21836E", "FALSE" = "#B94A48"),
    labels = c("TRUE" = "Better than baseline", "FALSE" = "Worse than baseline")
  ) +
  
  labs(
    title = "State-Level Geographic Generalization",
    
    subtitle = "Random Forest FS4 compared with the training-mean baseline",
    
    x = "RMSE improvement over baseline (%)",
    
    y = NULL,
    
    fill = NULL,
    
    caption = "State-level estimates may be unstable for states with few counties."
    
  ) +
  
  theme_minimal(base_size = 13) +
  
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )

p_ml_state_performance

write_csv(ml_test_feature_improvement,
          "results/ml_test_feature_improvement.csv")

write_csv(ml_feature_generalization,
          "results/ml_feature_generalization.csv")

write_csv(ml_primary_test_summary,
          "results/ml_primary_test_summary.csv")

write_csv(
  ml_primary_incidence_group_performance,
  "results/ml_primary_incidence_group_performance.csv"
)

write_csv(ml_state_test_performance,
          "results/ml_state_test_performance.csv")

write_csv(ml_primary_state_performance,
          "results/ml_primary_state_performance.csv")

write_csv(ml_primary_state_summary,
          "results/ml_primary_state_summary.csv")

saveRDS(ml_primary_test_predictions,
        "processed_data/ml_primary_test_predictions.rds")

saveRDS(ml_selected_test_predictions,
        "processed_data/ml_selected_test_predictions.rds")

saveRDS(ml_test_spatial, "processed_data/ml_test_spatial.rds")

ml_test_plots <- list(
  ml_test_feature_improvement =
    p_ml_test_feature_improvement,
  
  ml_test_observed_predicted =
    p_ml_test_observed_predicted,
  
  ml_test_residuals =
    p_ml_test_residuals,
  
  ml_test_incidence_maps =
    p_ml_test_incidence_maps,
  
  ml_test_residual_map =
    p_ml_test_residual_map,
  
  ml_state_performance =
    p_ml_state_performance
  
)

iwalk(ml_test_plots, function(plot_object, plot_name) {
  ggsave(
    filename = file.path("figures", paste0(plot_name, ".png")),
    
    plot = plot_object,
    
    width = 12,
    
    height = ifelse(plot_name == "ml_test_incidence_maps", 12, 8),
    
    dpi = 300,
    
    bg = "white"
    
  )
})

ml_train <- readRDS("processed_data/ml_train.rds")

ml_test <- readRDS("processed_data/ml_test.rds")

ml_final_fits <- readRDS("models/ml_final_fits.rds")

ml_feature_sets <- readRDS("results/ml_feature_sets.rds")

ml_primary_test_predictions <- readRDS("processed_data/ml_primary_test_predictions.rds")

ml_test_spatial <- readRDS("processed_data/ml_test_spatial.rds")

queen_nb_final <- readRDS("results/queen_neighbors.rds")

queen_weights <- readRDS("results/queen_weights.rds")

spatial_reg_data <- readRDS("processed_data/spatial_reg_data.rds")

rf_primary_fit <- ml_final_fits$Random_Forest$FS4

rf_primary_engine <- extract_fit_engine(rf_primary_fit)

rf_native_importance <- rf_primary_engine$variable.importance

ml_rf_native_importance <- tibble(
  Predictor = names(rf_native_importance),
  
  Importance = as.numeric(rf_native_importance)
  
) %>%
  arrange(desc(Importance)) %>%
  mutate(Rank = row_number())

p_ml_rf_native_importance <- ml_rf_native_importance %>%
  
  slice_head(n = 15) %>%
  
  ggplot(aes(x = Importance, y = fct_reorder(Predictor, Importance))) +
  
  geom_vline(xintercept = 0,
             linetype = "dashed",
             color = "grey50") +
  
  geom_col(fill = "#21836E", width = 0.7) +
  
  labs(
    title = "Climate Predictor Importance",
    
    subtitle = paste(
      "Random Forest FS4:",
      rf_primary_engine$importance.mode,
      "importance"
    ),
    
    x = "Random forest variable importance",
    
    y = NULL,
    
    caption = paste(
      "Importance measures predictive contribution,",
      "not causal effects."
    )
    
  ) +
  
  theme_minimal(base_size = 13) +
  
  theme(plot.title = element_text(face = "bold"),
        panel.grid.minor = element_blank())

p_ml_rf_native_importance

rf_fs4_predictors <- ml_feature_sets[["FS4"]]

rf_fs4_predictors

rf_original_predictions <- predict(rf_primary_fit, new_data = ml_test)$.pred

rf_original_rmse <- sqrt(mean((
  ml_test$log_incidence -
    rf_original_predictions
)^2))

rf_original_rmse

calculate_permutation_importance <- function(predictor, n_repeats = 30) {
  map_dfr(seq_len(n_repeats), function(i) {
    permuted_data <- ml_test
    
    permuted_data[[predictor]] <- sample(permuted_data[[predictor]], replace = FALSE)
    
    permuted_predictions <- predict(rf_primary_fit, new_data = permuted_data)$.pred
    
    permuted_rmse <- sqrt(mean((
      permuted_data$log_incidence -
        permuted_predictions
    )^2))
    
    tibble(
      Predictor = predictor,
      
      Repeat = i,
      
      Original_RMSE = rf_original_rmse,
      
      Permuted_RMSE = permuted_rmse,
      
      RMSE_increase =
        permuted_rmse - rf_original_rmse,
      
      Percent_RMSE_increase =
        100 * (permuted_rmse -
                 rf_original_rmse) /
        rf_original_rmse
      
    )
    
  })
}

set.seed(41919)

ml_rf_permutation_raw <- map_dfr(rf_fs4_predictors,
                                 
                                 calculate_permutation_importance,
                                 
                                 n_repeats = 30)

ml_rf_permutation_importance <-
  ml_rf_permutation_raw %>%
  
  group_by(Predictor) %>%
  
  summarise(
    N_repeats = n(),
    
    Mean_RMSE_increase =
      mean(RMSE_increase),
    
    SD_RMSE_increase =
      sd(RMSE_increase),
    
    Mean_percent_increase =
      mean(Percent_RMSE_increase),
    
    Lower_permutation_quantile =
      quantile(Percent_RMSE_increase, 0.025),
    
    Upper_permutation_quantile =
      quantile(Percent_RMSE_increase, 0.975),
    
    .groups = "drop"
    
  ) %>%
  
  arrange(desc(Mean_percent_increase)) %>%
  
  mutate(Rank = row_number())

p_ml_rf_permutation_importance <-
  ml_rf_permutation_importance %>%
  
  slice_head(n = 15) %>%
  
  ggplot(aes(x = Mean_percent_increase, y = fct_reorder(Predictor, Mean_percent_increase))) +
  
  geom_vline(xintercept = 0,
             linetype = "dashed",
             color = "grey50") +
  
  geom_errorbar(
    aes(xmin = Lower_permutation_quantile, xmax = Upper_permutation_quantile),
    orientation = "y",
    width = 0.2,
    color = "#21836E"
  ) +
  
  geom_point(size = 3.5, color = "#21836E") +
  
  labs(
    title = "Predictive Importance of Climate Variables",
    
    subtitle = paste(
      "Random Forest FS4:",
      "30 permutations per predictor in held-out counties"
    ),
    
    x = "Increase in testing RMSE after permutation (%)",
    
    y = NULL,
    
    caption = paste(
      "Error bars represent the 2.5th–97.5th",
      "percentiles across permutations."
    )
    
  ) +
  
  theme_minimal(base_size = 13) +
  
  theme(plot.title = element_text(face = "bold"),
        panel.grid.minor = element_blank())

p_ml_rf_permutation_importance

ml_rf_importance_comparison <-
  ml_rf_native_importance %>%
  
  dplyr::select(Predictor,
                Native_importance = Importance,
                Native_rank = Rank) %>%
  
  full_join(
    ml_rf_permutation_importance %>%
      
      dplyr::select(Predictor, Mean_percent_increase, Heldout_rank = Rank),
    
    by = "Predictor"
    
  ) %>%
  
  arrange(Heldout_rank)

ml_rf_importance_rank_correlation <-
  ml_rf_importance_comparison %>%
  
  filter(!is.na(Native_rank), !is.na(Heldout_rank)) %>%
  
  summarise(
    N_matched_predictors = n(),
    
    Spearman_r = cor(Native_rank, Heldout_rank, method = "spearman")
    
  )

ml_rf_importance_rank_correlation

write_csv(ml_rf_native_importance,
          "results/ml_rf_native_importance.csv")

write_csv(ml_rf_permutation_raw, "results/ml_rf_permutation_raw.csv")

write_csv(ml_rf_permutation_importance,
          "results/ml_rf_permutation_importance.csv")

write_csv(ml_rf_importance_comparison,
          "results/ml_rf_importance_comparison.csv")

write_csv(
  ml_rf_importance_rank_correlation,
  "results/ml_rf_importance_rank_correlation.csv"
)

ggsave(
  "figures/ml_rf_native_importance.png",
  p_ml_rf_native_importance,
  width = 12,
  height = 9,
  dpi = 300,
  bg = "white"
)

ggsave(
  "figures/ml_rf_permutation_importance.png",
  p_ml_rf_permutation_importance,
  width = 12,
  height = 9,
  dpi = 300,
  bg = "white"
)

library(ranger)

ml_train <- readRDS("processed_data/ml_train.rds")

ml_final_fits <- readRDS("models/ml_final_fits.rds")

ml_feature_sets <- readRDS("results/ml_feature_sets.rds")

rf_primary_fit <- ml_final_fits$Random_Forest$FS4

rf_fs4_predictors <- ml_feature_sets[["FS4"]]

pdp_predictors <- c("recent_temp",
                    "recent_precip",
                    "temp_change",
                    "precip_change")

ml_pdp_predictor_summary <- ml_train %>%
  
  dplyr::select(all_of(pdp_predictors)) %>%
  
  pivot_longer(everything(), names_to = "Predictor", values_to = "Value") %>%
  
  group_by(Predictor) %>%
  
  summarise(
    Minimum = min(Value),
    
    Q01 = quantile(Value, 0.01),
    
    Q05 = quantile(Value, 0.05),
    
    Mean = mean(Value),
    
    Median = median(Value),
    
    Q95 = quantile(Value, 0.95),
    
    Q99 = quantile(Value, 0.99),
    
    Maximum = max(Value),
    
    .groups = "drop"
    
  )

calculate_rf_pdp <- function(predictor, n_grid = 50) {
  predictor_grid <- seq(quantile(ml_train[[predictor]], 0.05),
                        
                        quantile(ml_train[[predictor]], 0.95),
                        
                        length.out = n_grid)
  
  map_dfr(predictor_grid, function(grid_value) {
    modified_data <- ml_train
    
    modified_data[[predictor]] <- grid_value
    
    pdp_predictions <- predict(rf_primary_fit, new_data = modified_data)$.pred
    
    tibble(
      Predictor = predictor,
      
      Climate_value = grid_value,
      
      Partial_dependence =
        mean(pdp_predictions),
      
      Prediction_SD =
        sd(pdp_predictions),
      
      N_reference_counties =
        length(pdp_predictions)
      
    )
    
  })
  
}

ml_rf_pdp <- map_dfr(pdp_predictors, calculate_rf_pdp, n_grid = 50)

ml_rf_pdp_summary <- ml_rf_pdp %>%
  
  group_by(Predictor) %>%
  
  summarise(
    Minimum_climate_value =
      min(Climate_value),
    
    Maximum_climate_value =
      max(Climate_value),
    
    Minimum_prediction =
      min(Partial_dependence),
    
    Maximum_prediction =
      max(Partial_dependence),
    
    Prediction_range =
      Maximum_prediction -
      Minimum_prediction,
    
    Climate_at_minimum =
      Climate_value[which.min(Partial_dependence)],
    
    Climate_at_maximum =
      Climate_value[which.max(Partial_dependence)],
    
    Endpoint_difference =
      last(Partial_dependence) -
      first(Partial_dependence),
    
    .groups = "drop"
    
  ) %>%
  
  arrange(desc(Prediction_range))

pdp_labels <- c(
  recent_temp =
    "Contemporary temperature (°C)",
  
  recent_precip =
    "Contemporary precipitation (mm/year)",
  
  temp_change =
    "Historical temperature change (°C)",
  
  precip_change =
    "Historical precipitation change (mm/year)"
  
)

ml_rf_pdp_plot_data <- ml_rf_pdp %>%
  
  mutate(Predictor_label = factor(unname(pdp_labels[Predictor]), levels = unname(pdp_labels)))

p_ml_rf_pdp <- ggplot(ml_rf_pdp_plot_data,
                      
                      aes(x = Climate_value, y = Partial_dependence)) +
  
  geom_line(color = "#21836E", linewidth = 1.2) +
  
  facet_wrap(~ Predictor_label, scales = "free_x", ncol = 2) +
  
  labs(
    title = "Random Forest Partial Dependence on Climate",
    
    subtitle = paste("Random Forest FS4:", "averaged over training counties"),
    
    x = NULL,
    
    y = "Mean predicted log(1 + incidence)",
    
    caption = paste(
      "Curves cover the 5th–95th percentiles",
      "of training predictor distributions.\n",
      "Relationships represent model behavior,",
      "not causal effects."
    )
    
  ) +
  
  theme_minimal(base_size = 13) +
  
  theme(
    plot.title = element_text(face = "bold"),
    
    strip.text = element_text(face = "bold", size = 11),
    
    panel.grid.minor = element_blank(),
    
    panel.spacing = grid::unit(1.5, "lines")
    
  )

p_ml_rf_pdp

ml_rf_pdp_centered <- ml_rf_pdp %>%
  
  group_by(Predictor) %>%
  
  mutate(
    Reference_value =
      median(ml_train[[first(Predictor)]]),
    
    Reference_prediction = approx(
      x = Climate_value,
      
      y = Partial_dependence,
      
      xout = first(Reference_value),
      
      rule = 2
      
    )$y,
    
    Centered_dependence =
      Partial_dependence -
      Reference_prediction
    
  ) %>%
  
  ungroup() %>%
  
  mutate(Predictor_label = factor(unname(pdp_labels[Predictor]), levels = unname(pdp_labels)))

p_ml_rf_pdp_centered <- ggplot(ml_rf_pdp_centered,
                               
                               aes(x = Climate_value, y = Centered_dependence)) +
  
  geom_hline(yintercept = 0,
             
             linetype = "dashed",
             
             color = "grey50") +
  
  geom_vline(aes(xintercept = Reference_value),
             
             linetype = "dotted",
             
             color = "grey50") +
  
  geom_line(color = "#21836E", linewidth = 1.2) +
  
  facet_wrap(~ Predictor_label, scales = "free_x", ncol = 2) +
  
  labs(
    title = "Relative Climate Relationships Learned by Random Forest",
    
    subtitle = "Partial dependence centered at training-median climate conditions",
    
    x = NULL,
    
    y = "Change in predicted log(1 + incidence)",
    
    caption = paste(
      "Vertical dotted lines represent",
      "training-median predictor values.\n",
      "Partial dependence is descriptive",
      "and does not establish causality."
    )
    
  ) +
  
  theme_minimal(base_size = 13) +
  
  theme(
    plot.title = element_text(face = "bold"),
    
    strip.text = element_text(face = "bold", size = 11),
    
    panel.grid.minor = element_blank(),
    
    panel.spacing = grid::unit(1.5, "lines")
    
  )

p_ml_rf_pdp_centered

write_csv(ml_pdp_predictor_summary,
          
          "results/ml_pdp_predictor_summary.csv")

write_csv(ml_rf_pdp, "results/ml_rf_pdp.csv")

write_csv(ml_rf_pdp_summary, "results/ml_rf_pdp_summary.csv")

write_csv(ml_rf_pdp_centered, "results/ml_rf_pdp_centered.csv")

ggsave(
  "figures/ml_rf_partial_dependence.png",
  
  p_ml_rf_pdp,
  
  width = 12,
  
  height = 9,
  
  dpi = 300,
  
  bg = "white"
  
)

ggsave(
  "figures/ml_rf_partial_dependence_centered.png",
  
  p_ml_rf_pdp_centered,
  
  width = 12,
  
  height = 9,
  
  dpi = 300,
  
  bg = "white"
  
)

readr::write_csv(ml_rf_permutation_importance, "results/ml_rf_permutation_importance.csv")
readr::write_csv(ml_rf_native_importance, "results/ml_rf_native_importance.csv")

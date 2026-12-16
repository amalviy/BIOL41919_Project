library(tidyverse)
library(tidymodels)

set.seed(123)

tidymodels_prefer()
ml_metrics <- yardstick::metric_set(yardstick::rmse, yardstick::mae, yardstick::rsq_trad)
linear_spec <- linear_reg() %>% set_engine("lm") %>% set_mode("regression")
tree_spec <- decision_tree(cost_complexity = tune(), tree_depth = tune(), min_n = tune()) %>%
  set_engine("rpart") %>% set_mode("regression")
rf_spec <- rand_forest(mtry = tune(), trees = 1000, min_n = tune()) %>%
  set_engine("ranger", importance = "none", num.threads = 2) %>% set_mode("regression")

ml_train <- readRDS("processed_data/ml_train.rds")

ml_folds <- readRDS("results/ml_folds.rds")

feature_sets <- readRDS("results/ml_feature_sets.rds")

ml_linear_recipes <- readRDS("results/ml_linear_recipes.rds")

ml_tree_recipes <- readRDS("results/ml_tree_recipes.rds")

ml_resample_control <- control_resamples(save_pred = TRUE,
                                         
                                         save_workflow = TRUE,
                                         
                                         verbose = FALSE)

ml_tune_control <- control_grid(save_pred = TRUE,
                                
                                save_workflow = TRUE,
                                
                                verbose = FALSE)

baseline_cv_predictions <- map2_dfr(ml_folds$splits, ml_folds$id, function(split, fold_id) {
  analysis_data <- analysis(split)
  
  assessment_data <- assessment(split)
  
  baseline_mean <- mean(analysis_data$log_incidence)
  
  assessment_data %>%
    dplyr::select(fips, state, county, incidence, log_incidence) %>%
    mutate(
      Fold = fold_id,
      
      Model = "Baseline",
      
      Feature_set = "None",
      
      .pred = baseline_mean
      
    )
})

baseline_fold_metrics <- baseline_cv_predictions %>%
  group_by(Fold) %>%
  ml_metrics(truth = log_incidence, estimate = .pred) %>%
  ungroup()

baseline_cv_summary <- baseline_fold_metrics %>%
  group_by(.metric) %>%
  summarise(
    Mean = mean(.estimate),
    
    SD = sd(.estimate),
    
    SE = sd(.estimate) / sqrt(n()),
    
    N_folds = n(),
    
    .groups = "drop"
    
  ) %>%
  mutate(Model = "Baseline", Feature_set = "None")

baseline_pooled_metrics <- baseline_cv_predictions %>%
  ml_metrics(truth = log_incidence, estimate = .pred)

baseline_pooled_metrics

write_csv(baseline_cv_predictions,
          "results/ml_baseline_cv_predictions.csv")

write_csv(baseline_fold_metrics,
          "results/ml_baseline_fold_metrics.csv")

write_csv(baseline_cv_summary, "results/ml_baseline_cv_summary.csv")

write_csv(baseline_pooled_metrics,
          "results/ml_baseline_pooled_metrics.csv")

ml_linear_workflows <- map(ml_linear_recipes, function(rec) {
  workflow() %>%
    
    add_recipe(rec) %>%
    
    add_model(linear_spec)
  
})

set.seed(123)

ml_linear_cv <- imap(ml_linear_workflows, function(wf, feature_name) {
  message("Training linear regression: ", feature_name)
  
  fit_resamples(wf,
                
                resamples = ml_folds,
                
                metrics = ml_metrics,
                
                control = ml_resample_control)
})


ml_linear_notes <- imap_dfr(ml_linear_cv, function(result, feature_name) {
  collect_notes(result) %>%
    
    mutate(Feature_set = feature_name)
})

ml_linear_cv_summary <- imap_dfr(ml_linear_cv, function(result, feature_name) {
  collect_metrics(result) %>%
    mutate(Model = "Linear Regression", Feature_set = feature_name)
}) %>%
  dplyr::select(Model, Feature_set, .metric, mean, n, std_err)

ml_linear_comparison <- ml_linear_cv_summary %>%
  
  dplyr::select(Feature_set, .metric, mean) %>%
  
  pivot_wider(names_from = .metric, values_from = mean) %>%
  
  arrange(rmse)

ml_linear_cv_predictions <- imap_dfr(ml_linear_cv, function(result, feature_name) {
  collect_predictions(result) %>%
    
    mutate(Model = "Linear Regression", Feature_set = feature_name)
}) %>%
  
  left_join(
    ml_train %>%
      
      mutate(.row = row_number()) %>%
      
      dplyr::select(.row, fips, state, county, incidence),
    
    by = ".row",
    
    relationship = "many-to-one"
    
  )

ml_linear_cv_predictions %>%
  group_by(Feature_set) %>%
  summarise(
    N_predictions = n(),
    
    Unique_counties = n_distinct(fips),
    
    Missing_predictions =
      sum(!is.finite(.pred)),
    
    .groups = "drop"
    
  )

saveRDS(ml_linear_workflows, "models/ml_linear_workflows.rds")

saveRDS(ml_linear_cv, "models/ml_linear_cv.rds")

write_csv(ml_linear_cv_summary, "results/ml_linear_cv_summary.csv")

write_csv(ml_linear_comparison, "results/ml_linear_comparison.csv")

write_csv(ml_linear_cv_predictions,
          
          "results/ml_linear_cv_predictions.csv")

write_csv(ml_linear_notes, "results/ml_linear_notes.csv")

ml_initial_comparison <- bind_rows(
  baseline_cv_summary %>%
    
    transmute(
      Model,
      
      Feature_set,
      
      .metric,
      
      mean = Mean,
      
      n = N_folds,
      
      std_err = SE
      
    ),
  
  ml_linear_cv_summary
  
)

baseline_rmse <- baseline_cv_summary %>%
  
  filter(.metric == "rmse") %>%
  
  pull(Mean)

ml_initial_rmse_comparison <- ml_initial_comparison %>%
  
  filter(.metric == "rmse") %>%
  
  mutate(
    RMSE_reduction = baseline_rmse - mean,
    
    Percent_improvement =
      100 * (baseline_rmse - mean) /
      baseline_rmse
    
  ) %>%
  
  arrange(mean)

p_ml_initial_rmse <- ml_initial_rmse_comparison %>%
  
  mutate(
    Model_label = if_else(Model == "Baseline", "Baseline", paste("Linear", Feature_set)),
    
    Model_label = fct_reorder(Model_label, mean, .desc = TRUE)
    
  ) %>%
  
  ggplot(aes(x = mean, y = Model_label, color = Model)) +
  
  geom_vline(xintercept = baseline_rmse,
             
             linetype = "dashed",
             
             color = "grey50") +
  
  geom_errorbar(
    aes(xmin = mean - std_err, xmax = mean + std_err),
    
    orientation = "y",
    
    width = 0.2
    
  ) +
  
  geom_point(size = 3.5) +
  
  scale_color_manual(values = c(
    "Baseline" = "grey50",
    
    "Linear Regression" = "#315F85"
    
  )) +
  
  labs(
    title = "Baseline and Climate-Based Regression Performance",
    
    subtitle = "Five-fold state-grouped cross-validation",
    
    x = "Mean cross-validation RMSE (log-incidence scale)",
    
    y = NULL,
    
    caption = paste(
      "Lower RMSE indicates better predictive performance.",
      
      "\nError bars represent ±1 cross-validation standard error."
      
    )
    
  ) +
  
  theme_minimal(base_size = 13) +
  
  theme(plot.title = element_text(face = "bold"),
        
        legend.position = "none")

p_ml_initial_rmse

ggsave(
  "figures/ml_baseline_linear_comparison.png",
  
  p_ml_initial_rmse,
  
  width = 10,
  
  height = 6,
  
  dpi = 300,
  
  bg = "white"
  
)

write_csv(ml_initial_comparison, "results/ml_initial_comparison.csv")

write_csv(ml_initial_rmse_comparison,
          
          "results/ml_initial_rmse_comparison.csv")

ml_linear_feature_improvement <- ml_linear_comparison %>%
  
  arrange(match(Feature_set, c("FS1", "FS2", "FS3", "FS4"))) %>%
  
  mutate(
    Previous_RMSE = dplyr::lag(rmse),
    
    Incremental_RMSE_reduction =
      Previous_RMSE - rmse,
    
    Incremental_percent_improvement =
      100 * Incremental_RMSE_reduction /
      Previous_RMSE,
    
    Improvement_over_FS1 =
      100 * (first(rmse) - rmse) /
      first(rmse)
    
  )

ml_linear_fold_metrics <- imap_dfr(ml_linear_cv, function(result, feature_name) {
  collect_metrics(result, summarize = FALSE) %>%
    
    mutate(Feature_set = feature_name)
})

ml_linear_paired_rmse <- ml_linear_fold_metrics %>%
  
  filter(.metric == "rmse") %>%
  
  dplyr::select(id, Feature_set, .estimate) %>%
  
  pivot_wider(names_from = Feature_set, values_from = .estimate) %>%
  
  mutate(
    FS2_improvement = FS1 - FS2,
    
    FS3_improvement = FS2 - FS3,
    
    FS4_improvement = FS3 - FS4,
    
    Total_improvement = FS1 - FS4
    
  )

write_csv(ml_linear_feature_improvement,
          
          "results/ml_linear_feature_improvement.csv")

write_csv(ml_linear_fold_metrics,
          
          "results/ml_linear_fold_metrics.csv")

write_csv(ml_linear_paired_rmse, "results/ml_linear_paired_rmse.csv")


ml_tree_workflows <- map(ml_tree_recipes, function(rec) {
  workflow() %>%
    add_recipe(rec) %>%
    add_model(tree_spec)
  
})

tree_grid <- expand_grid(
  cost_complexity = c(0.0001, 0.001, 0.005, 0.01, 0.05),
  
  tree_depth = c(2L, 4L, 6L, 10L, 15L),
  
  min_n = c(5L, 15L, 30L)
  
)

set.seed(123)

ml_tree_tuning <- imap(ml_tree_workflows, function(wf, feature_name) {
  message("Tuning decision tree: ", feature_name)
  
  result <- tune_grid(
    wf,
    
    resamples = ml_folds,
    
    grid = tree_grid,
    
    metrics = ml_metrics,
    
    control = ml_tune_control
    
  )
  
  saveRDS(result,
          
          paste0("models/ml_tree_tuning_", feature_name, ".rds"))
  
  result
  
})

saveRDS(ml_tree_tuning, "models/ml_tree_tuning.rds")

saveRDS(ml_tree_workflows, "models/ml_tree_workflows.rds")

write_csv(tree_grid, "results/ml_tree_tuning_grid.csv")

ml_tree_notes <- purrr::map_dfr(names(ml_tree_tuning), function(feature_name) {
  tune::collect_notes(ml_tree_tuning[[feature_name]]) %>%
    mutate(Feature_set = feature_name)
  
})

ml_tree_all_metrics <- imap_dfr(ml_tree_tuning, function(result, feature_name) {
  collect_metrics(result) %>%
    mutate(Feature_set = feature_name)
  
})

dim(ml_tree_all_metrics)

head(ml_tree_all_metrics)


ml_tree_best_params <- map(ml_tree_tuning, function(result) {
  collect_metrics(result) %>%
    
    filter(.metric == "rmse", n == 5, is.finite(mean)) %>%
    
    arrange(mean, tree_depth, desc(min_n), desc(cost_complexity)) %>%
    
    slice_head(n = 1) %>%
    
    dplyr::select(cost_complexity, tree_depth, min_n, .config)
  
})

ml_tree_best_params_table <- bind_rows(ml_tree_best_params, .id = "Feature_set")

ml_tree_cv_summary <- imap_dfr(ml_tree_tuning, function(result, feature_name) {
  best_config <-
    ml_tree_best_params[[feature_name]]$.config
  
  collect_metrics(result) %>%
    
    filter(.config == best_config) %>%
    
    mutate(Model = "Decision Tree", Feature_set = feature_name)
  
}) %>%
  
  dplyr::select(Model, Feature_set, .metric, mean, n, std_err)

ml_tree_comparison <- ml_tree_cv_summary %>%
  
  dplyr::select(Feature_set, .metric, mean) %>%
  
  pivot_wider(names_from = .metric, values_from = mean) %>%
  
  arrange(rmse)

ml_tree_cv_predictions <- imap_dfr(ml_tree_tuning, function(result, feature_name) {
  best_config <-
    ml_tree_best_params[[feature_name]]$.config
  
  collect_predictions(result) %>%
    
    filter(.config == best_config) %>%
    
    mutate(Model = "Decision Tree", Feature_set = feature_name)
  
}) %>%
  
  left_join(
    ml_train %>%
      
      mutate(.row = row_number()) %>%
      
      dplyr::select(.row, fips, state, county, incidence),
    
    by = ".row",
    
    relationship = "many-to-one"
    
  )

ml_tree_prediction_check <-
  ml_tree_cv_predictions %>%
  
  group_by(Feature_set) %>%
  
  summarise(
    N_predictions = n(),
    
    Unique_counties = n_distinct(fips),
    
    Missing_predictions =
      sum(!is.finite(.pred)),
    
    .groups = "drop"
    
  )

p_tree_tuning <- ml_tree_all_metrics %>%
  
  filter(.metric == "rmse", n == 5) %>%
  
  ggplot(aes(
    x = cost_complexity,
    
    y = mean,
    
    color = factor(tree_depth),
    
    group = factor(tree_depth)
    
  )) +
  
  geom_line() +
  
  geom_point(size = 1.5) +
  
  scale_x_log10() +
  
  facet_grid(Feature_set ~ min_n) +
  
  labs(
    title = "Decision Tree Hyperparameter Tuning",
    
    subtitle = "Five-fold state-grouped cross-validation",
    
    x = "Cost complexity",
    
    y = "Mean cross-validation RMSE",
    
    color = "Tree depth",
    
    caption = "Columns represent different minimum node sizes."
    
  ) +
  
  theme_minimal(base_size = 12) +
  
  theme(plot.title = element_text(face = "bold"),
        legend.position = "bottom")

p_tree_tuning

ggsave(
  "figures/ml_tree_hyperparameter_tuning.png",
  
  p_tree_tuning,
  
  width = 13,
  
  height = 11,
  
  dpi = 300,
  
  bg = "white"
  
)

saveRDS(ml_tree_best_params, "models/ml_tree_best_params.rds")

write_csv(ml_tree_best_params_table,
          "results/ml_tree_best_params.csv")

write_csv(ml_tree_all_metrics, "results/ml_tree_all_metrics.csv")

write_csv(ml_tree_cv_summary, "results/ml_tree_cv_summary.csv")

write_csv(ml_tree_comparison, "results/ml_tree_comparison.csv")

write_csv(ml_tree_cv_predictions,
          "results/ml_tree_cv_predictions.csv")

write_csv(ml_tree_notes %>% dplyr::select(-any_of("trace")),
          "results/ml_tree_notes.csv")

ml_rf_workflows <- map(ml_tree_recipes, function(rec) {
  workflow() %>%
    add_recipe(rec) %>%
    add_model(rf_spec)
  
})

names(ml_rf_workflows)

rf_mtry_values <- list(
  FS1 = c(1L, 2L),
  
  FS2 = c(1L, 2L, 3L, 4L),
  
  FS3 = c(2L, 3L, 4L, 6L, 9L, 12L),
  
  FS4 = c(2L, 4L, 6L, 8L, 12L, 16L, 24L, 32L)
  
)

rf_grids <- map(rf_mtry_values, function(mtry_values) {
  expand_grid(mtry = mtry_values, min_n = c(5L, 15L, 30L))
  
})

map_int(rf_grids, nrow)

set.seed(123)

ml_rf_tuning <- imap(ml_rf_workflows, function(wf, feature_name) {
  output_file <- paste0("models/ml_rf_tuning_", feature_name, ".rds")
  
  if (file.exists(output_file)) {
    message("Loading completed random forest: ", feature_name)
    
    return(readRDS(output_file))
    
  }
  
  message("Tuning random forest: ", feature_name)
  
  set.seed(123 + match(feature_name, names(feature_sets)))
  
  result <- tune_grid(
    wf,
    
    resamples = ml_folds,
    
    grid = rf_grids[[feature_name]],
    
    metrics = ml_metrics,
    
    control = ml_tune_control
    
  )
  
  saveRDS(result, output_file)
  
  result
  
})

saveRDS(ml_rf_tuning, "models/ml_rf_tuning.rds")

saveRDS(ml_rf_workflows, "models/ml_rf_workflows.rds")

saveRDS(rf_grids, "models/ml_rf_grids.rds")

ml_rf_notes <- purrr::map_dfr(names(ml_rf_tuning), function(feature_name) {
  tune::collect_notes(ml_rf_tuning[[feature_name]]) %>%
    
    mutate(Feature_set = feature_name)
  
})

ml_rf_all_metrics <- imap_dfr(ml_rf_tuning, function(result, feature_name) {
  collect_metrics(result) %>%
    
    mutate(Feature_set = feature_name)
  
})

ml_rf_best_params <- map(ml_rf_tuning, function(result) {
  collect_metrics(result) %>%
    
    filter(.metric == "rmse", n == 5, is.finite(mean)) %>%
    
    arrange(mean, desc(min_n), mtry) %>%
    
    slice_head(n = 1) %>%
    
    dplyr::select(mtry, min_n, .config)
  
})

ml_rf_best_params_table <- bind_rows(ml_rf_best_params, .id = "Feature_set")

ml_rf_cv_summary <- imap_dfr(ml_rf_tuning, function(result, feature_name) {
  best_config <-
    ml_rf_best_params[[feature_name]]$.config
  
  collect_metrics(result) %>%
    
    filter(.config == best_config) %>%
    
    mutate(Model = "Random Forest", Feature_set = feature_name)
  
}) %>%
  
  dplyr::select(Model, Feature_set, .metric, mean, n, std_err)

ml_rf_comparison <- ml_rf_cv_summary %>%
  
  dplyr::select(Feature_set, .metric, mean) %>%
  
  pivot_wider(names_from = .metric, values_from = mean) %>%
  
  arrange(rmse)

ml_rf_cv_predictions <- imap_dfr(ml_rf_tuning, function(result, feature_name) {
  best_config <-
    ml_rf_best_params[[feature_name]]$.config
  
  collect_predictions(result) %>%
    
    filter(.config == best_config) %>%
    
    mutate(Model = "Random Forest", Feature_set = feature_name)
  
}) %>%
  
  left_join(
    ml_train %>%
      
      mutate(.row = row_number()) %>%
      
      dplyr::select(.row, fips, state, county, incidence),
    
    by = ".row",
    
    relationship = "many-to-one"
    
  )

dim(ml_rf_cv_predictions)


ml_rf_prediction_check <-
  ml_rf_cv_predictions %>%
  
  group_by(Feature_set) %>%
  
  summarise(
    N_predictions = n(),
    
    Unique_counties = n_distinct(fips),
    
    Missing_predictions =
      sum(!is.finite(.pred)),
    
    .groups = "drop"
    
  )

p_rf_tuning <- ml_rf_all_metrics %>%
  
  filter(.metric == "rmse", n == 5) %>%
  
  ggplot(aes(
    x = mtry,
    
    y = mean,
    
    color = factor(min_n),
    
    group = factor(min_n)
    
  )) +
  
  geom_line(linewidth = 0.8) +
  
  geom_point(size = 2.5) +
  
  facet_wrap(~ Feature_set, scales = "free_x", ncol = 2) +
  
  labs(
    title = "Random Forest Hyperparameter Tuning",
    
    subtitle = "1,000 trees per forest; state-grouped cross-validation",
    
    x = "Candidate predictors per split (mtry)",
    
    y = "Mean cross-validation RMSE",
    
    color = "Minimum node size"
    
  ) +
  
  theme_minimal(base_size = 13) +
  
  theme(plot.title = element_text(face = "bold"),
        
        legend.position = "bottom")

p_rf_tuning

ggsave(
  "figures/ml_rf_hyperparameter_tuning.png",
  
  p_rf_tuning,
  
  width = 12,
  
  height = 8,
  
  dpi = 300,
  
  bg = "white"
  
)

saveRDS(ml_rf_best_params, "models/ml_rf_best_params.rds")

write_csv(ml_rf_best_params_table, "results/ml_rf_best_params.csv")

write_csv(ml_rf_all_metrics, "results/ml_rf_all_metrics.csv")

write_csv(ml_rf_cv_summary, "results/ml_rf_cv_summary.csv")

write_csv(ml_rf_comparison, "results/ml_rf_comparison.csv")

write_csv(ml_rf_cv_predictions, "results/ml_rf_cv_predictions.csv")

write_csv(ml_rf_notes %>% dplyr::select(-any_of("trace")),
          "results/ml_rf_notes.csv")



ml_all_cv_summary <- bind_rows(ml_initial_comparison, ml_tree_cv_summary, ml_rf_cv_summary)

ml_all_model_comparison <- ml_all_cv_summary %>%
  
  dplyr::select(Model, Feature_set, .metric, mean) %>%
  
  pivot_wider(names_from = .metric, values_from = mean) %>%
  
  mutate(RMSE_improvement_percent =
           
           100 * (baseline_rmse - rmse) /
           baseline_rmse) %>%
  
  arrange(rmse) %>%
  
  mutate(Rank = row_number(), .before = 1)

ml_all_cv_predictions <- bind_rows(
  baseline_cv_predictions %>%
    dplyr::select(
      Model,
      Feature_set,
      Fold,
      fips,
      state,
      county,
      incidence,
      log_incidence,
      .pred
    ),
  
  ml_linear_cv_predictions %>%
    rename(Fold = id) %>%
    dplyr::select(
      Model,
      Feature_set,
      Fold,
      fips,
      state,
      county,
      incidence,
      log_incidence,
      .pred
    ),
  
  ml_tree_cv_predictions %>%
    rename(Fold = id) %>%
    dplyr::select(
      Model,
      Feature_set,
      Fold,
      fips,
      state,
      county,
      incidence,
      log_incidence,
      .pred
    ),
  
  ml_rf_cv_predictions %>%
    rename(Fold = id) %>%
    dplyr::select(
      Model,
      Feature_set,
      Fold,
      fips,
      state,
      county,
      incidence,
      log_incidence,
      .pred
    )
  
) %>%
  mutate(
    Model_label = if_else(Model == "Baseline", "Baseline", paste(Model, Feature_set)),
    
    Residual = log_incidence - .pred,
    
    Absolute_error = abs(Residual),
    
    Squared_error = Residual^2
  )

ml_all_prediction_check <- ml_all_cv_predictions %>%
  group_by(Model, Feature_set) %>%
  summarise(
    N_predictions = n(),
    
    Unique_counties = n_distinct(fips),
    
    N_folds = n_distinct(Fold),
    
    Nonfinite_predictions =
      sum(!is.finite(.pred)),
    
    .groups = "drop"
    
  )

ml_pooled_cv_metrics <- ml_all_cv_predictions %>%
  group_by(Model, Feature_set, Model_label) %>%
  ml_metrics(truth = log_incidence, estimate = .pred) %>%
  ungroup()

ml_pooled_cv_comparison <- ml_pooled_cv_metrics %>%
  dplyr::select(Model, Feature_set, Model_label, .metric, .estimate) %>%
  pivot_wider(names_from = .metric, values_from = .estimate) %>%
  arrange(rmse)

ml_cv_final_comparison <- ml_all_model_comparison %>%
  
  rename(
    Mean_fold_RMSE = rmse,
    Mean_fold_MAE = mae,
    Mean_fold_R2 = rsq_trad
  ) %>%
  
  left_join(
    ml_pooled_cv_comparison %>%
      dplyr::select(
        Model,
        Feature_set,
        Pooled_RMSE = rmse,
        Pooled_MAE = mae,
        Pooled_R2 = rsq_trad
      ),
    
    by = c("Model", "Feature_set"),
    
    relationship = "one-to-one"
    
  ) %>%
  
  arrange(Mean_fold_RMSE)

ml_all_fold_metrics <- ml_all_cv_predictions %>%
  group_by(Model, Feature_set, Model_label, Fold) %>%
  ml_metrics(truth = log_incidence, estimate = .pred) %>%
  ungroup()

ml_fold_rmse_comparison <- ml_all_fold_metrics %>%
  filter(.metric == "rmse") %>%
  dplyr::select(Model_label, Fold, .estimate) %>%
  pivot_wider(names_from = Fold, values_from = .estimate)

ml_top_model_paired_comparison <- ml_all_fold_metrics %>%
  
  filter(
    .metric == "rmse",
    Feature_set == "FS4",
    Model %in% c("Linear Regression", "Random Forest")
  ) %>%
  
  dplyr::select(Fold, Model, .estimate) %>%
  
  pivot_wider(names_from = Model, values_from = .estimate) %>%
  
  mutate(
    RF_improvement =
      `Linear Regression` - `Random Forest`,
    
    RF_percent_improvement =
      100 * RF_improvement / `Linear Regression`,
    
    Better_model = case_when(
      RF_improvement > 0 ~ "Random Forest",
      
      RF_improvement < 0 ~ "Linear Regression",
      
      TRUE ~ "Tie"
      
    )
    
  )

ml_feature_set_improvement <- ml_all_model_comparison %>%
  
  filter(Model != "Baseline") %>%
  
  group_by(Model) %>%
  
  arrange(match(Feature_set, c("FS1", "FS2", "FS3", "FS4")), .by_group = TRUE) %>%
  
  mutate(
    Previous_RMSE = dplyr::lag(rmse),
    
    Incremental_RMSE_reduction =
      Previous_RMSE - rmse,
    
    Incremental_percent_improvement =
      100 * Incremental_RMSE_reduction /
      Previous_RMSE,
    
    Improvement_over_FS1 =
      100 * (first(rmse) - rmse) /
      first(rmse)
    
  ) %>%
  
  ungroup()

p_ml_all_comparison <- ml_all_cv_summary %>%
  
  filter(.metric == "rmse") %>%
  
  mutate(
    Model_label = if_else(Model == "Baseline", "Baseline", paste(Model, Feature_set)),
    
    Model_label = fct_reorder(Model_label, mean, .desc = TRUE)
    
  ) %>%
  
  ggplot(aes(x = mean, y = Model_label, color = Model)) +
  
  geom_vline(xintercept = baseline_rmse,
             linetype = "dashed",
             color = "grey50") +
  
  geom_errorbar(
    aes(xmin = mean - std_err, xmax = mean + std_err),
    orientation = "y",
    width = 0.2
  ) +
  
  geom_point(size = 3.5) +
  
  scale_color_manual(
    values = c(
      "Baseline" = "grey50",
      "Linear Regression" = "#315F85",
      "Decision Tree" = "#D39A42",
      "Random Forest" = "#26846B"
    )
  ) +
  
  labs(
    title = "Predictive Performance of Climate-Based Models",
    
    subtitle = "Five-fold state-grouped cross-validation",
    
    x = "Mean cross-validation RMSE (log-incidence scale)",
    
    y = NULL,
    
    color = "Model",
    
    caption = paste(
      "Lower RMSE indicates better predictive performance.",
      "\nError bars represent ±1 cross-validation standard error."
    )
    
  ) +
  
  theme_minimal(base_size = 13) +
  
  theme(plot.title = element_text(face = "bold"),
        
        legend.position = "bottom")

p_ml_all_comparison

ggsave(
  "figures/ml_all_model_comparison.png",
  p_ml_all_comparison,
  width = 12,
  height = 8,
  dpi = 300,
  bg = "white"
)

ml_model_order <- ml_all_cv_predictions %>%
  distinct(Model, Feature_set, Model_label) %>%
  left_join(
    ml_all_model_comparison %>%
      dplyr::select(Model, Feature_set, Rank),
    by = c("Model", "Feature_set")
  ) %>%
  arrange(desc(Rank)) %>%
  pull(Model_label)

p_ml_fold_heatmap <- ml_all_fold_metrics %>%
  
  filter(.metric == "rmse") %>%
  
  mutate(Model_label = factor(Model_label, levels = ml_model_order)) %>%
  
  ggplot(aes(x = Fold, y = Model_label, fill = .estimate)) +
  
  geom_tile(color = "white", linewidth = 0.8) +
  
  geom_text(aes(label = sprintf("%.2f", .estimate)), size = 3.5) +
  
  scale_fill_gradientn(colors = c("#78B99B", "#FFFFFF", "#D47B6C")) +
  
  labs(
    title = "Geographic Variation in Predictive Performance",
    
    subtitle = "RMSE across state-grouped assessment folds",
    
    x = "Assessment fold",
    
    y = NULL,
    
    fill = "RMSE"
    
  ) +
  
  theme_minimal(base_size = 12) +
  
  theme(
    plot.title = element_text(face = "bold"),
    
    panel.grid = element_blank(),
    
    legend.position = "right"
    
  )

p_ml_fold_heatmap

ggsave(
  "figures/ml_geographic_fold_performance.png",
  p_ml_fold_heatmap,
  width = 11,
  height = 8,
  dpi = 300,
  bg = "white"
)


write_csv(ml_all_cv_predictions, "results/ml_all_cv_predictions.csv")

write_csv(ml_all_prediction_check,
          "results/ml_all_prediction_check.csv")

write_csv(ml_pooled_cv_metrics, "results/ml_pooled_cv_metrics.csv")

write_csv(ml_pooled_cv_comparison,
          "results/ml_pooled_cv_comparison.csv")

write_csv(ml_cv_final_comparison,
          "results/ml_cv_final_comparison.csv")

write_csv(ml_all_fold_metrics, "results/ml_all_fold_metrics.csv")

write_csv(ml_fold_rmse_comparison,
          "results/ml_fold_rmse_comparison.csv")

write_csv(ml_top_model_paired_comparison,
          "results/ml_top_model_paired_comparison.csv")

write_csv(ml_feature_set_improvement,
          "results/ml_feature_set_improvement.csv")

ml_best_by_algorithm <- ml_all_model_comparison %>%
  
  filter(Model != "Baseline") %>%
  
  group_by(Model) %>%
  
  slice_min(order_by = rmse,
            n = 1,
            with_ties = FALSE) %>%
  
  ungroup() %>%
  
  arrange(rmse)

ml_primary_model <- ml_all_model_comparison %>%
  slice_min(order_by = rmse,
            n = 1,
            with_ties = FALSE)

ml_primary_model

write_csv(ml_primary_model, "results/ml_primary_model.csv")

write_csv(ml_best_by_algorithm, "results/ml_best_by_algorithm.csv")

ml_tree_final_workflows <- imap(ml_tree_workflows, function(wf, feature_name) {
  selected_parameters <-
    ml_tree_best_params[[feature_name]] %>%
    
    dplyr::select(cost_complexity, tree_depth, min_n)
  
  finalize_workflow(wf, selected_parameters)
  
})

ml_tree_final_workflows[["FS2"]]

ml_rf_final_workflows <- imap(ml_rf_workflows, function(wf, feature_name) {
  selected_parameters <-
    ml_rf_best_params[[feature_name]] %>%
    
    dplyr::select(mtry, min_n)
  
  final_wf <- finalize_workflow(wf, selected_parameters)
  
  final_spec <- extract_spec_parsnip(final_wf) %>%
    
    set_engine("ranger", importance = "permutation", num.threads = 2)
  
  update_model(final_wf, final_spec)
  
})

ml_rf_final_workflows[["FS4"]]

set.seed(123)

ml_linear_final_fits <- imap(ml_linear_workflows, function(wf, feature_name) {
  message("Final linear regression: ", feature_name)
  
  fit(wf, data = ml_train)
  
})

names(ml_linear_final_fits)

set.seed(123)

ml_tree_final_fits <- imap(ml_tree_final_workflows, function(wf, feature_name) {
  message("Final decision tree: ", feature_name)
  
  fit(wf, data = ml_train)
  
})

names(ml_tree_final_fits)

set.seed(123)

ml_rf_final_fits <- imap(ml_rf_final_workflows, function(wf, feature_name) {
  message("Final random forest: ", feature_name)
  
  set.seed(1000 + match(feature_name, names(feature_sets)))
  
  fit(wf, data = ml_train)
  
})

names(ml_rf_final_fits)

ml_final_fits <- list(
  Linear_Regression = ml_linear_final_fits,
  
  Decision_Tree = ml_tree_final_fits,
  
  Random_Forest = ml_rf_final_fits
  
)

map_int(ml_final_fits, length)

ml_final_baseline <- mean(ml_train$log_incidence)


ml_final_fit_check <- imap_dfr(ml_final_fits, function(model_list, model_name) {
  imap_dfr(model_list, function(fitted_model, feature_name) {
    predictions <- predict(fitted_model, new_data = ml_train %>%
                             slice_head(n = 20))
    
    tibble(
      Model = model_name,
      
      Feature_set = feature_name,
      
      N_predictions = nrow(predictions),
      
      Nonfinite_predictions =
        sum(!is.finite(predictions$.pred))
      
    )
    
  })
  
})

rf_fs4_engine <- extract_fit_engine(ml_rf_final_fits[["FS4"]])

saveRDS(ml_linear_workflows, "models/ml_linear_final_workflows.rds")

saveRDS(ml_tree_final_workflows,
        "models/ml_tree_final_workflows.rds")

saveRDS(ml_rf_final_workflows, "models/ml_rf_final_workflows.rds")

saveRDS(ml_primary_model, "models/ml_primary_model.rds")

saveRDS(ml_best_by_algorithm, "models/ml_best_by_algorithm.rds")

write_csv(ml_final_fit_check, "results/ml_final_fit_check.csv")

ml_modeling_decisions <- tibble(
  Decision = c(
    "Outcome",
    "Primary selection metric",
    "Secondary metrics",
    "Cross-validation",
    "Training counties",
    "Testing counties",
    "Candidate configurations",
    "Primary selected model",
    "Primary feature set",
    "Random forest trees",
    "Variable importance",
    "Testing data access"
  ),
  
  Value = c(
    "log1p(recorded histoplasmosis incidence)",
    "Mean fold RMSE",
    "MAE and traditional R-squared",
    "Five-fold state-grouped cross-validation",
    "2479",
    "625",
    "13 including baseline",
    ml_primary_model$Model,
    ml_primary_model$Feature_set,
    "1000",
    "Training-based permutation importance",
    "Not used during ML tuning or fitting"
  )
  
)

write_csv(ml_modeling_decisions, "results/ml_modeling_decisions.csv")

p_ml_feature_improvement <- ml_all_model_comparison %>%
  
  filter(Model != "Baseline") %>%
  
  mutate(Feature_set = factor(Feature_set, levels = c("FS1", "FS2", "FS3", "FS4"))) %>%
  
  ggplot(aes(
    x = Feature_set,
    y = rmse,
    color = Model,
    group = Model
  )) +
  
  geom_hline(yintercept = baseline_rmse,
             linetype = "dashed",
             color = "grey50") +
  
  geom_line(linewidth = 1.1) +
  
  geom_point(size = 3.5) +
  
  scale_color_manual(
    values = c(
      "Linear Regression" = "#315F85",
      "Decision Tree" = "#D39A42",
      "Random Forest" = "#26846B"
    )
  ) +
  
  scale_x_discrete(
    labels = c(
      "FS1\nContemporary",
      "FS2\nHistorical change",
      "FS3\nAntecedent",
      "FS4\nComprehensive"
    )
  ) +
  
  labs(
    title = "Predictive Value of Additional Climate Information",
    
    subtitle = "Comparison across three modeling algorithms",
    
    x = "Climate predictor set",
    
    y = "Mean cross-validation RMSE",
    
    color = "Model",
    
    caption = "Dashed line represents baseline performance."
    
  ) +
  
  theme_minimal(base_size = 13) +
  
  theme(plot.title = element_text(face = "bold"),
        legend.position = "bottom")

p_ml_feature_improvement

ggsave(
  "figures/ml_feature_set_improvement.png",
  p_ml_feature_improvement,
  width = 11,
  height = 7,
  dpi = 300,
  bg = "white"
)

saveRDS(ml_final_baseline, "models/ml_final_baseline.rds")

saveRDS(ml_linear_final_fits, "models/ml_linear_final_fits.rds")

saveRDS(ml_tree_final_fits, "models/ml_tree_final_fits.rds")

saveRDS(ml_rf_final_fits, "models/ml_rf_final_fits.rds")

saveRDS(ml_final_fits, "models/ml_final_fits.rds")
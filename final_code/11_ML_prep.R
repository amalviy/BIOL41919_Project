library(tidyverse)
library(tidymodels)
library(sf)
library(spdep)

set.seed(123)

spatial_antecedent_data <- readRDS("processed_data/spatial_antecedent_data.rds")

histo_spatial <- readRDS("processed_data/histoplasmosis_spatial.rds")

queen_weights <- readRDS("results/queen_weights.rds")

climate_annual <- read_csv(
  "processed_data/climate_annual_1971_2016.csv",
  col_types = cols(county_code = col_character()),
  show_col_types = FALSE
)

previous_spatial_results <- read_csv("results/spatial_antecedent_final_comparison.csv",
                                     show_col_types = FALSE)


features_FS1 <- c("recent_temp", "recent_precip")

features_FS2 <- c(features_FS1, "temp_change", "precip_change")

features_FS3 <- c(
  features_FS2,
  
  "diff1_temp",
  "diff1_precip",
  
  "diff3_temp",
  "diff3_precip",
  
  "diff5_temp",
  "diff5_precip",
  
  "diff10_temp",
  "diff10_precip"
)

features_FS4 <- c(
  features_FS3,
  
  "recent_summer_temp",
  "recent_winter_temp",
  "recent_summer_precip",
  "recent_winter_precip",
  
  "summer_temp_change",
  "winter_temp_change",
  "summer_precip_change",
  "winter_precip_change",
  
  "recent_temp_variability",
  "recent_precip_variability",
  "historical_temp_variability",
  "historical_precip_variability",
  
  "recent_favorable_months",
  "recent_favorable_precip",
  
  "favorable_months_change",
  "favorable_precip_change",
  
  "prior5_favorable_months",
  "prior5_favorable_precip",
  
  "prior10_favorable_months",
  "prior10_favorable_precip"
)

feature_sets <- list(
  FS1 = features_FS1,
  FS2 = features_FS2,
  FS3 = features_FS3,
  FS4 = features_FS4
)

feature_set_summary <- tibble(
  Feature_set = names(feature_sets),
  
  N_predictors = lengths(feature_sets),
  
  Description = c(
    "Contemporary climate",
    "Contemporary and historical change",
    "Contemporary and antecedent climate",
    "Comprehensive climate predictors"
  )
)

print(feature_set_summary, width = Inf)

all_ml_predictors <- unique(unlist(feature_sets, use.names = FALSE))

missing_predictors <- setdiff(all_ml_predictors, colnames(spatial_antecedent_data))

missing_predictors


sapply(feature_sets, function(x)
  sum(duplicated(x)))

ml_data <- spatial_antecedent_data

if (inherits(ml_data, "sf")) {
  ml_data <- sf::st_drop_geometry(ml_data)
  
}

ml_data <- ml_data %>%
  as_tibble() %>%
  dplyr::select(fips,
                state,
                county,
                incidence,
                log_incidence,
                all_of(all_ml_predictors)) %>%
  mutate(
    fips = as.character(fips),
    state = as.character(state),
    county = as.character(county)
  )

ml_data %>%
  summarise(
    N_counties = n(),
    
    Unique_FIPS = n_distinct(fips),
    
    Duplicate_FIPS = sum(duplicated(fips)),
    
    N_states = n_distinct(state),
    
    Missing_FIPS = sum(is.na(fips)),
    
    Missing_state = sum(is.na(state)),
    
    Missing_county = sum(is.na(county))
  ) %>%
  print(width = Inf)

ml_missing_summary <- ml_data %>%
  summarise(across(all_of(
    c("incidence", "log_incidence", all_ml_predictors)
  ), ~ sum(!is.finite(.x)))) %>%
  pivot_longer(everything(), names_to = "Variable", values_to = "Missing_or_nonfinite") %>%
  arrange(desc(Missing_or_nonfinite))

print(ml_missing_summary, n = Inf)

ml_predictor_summary <- ml_data %>%
  dplyr::select(all_of(all_ml_predictors)) %>%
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
    
    Unique_values = n_distinct(Value),
    
    .groups = "drop"
  )

print(ml_predictor_summary, n = Inf, width = Inf)

zero_variance_predictors <-
  ml_predictor_summary %>%
  filter(SD == 0 |
           Unique_values <= 1)

zero_variance_predictors

state_group_summary <- ml_data %>%
  group_by(state) %>%
  summarise(N_counties = n(), .groups = "drop") %>%
  arrange(desc(N_counties))

print(state_group_summary, n = Inf)

state_group_summary %>%
  summarise(
    N_groups = n(),
    
    Total_counties = sum(N_counties),
    
    Mean_group_size = mean(N_counties),
    
    Median_group_size = median(N_counties),
    
    Smallest_group = min(N_counties),
    
    Largest_group = max(N_counties)
  )

p_state_group_sizes <- state_group_summary %>%
  ggplot(aes(x = N_counties, y = fct_reorder(state, N_counties))) +
  geom_col(fill = "#315F85", width = 0.75) +
  labs(
    title = "County Distribution Across Geographic Groups",
    subtitle = "State-level groups for machine learning partitioning",
    x = "Number of counties",
    y = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold"))

p_state_group_sizes

ggsave(
  "figures/ml_state_group_sizes.png",
  p_state_group_sizes,
  width = 9,
  height = 12,
  dpi = 300,
  bg = "white"
)

saveRDS(ml_data, "processed_data/ml_data.rds")

write_csv(ml_data, "processed_data/ml_data.csv")

saveRDS(feature_sets, "results/ml_feature_sets.rds")

write_csv(feature_set_summary, "results/ml_feature_set_summary.csv")

write_csv(ml_predictor_summary, "results/ml_predictor_summary.csv")

write_csv(ml_missing_summary, "results/ml_missing_summary.csv")

write_csv(state_group_summary, "results/ml_state_group_summary.csv")


set.seed(123)

ml_split <- group_initial_split(ml_data, group = state, prop = 0.80)

ml_train <- training(ml_split)

ml_test <- testing(ml_split)

dim(ml_train)
dim(ml_test)

ml_split_summary <- tibble(
  Dataset = c("Training", "Testing"),
  
  N_counties = c(nrow(ml_train), nrow(ml_test)),
  
  N_states = c(n_distinct(ml_train$state), n_distinct(ml_test$state)),
  
  Percent_counties = c(
    nrow(ml_train) / nrow(ml_data) * 100,
    nrow(ml_test) / nrow(ml_data) * 100
  )
)

print(ml_split_summary, width = Inf)

training_states <- sort(unique(ml_train$state))

testing_states <- sort(unique(ml_test$state))

training_states

testing_states

overlapping_states <- intersect(ml_train$state, ml_test$state)

overlapping_counties <- intersect(ml_train$fips, ml_test$fips)

overlapping_states

overlapping_counties

ml_partition_lookup <- bind_rows(
  ml_train %>%
    dplyr::select(fips, state, county) %>%
    mutate(Partition = "Training"),
  
  ml_test %>%
    dplyr::select(fips, state, county) %>%
    mutate(Partition = "Testing")
  
)

ml_partition_lookup %>%
  count(Partition)

write_csv(ml_partition_lookup, "results/ml_partition_lookup.csv")

neighbor_fips <- as.character(attr(queen_weights$neighbours, "region.id"))

partition_ordered <- ml_partition_lookup$Partition[match(neighbor_fips, ml_partition_lookup$fips)]

cross_partition_neighbors <- map_int(seq_along(queen_weights$neighbours), function(i) {
  neighbor_indices <-
    queen_weights$neighbours[[i]]
  
  neighbor_indices <-
    neighbor_indices[neighbor_indices > 0]
  
  sum(partition_ordered[neighbor_indices] !=
        partition_ordered[i])
})

ml_boundary_summary <- tibble(Partition = partition_ordered, Cross_partition_neighbors =
                                cross_partition_neighbors) %>%
  group_by(Partition) %>%
  summarise(
    N_counties = n(),
    
    Counties_with_cross_partition_neighbors =
      sum(Cross_partition_neighbors > 0),
    
    Percent_boundary_counties =
      mean(Cross_partition_neighbors > 0) * 100,
    
    .groups = "drop"
  )

print(ml_boundary_summary, width = Inf)

set.seed(123)

ml_folds <- group_vfold_cv(ml_train,
                           group = state,
                           v = 5,
                           balance = "observations")

ml_folds

ml_fold_summary <- map2_dfr(ml_folds$splits, ml_folds$id, function(split, fold_id) {
  analysis_data <- analysis(split)
  
  assessment_data <- assessment(split)
  
  tibble(
    Fold = fold_id,
    
    Analysis_counties = nrow(analysis_data),
    
    Assessment_counties = nrow(assessment_data),
    
    Analysis_states =
      n_distinct(analysis_data$state),
    
    Assessment_states =
      n_distinct(assessment_data$state),
    
    Overlapping_states = length(intersect(
      analysis_data$state, assessment_data$state
    )),
    
    Overlapping_counties = length(intersect(
      analysis_data$fips, assessment_data$fips
    ))
  )
})

print(ml_fold_summary, n = Inf, width = Inf)

cv_test_overlap <- map_int(ml_folds$splits, function(split) {
  cv_counties <- union(analysis(split)$fips, assessment(split)$fips)
  
  length(intersect(cv_counties, ml_test$fips))
})

cv_test_overlap

ml_fold_lookup <- map2_dfr(ml_folds$splits, ml_folds$id, function(split, fold_id) {
  assessment(split) %>%
    dplyr::select(fips, state, county) %>%
    mutate(Fold = fold_id)
})

ml_fold_lookup %>%
  count(Fold)

write_csv(ml_fold_lookup, "results/ml_fold_lookup.csv")

ml_geometry <- histo_spatial %>%
  mutate(fips = as.character(fips)) %>%
  dplyr::select(fips) %>%
  filter(fips %in% ml_data$fips)


ml_partition_map_data <- ml_geometry %>%
  left_join(ml_partition_lookup, by = "fips", relationship = "one-to-one")


p_ml_partition <- ggplot(ml_partition_map_data) +
  geom_sf(aes(fill = Partition), color = NA) +
  scale_fill_manual(values = c("Training" = "#315F85", "Testing" = "#E3A34F")) +
  coord_sf(crs = 5070, datum = NA) +
  labs(
    title = "Geographic Training and Testing Partitions",
    subtitle = "State-grouped partitioning of 3,104 counties",
    fill = "Dataset",
    caption = paste(
      "Entire states are assigned exclusively",
      "to training or testing."
    )
  ) +
  theme_void(base_size = 13) +
  theme(plot.title = element_text(face = "bold"),
        legend.position = "bottom")

p_ml_partition

ggsave(
  "figures/ml_geographic_partition.png",
  p_ml_partition,
  width = 12,
  height = 8,
  dpi = 300,
  bg = "white"
)


ml_cv_map_data <- ml_geometry %>%
  left_join(
    ml_fold_lookup %>%
      dplyr::select(fips, Fold),
    by = "fips",
    relationship = "one-to-one"
  ) %>%
  mutate(Fold = replace_na(Fold, "Held-out test"),
         
         Fold = factor(Fold, levels = c(ml_folds$id, "Held-out test")))

p_ml_cv <- ggplot(ml_cv_map_data) +
  geom_sf(aes(fill = Fold), color = NA) +
  scale_fill_manual(values = setNames(
    c("#4477AA", "#EE6677", "#228833", "#CCBB44", "#AA3377", "grey85"),
    c(ml_folds$id, "Held-out test")
  )) +
  coord_sf(crs = 5070, datum = NA) +
  labs(
    title = "Geographically Grouped Cross-Validation",
    subtitle = "Five assessment folds within the training dataset",
    fill = "Assessment fold",
    caption = "Grey counties are reserved for final test evaluation."
  ) +
  theme_void(base_size = 13) +
  theme(plot.title = element_text(face = "bold"),
        legend.position = "bottom")

p_ml_cv

ggsave(
  "figures/ml_geographic_cv_folds.png",
  p_ml_cv,
  width = 12,
  height = 8,
  dpi = 300,
  bg = "white"
)

make_linear_recipe <- function(features) {
  model_formula <- reformulate(termlabels = features, response = "log_incidence")
  
  recipe(model_formula, data = ml_train) %>%
    
    step_zv(all_predictors()) %>%
    
    step_corr(all_numeric_predictors(),-recent_temp,-recent_precip,
              threshold = 0.90) %>%
    
    step_normalize(all_numeric_predictors()) %>%
    
    step_mutate(recent_temp_sq = recent_temp^2,
                
                recent_precip_sq = recent_precip^2) %>%
    
    step_lincomb(all_numeric_predictors())
}

make_tree_recipe <- function(features) {
  model_formula <- reformulate(termlabels = features, response = "log_incidence")
  
  recipe(model_formula, data = ml_train) %>%
    
    step_zv(all_predictors())
}

ml_linear_recipes <- map(feature_sets, make_linear_recipe)

ml_tree_recipes <- map(feature_sets, make_tree_recipe)

names(ml_linear_recipes)

names(ml_tree_recipes)

ml_linear_recipes[["FS4"]]

ml_tree_recipes[["FS4"]]

ml_recipe_validation <- imap_dfr(ml_linear_recipes, function(rec, feature_name) {
  prepared_recipe <- prep(rec, training = ml_train)
  
  processed_data <- juice(prepared_recipe)
  
  tibble(
    Feature_set = feature_name,
    
    Recipe_type = "Linear",
    
    N_rows = nrow(processed_data),
    
    N_predictors =
      ncol(processed_data) - 1,
    
    Missing_values =
      sum(is.na(processed_data))
  )
}) %>%
  
  bind_rows(imap_dfr(ml_tree_recipes, function(rec, feature_name) {
    prepared_recipe <- prep(rec, training = ml_train)
    
    processed_data <- juice(prepared_recipe)
    
    tibble(
      Feature_set = feature_name,
      
      Recipe_type = "Tree",
      
      N_rows = nrow(processed_data),
      
      N_predictors =
        ncol(processed_data) - 1,
      
      Missing_values =
        sum(is.na(processed_data))
    )
  }))

print(ml_recipe_validation, n = Inf, width = Inf)

saveRDS(ml_split, "results/ml_split.rds")

saveRDS(ml_train, "processed_data/ml_train.rds")

saveRDS(ml_test, "processed_data/ml_test.rds")

saveRDS(ml_folds, "results/ml_folds.rds")

saveRDS(ml_linear_recipes, "results/ml_linear_recipes.rds")

saveRDS(ml_tree_recipes, "results/ml_tree_recipes.rds")

saveRDS(feature_sets, "results/ml_feature_sets.rds")

write_csv(ml_split_summary, "results/ml_split_summary.csv")

write_csv(ml_fold_summary, "results/ml_fold_summary.csv")

write_csv(ml_recipe_validation, "results/ml_recipe_validation.csv")

write_csv(ml_boundary_summary, "results/ml_boundary_summary.csv")

ml_all_recipes <- c(setNames(ml_linear_recipes, paste0("Linear_", names(ml_linear_recipes))),
                    
                    setNames(ml_tree_recipes, paste0("Tree_", names(ml_tree_recipes))))

ml_fold_recipe_validation <- imap_dfr(ml_all_recipes, function(rec, recipe_name) {
  map2_dfr(ml_folds$splits, ml_folds$id, function(split, fold_id) {
    analysis_data <- analysis(split)
    
    assessment_data <- assessment(split)
    
    prepared_recipe <- prep(rec, training = analysis_data)
    
    processed_analysis <- juice(prepared_recipe)
    
    processed_assessment <- bake(prepared_recipe, new_data = assessment_data)
    
    tibble(
      Recipe = recipe_name,
      
      Fold = fold_id,
      
      Analysis_rows =
        nrow(processed_analysis),
      
      Assessment_rows =
        nrow(processed_assessment),
      
      N_predictors =
        ncol(processed_analysis) - 1,
      
      Analysis_nonfinite = sum(!is.finite(as.matrix(
        processed_analysis
      ))),
      
      Assessment_nonfinite = sum(!is.finite(as.matrix(
        processed_assessment
      )))
      
    )
  })
})

print(ml_fold_recipe_validation, n = Inf, width = Inf)

ml_recipe_stability <- ml_fold_recipe_validation %>%
  group_by(Recipe) %>%
  summarise(
    N_folds = n(),
    
    Minimum_predictors = min(N_predictors),
    
    Maximum_predictors = max(N_predictors),
    
    Analysis_nonfinite =
      sum(Analysis_nonfinite),
    
    Assessment_nonfinite =
      sum(Assessment_nonfinite),
    
    .groups = "drop"
    
  )

print(ml_recipe_stability, n = Inf, width = Inf)

ml_linear_correlation_check <- imap_dfr(ml_linear_recipes, function(rec, feature_name) {
  prepared_recipe <- prep(rec, training = ml_train)
  
  predictor_data <- juice(prepared_recipe, all_predictors())
  
  correlation_matrix <- cor(predictor_data)
  
  diag(correlation_matrix) <- 0
  
  tibble(
    Feature_set = feature_name,
    
    Maximum_absolute_correlation =
      max(abs(correlation_matrix)),
    
    Pairs_above_0.90 =
      sum(abs(correlation_matrix) > 0.90) / 2,
    
    Matrix_rank = qr(cbind(1, as.matrix(predictor_data)))$rank,
    
    Expected_rank =
      ncol(predictor_data) + 1
    
  )
})

print(ml_linear_correlation_check, width = Inf)


write_csv(ml_fold_recipe_validation,
          "results/ml_fold_recipe_validation.csv")

write_csv(ml_recipe_stability, "results/ml_recipe_stability.csv")

write_csv(ml_linear_correlation_check,
          "results/ml_linear_correlation_check.csv")


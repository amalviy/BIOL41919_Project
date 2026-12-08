library(tidyverse)
library(sf)
library(tigris)
library(spdep)
library(spatialreg)

options(tigris_use_cache = TRUE)

dir.create("figures", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)
dir.create("processed_data", showWarnings = FALSE)

spatial_data <- read_csv(
  "processed_data/temporal_analysis_data.csv",
  col_types = cols(fips = col_character(), county_code = col_character())
)

logistic_final <- readRDS("results/logistic_final.rds")

gamma_final <- readRDS("results/gamma_final.rds")

spatial_data %>%
  summarise(
    n_counties = n(),
    unique_fips = n_distinct(fips),
    missing_fips = sum(is.na(fips)),
    duplicate_fips = sum(duplicated(fips)),
    n_states = n_distinct(state),
    missing_incidence = sum(is.na(incidence)),
    missing_predictions = sum(is.na(predicted_two_part)),
    missing_residuals = sum(is.na(residual_two_part))
  )

us_counties <- tigris::counties(
  cb = TRUE,
  year = 2016,
  resolution = "500k",
  class = "sf"
)

unmatched_spatial <- spatial_data %>%
  anti_join(us_counties %>%
              st_drop_geometry(), by = c("fips" = "GEOID")) %>%
  dplyr::select(fips, state, county)

unmatched_spatial %>%
  print(n = Inf)

nrow(unmatched_spatial)
spatial_matching_summary <- tibble(
  Total_counties = nrow(spatial_data),
  
  Matched_counties =
    nrow(spatial_data) - nrow(unmatched_spatial),
  
  Unmatched_counties = nrow(unmatched_spatial),
  
  Percent_matched =
    100 * Matched_counties / Total_counties
)

spatial_matching_summary
us_counties %>%
  st_drop_geometry() %>%
  count(GEOID) %>%
  filter(n > 1)

histo_sf <- us_counties %>%
  inner_join(spatial_data,
             by = c("GEOID" = "fips"),
             relationship = "one-to-one") %>%
  rename(fips = GEOID) %>%
  arrange(fips)

histo_sf %>%
  st_drop_geometry() %>%
  summarise(
    n_counties = n(),
    unique_fips = n_distinct(fips),
    n_states = n_distinct(state),
    missing_incidence = sum(is.na(incidence)),
    missing_predictions = sum(is.na(predicted_two_part)),
    missing_residuals = sum(is.na(residual_two_part))
  ) %>%
  print(width = Inf)

geometry_summary <- tibble(
  Total_geometries = nrow(histo_sf),
  Valid_geometries = sum(st_is_valid(histo_sf), na.rm = TRUE),
  Invalid_geometries = sum(!st_is_valid(histo_sf), na.rm = TRUE),
  Empty_geometries = sum(st_is_empty(histo_sf)),
  Unknown_validity = sum(is.na(st_is_valid(histo_sf)))
)

geometry_summary

histo_sf <- histo_sf %>%
  st_make_valid()

table(st_is_valid(histo_sf))

sum(st_is_empty(histo_sf))

histo_conus <- histo_sf %>%
  filter(!state %in% c("Alaska", "Hawaii")) %>%
  st_transform(crs = 5070) %>%
  st_make_valid() %>%
  arrange(fips)

spatial_sample_summary <- tibble(
  Dataset = c("Nationwide", "Contiguous United States"),
  Counties = c(nrow(histo_sf), nrow(histo_conus)),
  States = c(n_distinct(histo_sf$state), n_distinct(histo_conus$state))
)

spatial_sample_summary

st_crs(histo_conus)

table(st_is_valid(histo_conus))

queen_nb <- poly2nb(histo_conus, queen = TRUE, row.names = histo_conus$fips)

summary(queen_nb)

histo_conus <- histo_conus %>%
  mutate(n_neighbors = card(queen_nb))

neighbor_summary <- histo_conus %>%
  st_drop_geometry() %>%
  summarise(
    Total_counties = n(),
    Minimum_neighbors = min(n_neighbors),
    Maximum_neighbors = max(n_neighbors),
    Mean_neighbors = mean(n_neighbors),
    Median_neighbors = median(n_neighbors),
    SD_neighbors = sd(n_neighbors),
    Isolated_counties = sum(n_neighbors == 0)
  )

neighbor_summary %>%
  print(width = Inf)

table(histo_conus$n_neighbors)

isolated_counties <- histo_conus %>%
  filter(n_neighbors == 0) %>%
  st_drop_geometry() %>%
  dplyr::select(fips, state, county, incidence, n_neighbors)

isolated_counties %>%
  print(n = Inf)

queen_components <- n.comp.nb(queen_nb)

queen_components$nc

table(queen_components$comp.id)

p_neighbors <- ggplot(histo_conus %>% st_drop_geometry(), aes(x = n_neighbors)) +
  geom_histogram(
    binwidth = 1,
    boundary = -0.5,
    fill = "steelblue",
    color = "white"
  ) +
  scale_x_continuous(breaks = seq(0, max(histo_conus$n_neighbors), by = 1)) +
  labs(
    title = "Distribution of County Neighbors",
    subtitle = "Queen contiguity — contiguous United States",
    x = "Number of neighboring counties",
    y = "Number of counties"
  ) +
  theme_minimal()

p_neighbors

ggsave(
  "figures/spatial_neighbor_distribution.png",
  p_neighbors,
  width = 8,
  height = 5,
  dpi = 300
)

county_centroids <- st_point_on_surface(st_geometry(histo_conus))

county_coords <- st_coordinates(county_centroids)

plot(
  st_geometry(histo_conus),
  col = "grey95",
  border = "grey75",
  lwd = 0.3,
  main = "County Spatial Neighborhood Network"
)

plot(
  queen_nb,
  coords = county_coords,
  add = TRUE,
  col = adjustcolor("steelblue", alpha.f = 0.5),
  lwd = 0.5,
  pch = 19,
  cex = 0.2
)

png(
  "figures/queen_neighborhood_network.png",
  width = 3000,
  height = 2000,
  res = 300
)

plot(
  st_geometry(histo_conus),
  col = "grey95",
  border = "grey75",
  lwd = 0.3,
  main = "County Spatial Neighborhood Network"
)

plot(
  queen_nb,
  coords = county_coords,
  add = TRUE,
  col = adjustcolor("steelblue", alpha.f = 0.5),
  lwd = 0.5,
  pch = 19,
  cex = 0.2
)

p_incidence_map <- ggplot(histo_conus) +
  geom_sf(aes(fill = incidence), color = NA) +
  scale_fill_viridis_c(
    option = "magma",
    trans = "sqrt",
    name = "Incidence",
    labels = scales::label_comma()
  ) +
  labs(
    title = "Geographic Distribution of Histoplasmosis",
    subtitle = "Medicare beneficiaries aged 65+, 2007–2016",
    caption = paste(
      "Incidence per 100,000 person-years.",
      "Recorded zeros may include suppressed case counts."
    )
  ) +
  theme_void() +
  theme(
    legend.position = "right",
    plot.title = element_text(face = "bold", size = 16),
    plot.subtitle = element_text(size = 12)
  )

p_incidence_map

ggsave(
  "figures/spatial_observed_incidence.png",
  p_incidence_map,
  width = 12,
  height = 8,
  dpi = 300
)

neighbor_summary %>%
  as_tibble() %>%
  print(width = Inf)

isolated_counties %>%
  as_tibble() %>%
  print(n = Inf)

sort(unique(histo_conus$state))

histo_conus %>%
  st_drop_geometry() %>%
  distinct(STATEFP, state) %>%
  arrange(STATEFP)

histo_spatial <- histo_conus %>%
  filter(n_neighbors > 0) %>%
  arrange(fips)

queen_nb_final <- poly2nb(histo_spatial, queen = TRUE, row.names = histo_spatial$fips)

queen_weights <- nb2listw(queen_nb_final, style = "W", zero.policy = FALSE)

summary(queen_weights)

summary(sapply(queen_weights$weights, sum))


moran_incidence <- moran.test(
  histo_spatial$incidence,
  queen_weights,
  alternative = "greater",
  randomisation = TRUE
)

moran_incidence

set.seed(123)

moran_incidence_mc <- moran.mc(histo_spatial$incidence,
                               queen_weights,
                               nsim = 9999,
                               alternative = "greater")

moran_incidence_mc

plot(moran_incidence_mc, main = "Permutation Test for Spatial Autocorrelation")

histo_spatial %>%
  st_drop_geometry() %>%
  as_tibble() %>%
  summarise(
    Missing_predictions = sum(is.na(predicted_two_part)),
    Missing_residuals = sum(is.na(residual_two_part)),
    Nonfinite_residuals = sum(!is.finite(residual_two_part)),
    Mean_residual = mean(residual_two_part),
    SD_residual = sd(residual_two_part)
  )

moran_residuals <- moran.test(
  histo_spatial$residual_two_part,
  queen_weights,
  alternative = "greater",
  randomisation = TRUE
)

moran_residuals

set.seed(123)

moran_residuals_mc <- moran.mc(
  histo_spatial$residual_two_part,
  queen_weights,
  nsim = 9999,
  alternative = "greater"
)

moran_residuals_mc


spatial_variables <- c(
  "incidence",
  "predicted_two_part",
  "residual_two_part",
  "recent_temp",
  "recent_precip",
  "historical_temp",
  "historical_precip",
  "temp_change",
  "precip_change",
  "recent_favorable_months",
  "recent_favorable_precip",
  "favorable_months_change",
  "favorable_precip_change"
)

moran_summary <- map_dfr(spatial_variables, function(variable) {
  test <- moran.test(histo_spatial[[variable]],
                     queen_weights,
                     alternative = "greater",
                     randomisation = TRUE)
  
  tibble(
    Variable = variable,
    Moran_I = unname(test$estimate[1]),
    Expected_I = unname(test$estimate[2]),
    Variance = unname(test$estimate[3]),
    Z_score = unname(test$statistic),
    P_value = test$p.value
  )
}) %>%
  mutate(Adjusted_P = p.adjust(P_value, method = "BH")) %>%
  arrange(desc(Moran_I))

moran_summary %>%
  print(n = Inf, width = Inf)

write_csv(moran_summary, "results/global_moran_summary.csv")

p_moran_comparison <- moran_summary %>%
  mutate(
    Variable = str_replace_all(Variable, "_", " "),
    
    Variable = str_to_sentence(Variable),
    
    Variable = fct_reorder(Variable, Moran_I),
    
    Category = case_when(
      Variable == "Incidence" ~ "Observed incidence",
      Variable == "Predicted two part" ~ "Model prediction",
      Variable == "Residual two part" ~ "Model residual",
      TRUE ~ "Climate predictor"
    )
  ) %>%
  ggplot(aes(x = Moran_I, y = Variable, fill = Category)) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = -1 / (nrow(histo_spatial) - 1), linetype = "dashed") +
  geom_text(aes(label = round(Moran_I, 3)), hjust = -0.15, size = 3.5) +
  scale_fill_manual(
    values = c(
      "Observed incidence" = "firebrick",
      "Model prediction" = "darkgreen",
      "Model residual" = "darkorange",
      "Climate predictor" = "steelblue"
    )
  ) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  labs(
    title = "Spatial Autocorrelation of Histoplasmosis and Climate",
    subtitle = "Global Moran's I using queen contiguity",
    x = "Moran's I",
    y = NULL,
    fill = NULL
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

p_moran_comparison

ggsave(
  "figures/global_moran_comparison.png",
  p_moran_comparison,
  width = 10,
  height = 7,
  dpi = 300
)

library(patchwork)
incidence_limits <- range(c(histo_conus$incidence, histo_conus$predicted_two_part),
                          na.rm = TRUE)

incidence_limits

us_states_conus <- tigris::states(
  cb = TRUE,
  year = 2016,
  resolution = "500k",
  class = "sf"
) %>%
  filter(!STATEFP %in% c("02", "15", "60", "66", "69", "72", "78")) %>%
  st_transform(st_crs(histo_conus))

nrow(us_states_conus)

st_crs(us_states_conus) == st_crs(histo_conus)

ggplot(us_states_conus) +
  geom_sf(fill = "grey95", color = "grey50") +
  theme_void()


p_observed <- ggplot(histo_conus) +
  geom_sf(aes(fill = incidence), color = NA) +
  geom_sf(
    data = us_states_conus,
    fill = NA,
    color = "grey50",
    linewidth = 0.15
  ) +
  scale_fill_viridis_c(
    option = "magma",
    begin = 0.12,
    trans = "sqrt",
    limits = incidence_limits,
    name = "Incidence",
    labels = scales::label_comma()
  ) +
  labs(title = "Observed incidence") +
  theme_void()

p_predicted <- ggplot(histo_conus) +
  geom_sf(aes(fill = predicted_two_part), color = NA) +
  geom_sf(
    data = us_states_conus,
    fill = NA,
    color = "grey50",
    linewidth = 0.15
  ) +
  scale_fill_viridis_c(
    option = "magma",
    begin = 0.12,
    trans = "sqrt",
    limits = incidence_limits,
    name = "Incidence",
    labels = scales::label_comma()
  ) +
  labs(title = "Predicted incidence") +
  theme_void()

p_spatial_comparison <-
  (p_observed | p_predicted) +
  plot_layout(guides = "collect") +
  plot_annotation(title = "Observed and Predicted Histoplasmosis Incidence",
                  subtitle = "Two-part logistic-Gamma regression, 2007–2016",
                  caption = "Incidence per 100,000 person-years.") &
  theme(legend.position = "bottom",
        plot.background = element_rect(fill = "white", color = NA))

p_spatial_comparison

ggsave(
  "figures/spatial_observed_predicted.png",
  p_spatial_comparison,
  width = 14,
  height = 6,
  dpi = 300,
  bg = "white"
)

summary(histo_conus$residual_two_part)

quantile(histo_conus$residual_two_part,
         probs = c(0, 0.01, 0.05, 0.5, 0.95, 0.99, 1))

residual_limit <- quantile(abs(histo_conus$residual_two_part),
                           probs = 0.98,
                           na.rm = TRUE)

residual_limit

p_spatial_residuals <- ggplot(histo_conus) +
  geom_sf(aes(fill = residual_two_part), color = NA) +
  geom_sf(
    data = us_states_conus,
    fill = NA,
    color = "grey50",
    linewidth = 0.15
  ) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "#F7F7F7",
    high = "#B2182B",
    midpoint = 0,
    limits = c(-residual_limit, residual_limit),
    oob = scales::squish,
    name = "Residual",
    labels = scales::label_comma()
  ) +
  labs(
    title = "Spatial Distribution of Model Residuals",
    subtitle = "Two-part logistic-Gamma regression",
    caption = paste(
      "Red: underprediction. Blue: overprediction.",
      "Color limits based on the 98th percentile",
      "of absolute residuals."
    )
  ) +
  theme_void() +
  theme(
    legend.position = "right",
    plot.title = element_text(face = "bold", size = 16),
    plot.subtitle = element_text(size = 12)
  )

p_spatial_residuals

ggsave(
  "figures/spatial_residuals.png",
  p_spatial_residuals,
  width = 12,
  height = 8,
  dpi = 300,
  bg = "white"
)

histo_spatial <- histo_spatial %>%
  mutate(
    incidence_z = as.numeric(scale(incidence)),
    
    residual_z = as.numeric(scale(residual_two_part)),
    
    lag_incidence_z = lag.listw(queen_weights, incidence_z),
    
    lag_residual_z = lag.listw(queen_weights, residual_z)
  )

p_moran_incidence <- ggplot(histo_spatial %>% st_drop_geometry(),
                            aes(x = incidence_z, y = lag_incidence_z)) +
  geom_point(alpha = 0.3, color = "steelblue") +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_smooth(
    method = "lm",
    formula = y ~ x,
    se = FALSE,
    color = "firebrick"
  ) +
  labs(
    title = "Observed incidence",
    subtitle = "Moran's I = 0.731",
    x = "Standardized incidence",
    y = "Spatially lagged incidence"
  ) +
  theme_minimal()
p_moran_residuals <- ggplot(histo_spatial %>% st_drop_geometry(),
                            aes(x = residual_z, y = lag_residual_z)) +
  geom_point(alpha = 0.3, color = "steelblue") +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_smooth(
    method = "lm",
    formula = y ~ x,
    se = FALSE,
    color = "firebrick"
  ) +
  labs(
    title = "Model residuals",
    subtitle = "Moran's I = 0.566",
    x = "Standardized residual",
    y = "Spatially lagged residual"
  ) +
  theme_minimal()

p_moran_scatterplots <-
  (p_moran_incidence | p_moran_residuals) +
  plot_annotation(title = "Moran Scatterplots", subtitle = "Spatial autocorrelation before and after climate modeling")

p_moran_scatterplots

ggsave(
  "figures/moran_scatterplots.png",
  p_moran_scatterplots,
  width = 12,
  height = 6,
  dpi = 300,
  bg = "white"
)

set.seed(123)

local_incidence <- localmoran_perm(
  histo_spatial$incidence,
  queen_weights,
  nsim = 9999,
  alternative = "two.sided",
  iseed = 123
)

set.seed(123)

local_residuals <- localmoran_perm(
  histo_spatial$residual_two_part,
  queen_weights,
  nsim = 9999,
  alternative = "two.sided",
  iseed = 123
)


histo_spatial <- histo_spatial %>%
  mutate(
    local_I_incidence = local_incidence[, "Ii"],
    
    local_I_residual = local_residuals[, "Ii"],
    
    local_p_incidence =
      local_incidence[, "Pr(z != E(Ii)) Sim"],
    
    local_p_residual =
      local_residuals[, "Pr(z != E(Ii)) Sim"],
    
    local_padj_incidence = p.adjust(local_p_incidence, method = "BH"),
    
    local_padj_residual = p.adjust(local_p_residual, method = "BH")
  )

histo_spatial %>%
  st_drop_geometry() %>%
  as_tibble() %>%
  summarise(
    Significant_incidence =
      sum(local_padj_incidence < 0.05),
    
    Significant_residuals =
      sum(local_padj_residual < 0.05),
    
    Missing_incidence_p =
      sum(is.na(local_p_incidence)),
    
    Missing_residual_p =
      sum(is.na(local_p_residual))
  )

histo_spatial <- histo_spatial %>%
  mutate(
    incidence_cluster = case_when(
      local_padj_incidence >= 0.05 ~ "Not significant",
      
      incidence_z > 0 &
        lag_incidence_z > 0 ~ "High-High",
      
      incidence_z < 0 &
        lag_incidence_z < 0 ~ "Low-Low",
      
      incidence_z > 0 &
        lag_incidence_z < 0 ~ "High-Low",
      
      incidence_z < 0 &
        lag_incidence_z > 0 ~ "Low-High",
      
      TRUE ~ "Unclassified"
    ),
    
    residual_cluster = case_when(
      local_padj_residual >= 0.05 ~ "Not significant",
      
      residual_z > 0 &
        lag_residual_z > 0 ~ "High-High",
      
      residual_z < 0 &
        lag_residual_z < 0 ~ "Low-Low",
      
      residual_z > 0 &
        lag_residual_z < 0 ~ "High-Low",
      
      residual_z < 0 &
        lag_residual_z > 0 ~ "Low-High",
      
      TRUE ~ "Unclassified"
    )
  )
table(histo_spatial$incidence_cluster)

table(histo_spatial$residual_cluster)

lisa_summary <- histo_spatial %>%
  st_drop_geometry() %>%
  as_tibble() %>%
  dplyr::select(incidence_cluster, residual_cluster) %>%
  pivot_longer(everything(), names_to = "Variable", values_to = "Cluster") %>%
  count(Variable, Cluster) %>%
  group_by(Variable) %>%
  mutate(Percent = 100 * n / sum(n)) %>%
  ungroup()

lisa_summary

cluster_colors <- c(
  "High-High" = "#B2182B",
  "Low-Low" = "#2166AC",
  "High-Low" = "#EF8A62",
  "Low-High" = "#67A9CF",
  "Not significant" = "grey90",
  "Unclassified" = "grey60"
)

p_lisa_incidence <- ggplot(histo_spatial) +
  geom_sf(aes(fill = incidence_cluster), color = NA) +
  geom_sf(
    data = us_states_conus,
    fill = NA,
    color = "grey50",
    linewidth = 0.15
  ) +
  scale_fill_manual(values = cluster_colors,
                    name = "Spatial cluster",
                    breaks = names(cluster_colors)) +
  labs(title = "Local Spatial Clusters of Histoplasmosis",
       subtitle = "Local Moran's I — observed incidence",
       caption = "Benjamini–Hochberg adjusted permutation p < 0.05.") +
  theme_void() +
  theme(legend.position = "bottom",
        plot.title = element_text(face = "bold", size = 16))

p_lisa_incidence

ggsave(
  "figures/lisa_incidence.png",
  p_lisa_incidence,
  width = 12,
  height = 8,
  dpi = 300,
  bg = "white"
)

p_lisa_residuals <- ggplot(histo_spatial) +
  geom_sf(aes(fill = residual_cluster), color = NA) +
  geom_sf(
    data = us_states_conus,
    fill = NA,
    color = "grey50",
    linewidth = 0.15
  ) +
  scale_fill_manual(values = cluster_colors,
                    name = "Spatial cluster",
                    breaks = names(cluster_colors)) +
  labs(
    title = "Local Spatial Clusters of Model Residuals",
    subtitle = "Two-part logistic-Gamma regression",
    caption = paste(
      "Benjamini–Hochberg adjusted permutation p < 0.05.",
      "Exploratory residual diagnostic."
    )
  ) +
  theme_void() +
  theme(legend.position = "bottom",
        plot.title = element_text(face = "bold", size = 16))

p_lisa_residuals

ggsave(
  "figures/lisa_residuals.png",
  p_lisa_residuals,
  width = 12,
  height = 8,
  dpi = 300,
  bg = "white"
)

write_csv(lisa_summary, "results/lisa_cluster_summary.csv")

write_csv(histo_spatial %>%
            st_drop_geometry(),
          "processed_data/spatial_analysis_data.csv")

saveRDS(histo_spatial, "processed_data/histoplasmosis_spatial.rds")

saveRDS(queen_nb_final, "results/queen_neighbors.rds")

saveRDS(queen_weights, "results/queen_weights.rds")

install.packages("spatialreg")
library(tidyverse)
library(sf)
library(spdep)
library(spatialreg)
library(broom)

spatial_reg_data <- histo_spatial %>%
  st_drop_geometry() %>%
  mutate(log_incidence = log1p(incidence))

spatial_reg_data %>%
  dplyr::select(log_incidence, temp_c, precip_c, temp_change, precip_change) %>%
  summary()

spatial_reg_data %>%
  dplyr::select(log_incidence, temp_c, precip_c, temp_change, precip_change) %>%
  summarise(across(everything(), ~ sum(!is.finite(.x))))

spatial_formula <- log_incidence ~
  temp_c + I(temp_c^2) +
  precip_c + I(precip_c^2) +
  temp_change + I(temp_change^2) +
  precip_change + I(precip_change^2)

spatial_ols <- lm(spatial_formula, data = spatial_reg_data)

summary(spatial_ols)

AIC(spatial_ols)

moran_ols <- lm.morantest(spatial_ols, queen_weights, zero.policy = TRUE)

moran_ols

spatial_diagnostics <- lm.RStests(spatial_ols,
                                  queen_weights,
                                  test = "all",
                                  zero.policy = TRUE)

summary(spatial_diagnostics)
spatial_sem <- spatialreg::errorsarlm(
  spatial_formula,
  data = spatial_reg_data,
  listw = queen_weights,
  method = "Matrix",
  zero.policy = TRUE
)

summary(spatial_sem)

AIC(spatial_sem)
spatial_sem$lambda

spatial_sar <- lagsarlm(
  spatial_formula,
  data = spatial_reg_data,
  listw = queen_weights,
  method = "Matrix",
  zero.policy = TRUE
)

summary(spatial_sar)

AIC(spatial_sar)
spatial_sar$rho

spatial_sdem <- errorsarlm(
  spatial_formula,
  data = spatial_reg_data,
  listw = queen_weights,
  Durbin = TRUE,
  method = "Matrix",
  zero.policy = TRUE
)

summary(spatial_sdem)

AIC(spatial_sdem)

spatial_models <- list(
  OLS = spatial_ols,
  SEM = spatial_sem,
  SAR = spatial_sar,
  SDEM = spatial_sdem
)


spatial_model_comparison <- imap_dfr(spatial_models, function(model, model_name) {
  tibble(
    Model = model_name,
    
    N = length(residuals(model)),
    
    AIC = AIC(model),
    
    BIC = BIC(model),
    
    Log_likelihood =
      as.numeric(logLik(model))
  )
  
}) %>%
  mutate(Delta_AIC = AIC - min(AIC),
         Delta_BIC = BIC - min(BIC)) %>%
  arrange(AIC)

spatial_model_comparison

p_spatial_aic <- spatial_model_comparison %>%
  ggplot(aes(x = fct_reorder(Model, Delta_AIC), y = Delta_AIC)) +
  geom_col(fill = "steelblue", width = 0.7) +
  geom_text(aes(label = round(Delta_AIC, 1)), hjust = -0.15) +
  coord_flip() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(
    title = "Comparison of Spatial Regression Models",
    subtitle = "Log-transformed histoplasmosis incidence",
    x = "Model",
    y = expression(Delta * AIC)
  ) +
  theme_minimal()

p_spatial_aic

ggsave(
  "figures/spatial_model_aic.png",
  p_spatial_aic,
  width = 8,
  height = 5,
  dpi = 300,
  bg = "white"
)

set.seed(123)

spatial_residual_comparison <- imap_dfr(spatial_models, function(model, model_name) {
  model_residuals <- residuals(model)
  
  moran_result <- moran.mc(
    model_residuals,
    queen_weights,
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

spatial_residual_comparison

spatial_model_comparison <-
  spatial_model_comparison %>%
  left_join(spatial_residual_comparison, by = "Model")

spatial_model_comparison %>%
  print(width = Inf)

p_spatial_residual_moran <-
  spatial_residual_comparison %>%
  mutate(Model = factor(Model, levels = c("OLS", "SEM", "SAR", "SDEM"))) %>%
  ggplot(aes(x = Model, y = Moran_I, fill = Model)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_text(aes(
    label = round(Moran_I, 3),
    vjust = if_else(Moran_I >= 0, -0.5, 1.5)
  )) +
  scale_fill_manual(
    values = c(
      "OLS" = "firebrick",
      "SEM" = "steelblue",
      "SAR" = "darkorange",
      "SDEM" = "darkgreen"
    )
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.15, 0.15))) +
  labs(
    title = "Residual Spatial Autocorrelation",
    subtitle = "Comparison of nonspatial and spatial regression models",
    x = "Regression model",
    y = "Residual Moran's I"
  ) +
  theme_minimal() +
  theme(legend.position = "none")

p_spatial_residual_moran

ggsave(
  "figures/spatial_model_residual_moran.png",
  p_spatial_residual_moran,
  width = 8,
  height = 5,
  dpi = 300,
  bg = "white"
)

ols_coefficients <- as.data.frame(coef(summary(spatial_ols))) %>%
  rownames_to_column("Term") %>%
  as_tibble()

ols_coefficients

sem_coefficients <- as.data.frame(summary(spatial_sem)$Coef) %>%
  rownames_to_column("Term") %>%
  as_tibble()

sar_coefficients <- as.data.frame(summary(spatial_sar)$Coef) %>%
  rownames_to_column("Term") %>%
  as_tibble()

sdem_coefficients <- as.data.frame(summary(spatial_sdem)$Coef) %>%
  rownames_to_column("Term") %>%
  as_tibble()

ols_coefficients

sem_coefficients

sar_coefficients

sdem_coefficients

coefficient_comparison <- bind_rows(
  ols_coefficients %>%
    transmute(
      Model = "OLS",
      Term,
      Estimate,
      SE = `Std. Error`,
      P_value = `Pr(>|t|)`
    ),
  
  sem_coefficients %>%
    transmute(
      Model = "SEM",
      Term,
      Estimate,
      SE = `Std. Error`,
      P_value = `Pr(>|z|)`
    )
  
) %>%
  mutate(Lower_CI = Estimate - 1.96 * SE, Upper_CI = Estimate + 1.96 * SE)

coefficient_comparison %>%
  print(n = Inf)

coefficient_comparison_wide <-
  coefficient_comparison %>%
  dplyr::select(Model, Term, Estimate, SE, P_value) %>%
  pivot_wider(names_from = Model,
              values_from = c(Estimate, SE, P_value))

coefficient_comparison_wide %>%
  print(n = Inf, width = Inf)

write_csv(spatial_model_comparison,
          "results/spatial_model_comparison.csv")

write_csv(coefficient_comparison,
          "results/spatial_coefficient_comparison.csv")

write_csv(coefficient_comparison_wide,
          "results/spatial_coefficient_comparison_wide.csv")

saveRDS(spatial_models, "results/spatial_regression_models.rds")

saveRDS(spatial_ols, "results/spatial_ols.rds")

saveRDS(spatial_sem, "results/spatial_sem.rds")

saveRDS(spatial_sar, "results/spatial_sar.rds")

saveRDS(spatial_sdem, "results/spatial_sdem.rds")

sem_no_temp <- spatialreg::errorsarlm(
  update(spatial_formula, . ~ . - temp_c - I(temp_c^2)),
  data = spatial_reg_data,
  listw = queen_weights,
  method = "Matrix",
  zero.policy = TRUE
)

sem_no_precip <- spatialreg::errorsarlm(
  update(spatial_formula, . ~ . - precip_c - I(precip_c^2)),
  data = spatial_reg_data,
  listw = queen_weights,
  method = "Matrix",
  zero.policy = TRUE
)

sem_no_temp_change <- spatialreg::errorsarlm(
  update(spatial_formula, . ~ . - temp_change - I(temp_change^2)),
  data = spatial_reg_data,
  listw = queen_weights,
  method = "Matrix",
  zero.policy = TRUE
)

sem_no_precip_change <- spatialreg::errorsarlm(
  update(spatial_formula, . ~ . - precip_change - I(precip_change^2)),
  data = spatial_reg_data,
  listw = queen_weights,
  method = "Matrix",
  zero.policy = TRUE
)


spatialreg::LR.Sarlm(spatial_sem, sem_no_temp)

spatialreg::LR.Sarlm(spatial_sem, sem_no_precip)

spatialreg::LR.Sarlm(spatial_sem, sem_no_temp_change)

spatialreg::LR.Sarlm(spatial_sem, sem_no_precip_change)


sem_reduced_models <- list(
  "Contemporary temperature" = sem_no_temp,
  "Contemporary precipitation" = sem_no_precip,
  "Historical temperature change" = sem_no_temp_change,
  "Historical precipitation change" = sem_no_precip_change
)

sem_joint_tests <- imap_dfr(sem_reduced_models, function(model, predictor) {
  full_ll <- logLik(spatial_sem)
  reduced_ll <- logLik(model)
  
  LR <- 2 * (as.numeric(full_ll) -
               as.numeric(reduced_ll))
  
  df <- attr(full_ll, "df") -
    attr(reduced_ll, "df")
  
  tibble(
    Predictor = predictor,
    
    LR_statistic = LR,
    
    DF = df,
    
    P_value = pchisq(LR, df = df, lower.tail = FALSE),
    
    Full_AIC = AIC(spatial_sem),
    
    Reduced_AIC = AIC(model),
    
    Delta_AIC = AIC(model) - AIC(spatial_sem)
  )
}) %>%
  mutate(Adjusted_P = p.adjust(P_value, method = "BH"),
         
         Significant = Adjusted_P < 0.05) %>%
  arrange(P_value)

sem_joint_tests %>%
  print(n = Inf, width = Inf)


p_sem_joint <- sem_joint_tests %>%
  mutate(Predictor = forcats::fct_reorder(Predictor, LR_statistic)) %>%
  ggplot(aes(x = LR_statistic, y = Predictor, fill = Significant)) +
  geom_col(width = 0.7) +
  
  geom_text(aes(label = round(LR_statistic, 2)), hjust = -0.2, size = 4) +
  
  scale_fill_manual(
    values = c("TRUE" = "steelblue", "FALSE" = "grey70"),
    labels = c("TRUE" = "Significant", "FALSE" = "Not significant")
  ) +
  
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  
  labs(
    title = "Joint Significance of Climate Predictors",
    subtitle = "Spatial error regression model",
    x = "Likelihood ratio statistic",
    y = NULL,
    fill = "BH-adjusted significance",
    caption = "Each test jointly evaluates the linear and quadratic terms."
  ) +
  
  theme_minimal() +
  
  theme(legend.position = "bottom")

p_sem_joint

ggsave(
  "figures/spatial_joint_significance.png",
  p_sem_joint,
  width = 10,
  height = 5,
  dpi = 300,
  bg = "white"
)

write_csv(sem_joint_tests, "results/spatial_joint_significance.csv")

saveRDS(sem_reduced_models, "results/sem_reduced_models.rds")

climate_variables <- c("temp_c", "precip_c", "temp_change", "precip_change")


spatial_collinearity <- spatial_reg_data %>%
  dplyr::select(all_of(climate_variables)) %>%
  as_tibble()

for (variable in climate_variables) {
  spatial_collinearity[[paste0("lag_", variable)]] <-
    spdep::lag.listw(queen_weights, spatial_reg_data[[variable]], zero.policy = TRUE)
}


local_neighbor_correlations <- map_dfr(climate_variables, function(variable) {
  tibble(
    Predictor = variable,
    
    Correlation = cor(spatial_collinearity[[variable]], spatial_collinearity[[paste0("lag_", variable)]])
  )
}) %>%
  arrange(desc(Correlation))

local_neighbor_correlations

p_local_neighbor <- local_neighbor_correlations %>%
  mutate(
    Predictor = recode(
      Predictor,
      temp_c = "Contemporary temperature",
      precip_c = "Contemporary precipitation",
      temp_change = "Historical temperature change",
      precip_change = "Historical precipitation change"
    ),
    
    Predictor = fct_reorder(Predictor, Correlation)
  ) %>%
  ggplot(aes(x = Correlation, y = Predictor)) +
  
  geom_col(fill = "steelblue", width = 0.7) +
  
  geom_vline(xintercept = 0.9,
             linetype = "dashed",
             color = "firebrick") +
  
  geom_text(aes(label = round(Correlation, 3)), hjust = -0.2, size = 4) +
  
  scale_x_continuous(limits = c(0, 1.1), breaks = seq(0, 1, 0.2)) +
  
  labs(
    title = "Correlation Between Local and Neighboring Climate",
    subtitle = "Spatially lagged predictors using queen contiguity",
    x = "Pearson correlation",
    y = NULL,
    caption = "Dashed line indicates a correlation of 0.90."
  ) +
  
  theme_minimal()

p_local_neighbor

ggsave(
  "figures/spatial_local_neighbor_correlation.png",
  p_local_neighbor,
  width = 10,
  height = 5,
  dpi = 300,
  bg = "white"
)

spatial_design <- model.matrix(spatial_formula, data = spatial_reg_data)

spatial_design <- spatial_design[, colnames(spatial_design) != "(Intercept)", drop = FALSE]

lagged_design <- sapply(seq_len(ncol(spatial_design)), function(i) {
  spdep::lag.listw(queen_weights, spatial_design[, i], zero.policy = TRUE)
})

colnames(lagged_design) <- paste0("lag.", colnames(spatial_design))

sdem_design <- cbind(spatial_design, lagged_design)

calculate_vif <- function(design_matrix) {
  map_dfr(seq_len(ncol(design_matrix)), function(i) {
    response <- design_matrix[, i]
    
    predictors <- design_matrix[, -i, drop = FALSE]
    
    auxiliary_model <- lm(response ~ predictors)
    
    r_squared <- summary(auxiliary_model)$r.squared
    
    tibble(
      Predictor = colnames(design_matrix)[i],
      R_squared = r_squared,
      VIF = 1 / (1 - r_squared)
    )
  }) %>%
    arrange(desc(VIF))
}

vif_ols <- calculate_vif(spatial_design)

vif_sdem <- calculate_vif(sdem_design)

vif_ols %>%
  print(n = Inf)

vif_sdem %>%
  print(n = Inf)


vif_comparison <- bind_rows(vif_ols %>%
                              mutate(Model = "OLS"),
                            
                            vif_sdem %>%
                              mutate(Model = "SDEM"))

vif_summary <- vif_comparison %>%
  group_by(Model) %>%
  summarise(
    n_predictors = n(),
    median_VIF = median(VIF),
    mean_VIF = mean(VIF),
    max_VIF = max(VIF),
    n_above_5 = sum(VIF > 5),
    n_above_10 = sum(VIF > 10),
    n_above_100 = sum(VIF > 100),
    .groups = "drop"
  )

vif_summary

p_spatial_vif <- vif_comparison %>%
  mutate(Predictor = fct_reorder(Predictor, VIF)) %>%
  ggplot(aes(x = VIF, y = Predictor, fill = Model)) +
  
  geom_col(position = "dodge", width = 0.75) +
  
  geom_vline(xintercept = 5,
             linetype = "dashed",
             color = "orange") +
  
  geom_vline(xintercept = 10,
             linetype = "dashed",
             color = "firebrick") +
  
  scale_x_log10() +
  
  scale_fill_manual(values = c("OLS" = "steelblue", "SDEM" = "darkgreen")) +
  
  labs(
    title = "Multicollinearity in Spatial Regression Models",
    subtitle = "Local and spatially lagged climate predictors",
    x = "Variance inflation factor (log scale)",
    y = NULL,
    fill = "Model"
  ) +
  
  theme_minimal() +
  
  theme(legend.position = "bottom")

p_spatial_vif

ggsave(
  "figures/spatial_vif_comparison.png",
  p_spatial_vif,
  width = 10,
  height = 8,
  dpi = 300,
  bg = "white"
)

write_csv(local_neighbor_correlations,
          "results/spatial_local_neighbor_correlations.csv")

write_csv(vif_comparison, "results/spatial_vif_comparison.csv")

write_csv(vif_summary, "results/spatial_vif_summary.csv")

spatial_reg_data <- spatial_reg_data %>%
  mutate(
    temp_change_c = temp_change - mean(temp_change),
    
    precip_change_c = precip_change - mean(precip_change)
  )

spatial_reg_data %>%
  summarise(
    mean_temp_change = mean(temp_change),
    mean_temp_change_c = mean(temp_change_c),
    
    mean_precip_change = mean(precip_change),
    mean_precip_change_c = mean(precip_change_c)
  )

spatial_formula_centered <- update(
  spatial_formula,
  . ~ . -
    temp_change -
    I(temp_change^2) -
    precip_change -
    I(precip_change^2) +
    temp_change_c +
    I(temp_change_c^2) +
    precip_change_c +
    I(precip_change_c^2)
)

spatial_formula_centered

centered_design <- model.matrix(spatial_formula_centered, data = spatial_reg_data)

centered_design <- centered_design[, colnames(centered_design) != "(Intercept)", drop = FALSE]

vif_centered <- calculate_vif(centered_design)

vif_centered %>%
  print(n = Inf)

spatial_sem_centered <- spatialreg::errorsarlm(
  spatial_formula_centered,
  data = spatial_reg_data,
  listw = queen_weights,
  method = "Matrix",
  zero.policy = TRUE
)

summary(spatial_sem_centered)

centering_comparison <- tibble(
  Model = c("Original SEM", "Centered SEM"),
  
  AIC = c(AIC(spatial_sem), AIC(spatial_sem_centered)),
  
  BIC = c(BIC(spatial_sem), BIC(spatial_sem_centered)),
  
  Log_likelihood = c(as.numeric(logLik(spatial_sem)), as.numeric(logLik(
    spatial_sem_centered
  ))),
  
  Lambda = c(spatial_sem$lambda, spatial_sem_centered$lambda)
)

centering_comparison

max(abs(fitted(spatial_sem) -
          fitted(spatial_sem_centered)))

vif_centering_comparison <- bind_rows(
  vif_ols %>%
    mutate(Model = "Before centering"),
  
  vif_centered %>%
    mutate(Model = "After centering")
  
) %>%
  mutate(Predictor = str_replace_all(
    Predictor,
    c("temp_change_c" = "temp_change", "precip_change_c" = "precip_change")
  ))

p_centering_vif <- vif_centering_comparison %>%
  mutate(Predictor = fct_reorder(Predictor, VIF, .fun = max)) %>%
  ggplot(aes(x = VIF, y = Predictor, fill = Model)) +
  
  geom_col(position = "dodge", width = 0.75) +
  
  geom_vline(xintercept = 5,
             linetype = "dashed",
             color = "orange") +
  
  geom_vline(xintercept = 10,
             linetype = "dashed",
             color = "firebrick") +
  
  scale_fill_manual(values = c(
    "Before centering" = "steelblue",
    "After centering" = "darkgreen"
  )) +
  
  labs(
    title = "Effect of Centering on Multicollinearity",
    subtitle = "Linear and quadratic climate predictors",
    x = "Variance inflation factor",
    y = NULL,
    fill = NULL
  ) +
  
  theme_minimal() +
  
  theme(legend.position = "bottom")

p_centering_vif

ggsave(
  "figures/spatial_centering_vif.png",
  p_centering_vif,
  width = 10,
  height = 6,
  dpi = 300,
  bg = "white"
)

write_csv(vif_centering_comparison,
          "results/spatial_centering_vif.csv")

write_csv(centering_comparison,
          "results/spatial_centering_model_comparison.csv")

saveRDS(spatial_sem_centered, "results/spatial_sem_centered.rds")

sem_beta <- spatial_sem_centered$coefficients

sem_vcov <- spatial_sem_centered$fdHess

sem_vcov <- sem_vcov[names(sem_beta), names(sem_beta), drop = FALSE]


tibble(
  Term = names(sem_beta),
  Extracted_SE = sqrt(diag(sem_vcov)),
  Model_SE = as.numeric(spatial_sem_centered$rest.se)
)

sem_vcov <- sem_vcov[names(sem_beta), names(sem_beta), drop = FALSE]

sem_beta

sem_reference <- spatial_reg_data %>%
  summarise(
    temp_c = mean(temp_c),
    precip_c = mean(precip_c),
    temp_change_c = mean(temp_change_c),
    precip_change_c = mean(precip_change_c)
  )

sem_reference
make_sem_curve <- function(variable, label) {
  limits <- quantile(spatial_reg_data[[variable]],
                     probs = c(0.01, 0.99),
                     na.rm = TRUE)
  
  new_data <- sem_reference[rep(1, 200), , drop = FALSE]
  
  new_data[[variable]] <- seq(limits[1], limits[2], length.out = 200)
  
  X <- model.matrix(delete.response(terms(spatial_formula_centered)), data = new_data)
  
  X <- X[, names(sem_beta), drop = FALSE]
  
  estimate <- as.numeric(X %*% sem_beta)
  
  SE <- sqrt(rowSums((X %*% sem_vcov) * X))
  
  tibble(
    Predictor = label,
    Variable = variable,
    Climate_value = new_data[[variable]],
    Estimate = estimate,
    SE = SE,
    Lower_CI = estimate - 1.96 * SE,
    Upper_CI = estimate + 1.96 * SE
  )
}

sem_response_curves <- bind_rows(
  make_sem_curve("temp_c", "Contemporary temperature"),
  
  make_sem_curve("precip_c", "Contemporary precipitation"),
  
  make_sem_curve("temp_change_c", "Historical temperature change"),
  
  make_sem_curve("precip_change_c", "Historical precipitation change")
)


p_sem_response <- sem_response_curves %>%
  mutate(Predictor = factor(
    Predictor,
    levels = c(
      "Contemporary temperature",
      "Contemporary precipitation",
      "Historical temperature change",
      "Historical precipitation change"
    )
  )) %>%
  ggplot(aes(x = Climate_value, y = Estimate)) +
  
  geom_ribbon(aes(ymin = Lower_CI, ymax = Upper_CI),
              fill = "steelblue",
              alpha = 0.2) +
  
  geom_line(color = "steelblue4", linewidth = 1.2) +
  
  geom_vline(xintercept = 0,
             linetype = "dashed",
             color = "grey40") +
  
  facet_wrap( ~ Predictor, scales = "free_x", ncol = 2) +
  
  labs(
    title = "Spatially Adjusted Climate Response Curves",
    subtitle = "Centered spatial error regression model",
    x = "Centered climate predictor",
    y = "Estimated log-transformed incidence",
    caption = paste(
      "Shaded regions represent pointwise 95% confidence intervals.",
      "Other climate predictors held at their means."
    )
  ) +
  
  theme_minimal(base_size = 12) +
  
  theme(strip.text = element_text(face = "bold", size = 11),
        plot.title = element_text(face = "bold"))

p_sem_response

ggsave(
  "figures/spatial_sem_response_curves.png",
  p_sem_response,
  width = 11,
  height = 8,
  dpi = 300,
  bg = "white"
)

write_csv(sem_response_curves,
          "results/spatial_sem_response_curves.csv")


spatial_formula_centered

spatial_reg_data %>%
  select(temp_c,
         precip_c,
         temp_change,
         precip_change,
         temp_change_c,
         precip_change_c) %>%
  summary()

spatial_reg_data %>%
  summarise(
    mean_recent_temp = mean(recent_temp),
    mean_recent_precip = mean(recent_precip),
    mean_temp_change = mean(temp_change),
    mean_precip_change = mean(precip_change),
    
    temp_offset = mean(recent_temp - temp_c),
    temp_offset_sd = sd(recent_temp - temp_c),
    
    precip_slope = coef(lm(recent_precip ~ precip_c))[2],
    precip_intercept = coef(lm(recent_precip ~ precip_c))[1],
    precip_conversion_R2 = summary(lm(recent_precip ~ precip_c))$r.squared,
    
    log1p_difference = max(abs(log_incidence - log1p(incidence)))
  ) %>%
  as_tibble() %>%
  print(width = Inf)

isSymmetric(sem_vcov)

temp_offset <- mean(spatial_reg_data$recent_temp -
                      spatial_reg_data$temp_c)

precip_conversion <- lm(recent_precip ~ precip_c, data = spatial_reg_data)

temp_change_offset <- mean(spatial_reg_data$temp_change)

precip_change_offset <- mean(spatial_reg_data$precip_change)

sem_response_curves_actual <- sem_response_curves %>%
  mutate(
    Actual_value = case_when(
      Variable == "temp_c" ~
        Climate_value + temp_offset,
      
      Variable == "precip_c" ~
        Climate_value * coef(precip_conversion)[2] +
        coef(precip_conversion)[1],
      
      Variable == "temp_change_c" ~
        Climate_value + temp_change_offset,
      
      Variable == "precip_change_c" ~
        Climate_value + precip_change_offset
    ),
    
    Predictor = case_when(
      Variable == "temp_c" ~
        "Contemporary temperature (°C)",
      
      Variable == "precip_c" ~
        "Contemporary precipitation (mm/year)",
      
      Variable == "temp_change_c" ~
        "Historical temperature change (°C)",
      
      Variable == "precip_change_c" ~
        "Historical precipitation change (mm/year)"
    )
  )

p_sem_actual <- sem_response_curves_actual %>%
  ggplot(aes(x = Actual_value, y = Estimate)) +
  
  geom_ribbon(aes(ymin = Lower_CI, ymax = Upper_CI),
              fill = "steelblue",
              alpha = 0.20) +
  
  geom_line(color = "#315F85", linewidth = 1.2) +
  
  facet_wrap( ~ Predictor, scales = "free_x", ncol = 2) +
  
  labs(
    title = "Spatially Adjusted Climate Response Curves",
    subtitle = "Centered spatial error regression model",
    x = NULL,
    y = "Estimated log(1 + incidence)",
    caption = paste(
      "Shaded regions represent pointwise 95% confidence intervals.",
      "Other climate predictors held at their means."
    )
  ) +
  
  theme_minimal(base_size = 13) +
  
  theme(
    plot.title = element_text(face = "bold"),
    strip.text = element_text(face = "bold"),
    panel.spacing = grid::unit(1.5, "lines")
  )

p_sem_actual

ggsave(
  "figures/spatial_sem_response_curves_actual.png",
  p_sem_actual,
  width = 11,
  height = 8,
  dpi = 300,
  bg = "white"
)

write_csv(sem_response_curves_actual,
          "results/spatial_sem_response_curves_actual.csv")

saveRDS(spatial_reg_data, "processed_data/spatial_reg_data.rds")

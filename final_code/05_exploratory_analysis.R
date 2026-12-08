# Objects already loaded in the environment from previous code
# Originally the same file as 1-4, separated for book keeping purposes

library(ggplot2)

p_incidence <- ggplot(final_data, aes(x = incidence)) +
  geom_histogram(bins = 40,
                 fill = "steelblue",
                 color = "white") +
  geom_vline(
    xintercept = mean(final_data$incidence),
    color = "red",
    linetype = "dashed"
  ) +
  geom_vline(
    xintercept = median(final_data$incidence),
    color = "darkgreen",
    linetype = "dashed"
  ) +
  labs(
    title = "Distribution of Histoplasmosis Incidence",
    subtitle = "3,135 U.S. counties, 2007–2016",
    x = "Histoplasmosis incidence",
    y = "Number of counties"
  ) +
  theme_minimal()

p_incidence

final_data <- final_data %>%
  mutate(log_incidence = log1p(incidence))

p_log_incidence <- ggplot(final_data, aes(x = log_incidence)) +
  geom_histogram(bins = 40,
                 fill = "steelblue",
                 color = "white") +
  labs(title = "Log-Transformed Histoplasmosis Incidence", x = "log(Incidence + 1)", y = "Number of counties") +
  theme_minimal()

p_log_incidence

library(sf)
library(tigris)

map_data <- county_shapes %>%
  left_join(final_data,
            by = c("GEOID" = "fips"),
            relationship = "one-to-one") %>%
  filter(!is.na(incidence))

map_data <- shift_geometry(map_data)

p_map_incidence <- ggplot(map_data) +
  geom_sf(aes(fill = incidence), color = NA) +
  scale_fill_viridis_c(option = "magma", name = "Incidence") +
  labs(title = "Geographic Distribution of Histoplasmosis Incidence", subtitle = "U.S. Medicare beneficiaries, 2007–2016") +
  theme_void() +
  theme(legend.position = "right")

p_map_incidence

p_map_temp <- ggplot(map_data) +
  geom_sf(aes(fill = recent_temp), color = NA) +
  scale_fill_viridis_c(option = "turbo", name = "Temperature (°C)") +
  labs(title = "Contemporary Average Annual Temperature", subtitle = "2007–2016") +
  theme_void()

p_map_temp

p_map_precip <- ggplot(map_data) +
  geom_sf(aes(fill = recent_precip), color = NA) +
  scale_fill_viridis_c(option = "viridis", name = "Precipitation (mm)") +
  labs(title = "Contemporary Average Annual Precipitation", subtitle = "2007–2016") +
  theme_void()

p_map_precip

p_map_temp_change <- ggplot(map_data) +
  geom_sf(aes(fill = temp_change), color = NA) +
  scale_fill_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0,
    name = "Change (°C)"
  ) +
  labs(title = "Geographic Patterns of Temperature Change", subtitle = "2007–2016 compared with 1971–2000") +
  theme_void()

p_map_temp_change

p_map_precip_change <- ggplot(map_data) +
  geom_sf(aes(fill = precip_change), color = NA) +
  scale_fill_gradient2(
    low = "brown",
    mid = "white",
    high = "darkblue",
    midpoint = 0,
    name = "Change (mm)"
  ) +
  labs(title = "Geographic Patterns of Precipitation Change", subtitle = "2007–2016 compared with 1971–2000") +
  theme_void()

p_map_precip_change

p_map_suitability <- ggplot(map_data) +
  geom_sf(aes(fill = favorable_months_change), color = NA) +
  scale_fill_gradient2(
    low = "purple",
    mid = "white",
    high = "darkgreen",
    midpoint = 0,
    name = "Change in\nmonths/year"
  ) +
  labs(title = "Changes in Potential Temperature Suitability", subtitle = "Months with mean temperatures between 18–28°C") +
  theme_void()

p_map_suitability

plots <- list(
  incidence_distribution = p_incidence,
  log_incidence_distribution = p_log_incidence,
  incidence_map = p_map_incidence,
  temperature_map = p_map_temp,
  precipitation_map = p_map_precip,
  temperature_change_map = p_map_temp_change,
  precipitation_change_map = p_map_precip_change,
  suitability_change_map = p_map_suitability
)

for (i in names(plots)) {
  ggsave(
    filename = paste0("figures/", i, ".png"),
    plot = plots[[i]],
    width = 10,
    height = 6,
    dpi = 300
  )
}

primary_predictors <- c(
  "recent_temp",
  "recent_precip",
  "recent_favorable_months",
  "recent_favorable_precip",
  "temp_change",
  "precip_change",
  "favorable_months_change",
  "favorable_precip_change"
)

p_temp_incidence <- ggplot(final_data, aes(x = recent_temp, y = incidence)) +
  geom_point(alpha = 0.2, color = "steelblue") +
  geom_smooth(method = "loess",
              se = TRUE,
              color = "red") +
  labs(title = "Temperature and Histoplasmosis Incidence", x = "Average annual temperature (°C)", y = "Histoplasmosis incidence") +
  theme_minimal()

p_temp_incidence

p_precip_incidence <- ggplot(final_data, aes(x = recent_precip, y = incidence)) +
  geom_point(alpha = 0.2, color = "steelblue") +
  geom_smooth(method = "loess",
              se = TRUE,
              color = "red") +
  labs(title = "Precipitation and Histoplasmosis Incidence", x = "Average annual precipitation (mm)", y = "Histoplasmosis incidence") +
  theme_minimal()

p_precip_incidence

eda_long <- final_data %>%
  dplyr::select(incidence, log_incidence, all_of(primary_predictors)) %>%
  pivot_longer(
    cols = all_of(primary_predictors),
    names_to = "predictor",
    values_to = "value"
  )

predictor_labels <- c(
  recent_temp = "Recent temperature (°C)",
  recent_precip = "Recent precipitation (mm)",
  recent_favorable_months = "Favorable months/year",
  recent_favorable_precip = "Favorable precipitation (mm)",
  temp_change = "Temperature change (°C)",
  precip_change = "Precipitation change (mm)",
  favorable_months_change = "Change in favorable months/year",
  favorable_precip_change = "Change in favorable precipitation (mm)"
)

p_relationships <- ggplot(eda_long, aes(x = value, y = incidence)) +
  geom_point(alpha = 0.15, color = "steelblue") +
  geom_smooth(method = "loess",
              color = "red",
              se = TRUE) +
  facet_wrap(
    ~ predictor,
    scales = "free_x",
    ncol = 2,
    labeller = as_labeller(predictor_labels)
  ) +
  labs(title = "Relationships Between Climate and Histoplasmosis", x = "Climate predictor", y = "Histoplasmosis incidence") +
  theme_minimal()

p_relationships

p_log_relationships <- ggplot(eda_long, aes(x = value, y = log_incidence)) +
  geom_point(alpha = 0.15, color = "steelblue") +
  geom_smooth(method = "loess",
              color = "red",
              se = TRUE) +
  facet_wrap(
    ~ predictor,
    scales = "free_x",
    ncol = 2,
    labeller = as_labeller(predictor_labels)
  ) +
  labs(title = "Climate and Log-Transformed Histoplasmosis Incidence", x = "Climate predictor", y = "log(Incidence + 1)") +
  theme_minimal()

p_log_relationships

ggsave(
  "figures/climate_incidence_relationships.png",
  p_relationships,
  width = 12,
  height = 14,
  dpi = 300,
  bg = "white"
)

ggsave(
  "figures/climate_log_incidence_relationships.png",
  p_log_relationships,
  width = 12,
  height = 14,
  dpi = 300,
  bg = "white"
)

correlation_data <- final_data %>%
  dplyr::select(incidence, all_of(primary_predictors))

cor_matrix <- cor(correlation_data, method = "spearman")

round(cor_matrix, 2)

cor_long <- as.data.frame(cor_matrix) %>%
  rownames_to_column("variable1") %>%
  pivot_longer(cols = -variable1,
               names_to = "variable2",
               values_to = "correlation")

p_correlation <- ggplot(cor_long, aes(x = variable1, y = variable2, fill = correlation)) +
  geom_tile(color = "white") +
  geom_text(aes(label = round(correlation, 2)), size = 3) +
  scale_fill_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0,
    limits = c(-1, 1),
    name = "Spearman\ncorrelation"
  ) +
  labs(title = "Correlation Between Climate Predictors", x = NULL, y = NULL) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

p_correlation

ggsave(
  "figures/predictor_correlation.png",
  p_correlation,
  width = 10,
  height = 8,
  dpi = 300,
  bg = "white"
)

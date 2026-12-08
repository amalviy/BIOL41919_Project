# Objects already loaded in the environment from previous code
# Originally the same file, separated for book keeping purposes

climate_annual <- climate_complete %>%
  group_by(county_code, year) %>%
  summarise(
    n_months = n_distinct(month),
    
    annual_temp = mean(temperature_c),
    warmest_month = max(temperature_c),
    coldest_month = min(temperature_c),
    temp_range = max(temperature_c) - min(temperature_c),
    temp_sd = sd(temperature_c),
    
    annual_precip = sum(precipitation_mm),
    wettest_month = max(precipitation_mm),
    driest_month = min(precipitation_mm),
    precip_sd = sd(precipitation_mm),
    
    summer_temp = mean(temperature_c[season == "Summer"]),
    winter_temp = mean(temperature_c[season == "Winter"]),
    
    summer_precip = sum(precipitation_mm[season == "Summer"]),
    winter_precip = sum(precipitation_mm[season == "Winter"]),
    
    .groups = "drop"
  )

climate_bio <- climate_complete %>%
  group_by(county_code, year) %>%
  summarise(
    favorable_months = sum(between(temperature_c, 18, 28)),
    
    cold_months = sum(temperature_c < 18),
    
    hot_months = sum(temperature_c > 28),
    
    favorable_proportion = favorable_months / 12,
    
    favorable_precip = sum(precipitation_mm[between(temperature_c, 18, 28)]),
    
    .groups = "drop"
  )

climate_annual <- climate_annual %>%
  left_join(climate_bio,
            by = c("county_code", "year"),
            relationship = "one-to-one")

climate_historical <- climate_annual %>%
  filter(between(year, 1971, 2000)) %>%
  group_by(county_code) %>%
  summarise(
    historical_temp = mean(annual_temp),
    historical_precip = mean(annual_precip),
    
    historical_summer_temp = mean(summer_temp),
    historical_winter_temp = mean(winter_temp),
    
    historical_summer_precip = mean(summer_precip),
    historical_winter_precip = mean(winter_precip),
    
    historical_favorable_months = mean(favorable_months),
    historical_favorable_precip = mean(favorable_precip),
    
    historical_temp_variability = sd(annual_temp),
    historical_precip_variability = sd(annual_precip),
    
    .groups = "drop"
  )

climate_recent <- climate_annual %>%
  filter(between(year, 2007, 2016)) %>%
  group_by(county_code) %>%
  summarise(
    recent_temp = mean(annual_temp),
    recent_precip = mean(annual_precip),
    
    recent_summer_temp = mean(summer_temp),
    recent_winter_temp = mean(winter_temp),
    
    recent_summer_precip = mean(summer_precip),
    recent_winter_precip = mean(winter_precip),
    
    recent_favorable_months = mean(favorable_months),
    recent_favorable_precip = mean(favorable_precip),
    
    recent_temp_variability = sd(annual_temp),
    recent_precip_variability = sd(annual_precip),
    
    .groups = "drop"
  )

climate_prior10 <- climate_annual %>%
  filter(between(year, 1997, 2006)) %>%
  group_by(county_code) %>%
  summarise(
    prior10_temp = mean(annual_temp),
    prior10_precip = mean(annual_precip),
    prior10_favorable_months = mean(favorable_months),
    prior10_favorable_precip = mean(favorable_precip),
    
    .groups = "drop"
  )

climate_prior5 <- climate_annual %>%
  filter(between(year, 2002, 2006)) %>%
  group_by(county_code) %>%
  summarise(
    prior5_temp = mean(annual_temp),
    prior5_precip = mean(annual_precip),
    prior5_favorable_months = mean(favorable_months),
    prior5_favorable_precip = mean(favorable_precip),
    
    .groups = "drop"
  )

climate_county <- climate_historical %>%
  left_join(climate_recent, by = "county_code") %>%
  left_join(climate_prior10, by = "county_code") %>%
  left_join(climate_prior5, by = "county_code")


climate_county <- climate_county %>%
  mutate(
    temp_change = recent_temp - historical_temp,
    
    precip_change = recent_precip - historical_precip,
    
    precip_percent_change =
      (recent_precip - historical_precip) /
      historical_precip * 100,
    
    summer_temp_change =
      recent_summer_temp - historical_summer_temp,
    
    winter_temp_change =
      recent_winter_temp - historical_winter_temp,
    
    summer_precip_change =
      recent_summer_precip - historical_summer_precip,
    
    winter_precip_change =
      recent_winter_precip - historical_winter_precip,
    
    favorable_months_change =
      recent_favorable_months - historical_favorable_months,
    
    favorable_precip_change =
      recent_favorable_precip - historical_favorable_precip
  )

write_csv(climate_annual,
          "processed_data/climate_annual_1971_2016.csv")

write_csv(climate_county,
          "processed_data/climate_county_predictors.csv")

ggplot(climate_county, aes(x = temp_change)) +
  geom_histogram(bins = 40,
                 fill = "steelblue",
                 color = "white") +
  geom_vline(xintercept = 0,
             linetype = "dashed",
             color = "red") +
  labs(
    title = "Changes in County-Level Average Temperature",
    subtitle = "2007–2016 compared with 1971–2000",
    x = "Temperature change (°C)",
    y = "Number of counties"
  ) +
  theme_minimal()

ggplot(climate_county, aes(x = favorable_months_change)) +
  geom_histogram(bins = 40,
                 fill = "darkgreen",
                 color = "white") +
  geom_vline(xintercept = 0,
             linetype = "dashed",
             color = "red") +
  labs(
    title = "Changes in Potentially Favorable Temperature Months",
    subtitle = "2007–2016 compared with 1971–2000",
    x = "Change in average favorable months per year",
    y = "Number of counties"
  ) +
  theme_minimal()

climate_county %>%
  summarise(
    n_counties = n(),
    mean_warming = mean(temp_change),
    median_warming = median(temp_change),
    sd_warming = sd(temp_change),
    min_warming = min(temp_change),
    max_warming = max(temp_change),
    
    counties_warming = sum(temp_change > 0),
    counties_cooling = sum(temp_change < 0),
    
    percent_warming = mean(temp_change > 0) * 100
  )

climate_county %>%
  summarise(
    mean_change = mean(favorable_months_change),
    median_change = median(favorable_months_change),
    sd_change = sd(favorable_months_change),
    min_change = min(favorable_months_change),
    max_change = max(favorable_months_change),
    
    counties_increased = sum(favorable_months_change > 0),
    counties_decreased = sum(favorable_months_change < 0),
    counties_unchanged = sum(favorable_months_change == 0),
    
    percent_increased = mean(favorable_months_change > 0) * 100,
    percent_decreased = mean(favorable_months_change < 0) * 100,
    percent_unchanged = mean(favorable_months_change == 0) * 100
  )

ggplot(
  climate_county,
  aes(x = temp_change, y = favorable_months_change, color = historical_temp)
) +
  geom_point(alpha = 0.5) +
  geom_hline(yintercept = 0,
             linetype = "dashed",
             color = "red") +
  geom_smooth(method = "loess",
              se = TRUE,
              color = "black") +
  scale_color_viridis_c() +
  labs(
    title = "Warming and Changes in Temperature Suitability",
    subtitle = "2007–2016 compared with 1971–2000",
    x = "Change in average temperature (°C)",
    y = "Change in favorable months per year",
    color = "Historical\ntemperature (°C)"
  ) +
  theme_minimal()

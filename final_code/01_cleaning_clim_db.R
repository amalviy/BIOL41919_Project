library(tidyverse)
library(lubridate)

dir.create("data", showWarnings = FALSE)

options(timeout = 1800)

base_url <- paste0(
  "https://www.ncei.noaa.gov/",
  "monitoring-content/data/us/climdiv/monthly/current/"
)

download.file(
  url = paste0(base_url, "climdiv-tmpccy-v1.0.0-20261105"),
  destfile = "data/temperature_raw.txt",
  mode = "wb",
  method = "libcurl"
)

download.file(
  url = paste0(base_url, "climdiv-pcpncy-v1.0.0-20261105"),
  destfile = "data/precipitation_raw.txt",
  mode = "wb",
  method = "libcurl"
)

temp_raw <- readLines("data/temperature_raw.txt")
precip_raw <- readLines("data/precipitation_raw.txt")

climate_widths <- fwf_widths(
  widths = c(5, 2, 4, rep(7, 12)),
  col_names = c("county_code", "element", "year", month.abb)
)

temp <- read_fwf(
  "data/temperature_raw.txt",
  col_positions = climate_widths,
  col_types = cols(
    county_code = col_character(),
    element = col_character(),
    year = col_integer(),
    .default = col_double()
  ),
  na = c("-99.90")
)

precip <- read_fwf(
  "data/precipitation_raw.txt",
  col_positions = climate_widths,
  col_types = cols(
    county_code = col_character(),
    element = col_character(),
    year = col_integer(),
    .default = col_double()
  ),
  na = c("-9.99")
)

temp %>%
  summarise(
    n_counties = n_distinct(county_code),
    n_years = n_distinct(year),
    first_year = min(year),
    last_year = max(year),
    total_rows = n()
  )

precip %>%
  summarise(
    n_counties = n_distinct(county_code),
    n_years = n_distinct(year),
    first_year = min(year),
    last_year = max(year),
    total_rows = n()
  )

temp %>%
  count(county_code, year) %>%
  filter(n > 1)

precip %>%
  count(county_code, year) %>%
  filter(n > 1)

setdiff(temp$county_code, precip$county_code)

setdiff(precip$county_code, temp$county_code)

temp %>%
  group_by(year) %>%
  summarise(n_counties = n_distinct(county_code)) %>%
  count(n_counties)

precip %>%
  group_by(year) %>%
  summarise(n_counties = n_distinct(county_code)) %>%
  count(n_counties)

temp_study <- temp %>%
  filter(between(year, 1971, 2016)) %>%
  select(-element)

precip_study <- precip %>%
  filter(between(year, 1971, 2016)) %>%
  select(-element)

colSums(is.na(temp_study))

colSums(is.na(precip_study))

sum(is.na(temp_study))

sum(is.na(precip_study))

incomplete_counties <- temp_study %>%
  group_by(county_code) %>%
  summarise(
    n_years = n_distinct(year),
    first_year = min(year),
    last_year = max(year)
  ) %>%
  filter(n_years != 46)

incomplete_counties

temp_study %>%
  summarise(
    total_measurements = n() * 12,
    missing_measurements = sum(is.na(pick(Jan:Dec))),
    percent_missing = missing_measurements /
      total_measurements * 100
  )

precip_study %>%
  summarise(
    total_measurements = n() * 12,
    missing_measurements = sum(is.na(pick(Jan:Dec))),
    percent_missing = missing_measurements /
      total_measurements * 100
  )

temp_study %>%
  filter(if_any(Jan:Dec, is.na))

precip_study %>%
  filter(if_any(Jan:Dec, is.na))

temp_long <- temp_study %>%
  pivot_longer(cols = Jan:Dec,
               names_to = "month",
               values_to = "temperature") %>%
  mutate(month = match(month, month.abb))

precip_long <- precip_study %>%
  pivot_longer(cols = Jan:Dec,
               names_to = "month",
               values_to = "precipitation") %>%
  mutate(month = match(month, month.abb))

climate_monthly <- temp_long %>%
  inner_join(
    precip_long,
    by = c("county_code", "year", "month"),
    relationship = "one-to-one"
  ) %>%
  arrange(county_code, year, month)

climate_monthly <- climate_monthly %>%
  mutate(
    temperature_c = (temperature - 32) * 5 / 9,
    precipitation_mm = precipitation * 25.4,
    date = make_date(year, month, 1),
    season = case_when(
      month %in% c(12, 1, 2) ~ "Winter",
      month %in% c(3, 4, 5) ~ "Spring",
      month %in% c(6, 7, 8) ~ "Summer",
      month %in% c(9, 10, 11) ~ "Fall"
    )
  )

dir.create("processed_data", showWarnings = FALSE)
write_csv(climate_monthly,
          "processed_data/climate_monthly_1971_2016.csv")

climate_complete <- climate_monthly %>%
  anti_join(incomplete_counties, by = "county_code")
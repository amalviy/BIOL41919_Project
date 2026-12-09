# Objects already loaded in the environment from previous code
# Originally the same file as 1-3, separated for book keeping purposes

download.file(
  url = paste0(
    "https://www.ncei.noaa.gov/monitoring-content/",
    "data/us/climdiv/monthly/current/county-to-climdivs.txt"
  ),
  destfile = "data/county-to-climdivs.txt"
)

noaa_lookup <- read_table(
  "GitHub/data/county-to-climdivs.txt",
  skip = 2,
  col_types = cols(.default = col_character())
)

noaa_lookup <- noaa_lookup %>%
  filter(
    str_detect(POSTAL_FIPS_ID, "^[0-9]{5}$"),
    str_detect(NCDC_FIPS_ID, "^[0-9]{5}$")
  )

noaa_lookup <- noaa_lookup %>%
  rename(
    fips = POSTAL_FIPS_ID,
    county_code = NCDC_FIPS_ID,
    climate_division = CLIMDIV_ID
  )

noaa_lookup <- noaa_lookup %>%
  filter(
    str_detect(POSTAL_FIPS_ID, "^[0-9]{5}$"),
    str_detect(NCDC_FIPS_ID, "^[0-9]{5}$")
  )

noaa_lookup <- noaa_lookup %>%
  filter(!is.na(POSTAL_FIPS_ID)) %>%
  rename(fips = POSTAL_FIPS_ID,
         county_code = NCDC_FIPS_ID,
         climate_division = CLIMDIV_ID)

climate_fips <- climate_county %>%
  left_join(noaa_lookup %>%
              select(county_code, fips),
            by = "county_code",
            relationship = "many-to-one")

climate_fips %>%
  summarise(
    total = n(),
    matched = sum(!is.na(fips)),
    unmatched = sum(is.na(fips)),
    percent_matched = mean(!is.na(fips)) * 100
  )

climate_fips %>%
  filter(is.na(fips)) %>%
  select(county_code) %>%
  print(n = Inf)

additional_lookup <- climate_fips %>%
  filter(is.na(fips)) %>%
  transmute(
    county_code,
    fips = case_when(
      county_code == "16087" ~ "22087",
      county_code == "44735" ~ "51735",
      county_code == "45029" ~ "53029",
      str_starts(county_code, "50") ~
        paste0("02", substr(county_code, 3, 5)),
      TRUE ~ NA_character_
    )
  )

print(additional_lookup, n = Inf)

noaa_lookup_extended <- bind_rows(noaa_lookup %>%
                                    select(county_code, fips), additional_lookup)

climate_fips <- climate_county %>%
  left_join(noaa_lookup_extended, by = "county_code", relationship = "many-to-one")

climate_fips %>%
  summarise(
    total = n(),
    matched = sum(!is.na(fips)),
    unmatched = sum(is.na(fips)),
    percent_matched = mean(!is.na(fips)) * 100
  )

library(tigris)
library(sf)
options(tigris_use_cache = TRUE)

county_shapes <- counties(year = 2016, cb = TRUE)

state_shapes <- states(year = 2016, cb = TRUE)

census_fips <- county_shapes %>%
  st_drop_geometry() %>%
  select(fips = GEOID)

climate_fips %>%
  anti_join(census_fips, by = "fips") %>%
  select(county_code, fips) %>%
  print(n = Inf)

additional_lookup %>%
  left_join(county_shapes %>%
              st_drop_geometry() %>%
              dplyr::select(fips = GEOID, county = NAME),
            by = "fips") %>%
  print(n = Inf)

climate_fips <- climate_fips %>%
  semi_join(census_fips, by = "fips")

state_lookup <- state_shapes %>%
  st_drop_geometry() %>%
  dplyr::select(STATEFP, state = NAME)

county_lookup <- county_shapes %>%
  st_drop_geometry() %>%
  left_join(state_lookup, by = "STATEFP") %>%
  transmute(fips = GEOID,
            state = state,
            county = NAME)

clean_county_name <- function(x) {
  x %>%
    str_to_lower() %>%
    str_remove(",.*$") %>%
    str_remove("\\s+(city and borough|census area|municipality|borough|parish|county|city)$") %>%
    str_squish()
}
histo_clean <- histo_clean %>%
  mutate(state_key = str_to_lower(str_squish(state)),
         county_key = clean_county_name(county))

county_lookup <- county_lookup %>%
  mutate(state_key = str_to_lower(str_squish(state)),
         county_key = clean_county_name(county))

ambiguous_counties <- county_lookup %>%
  count(state_key, county_key) %>%
  filter(n > 1) %>%
  dplyr::select(state_key, county_key)

histo_clean %>%
  semi_join(ambiguous_counties, by = c("state_key", "county_key")) %>%
  dplyr::select(state, county, incidence) %>%
  arrange(state, county) %>%
  print(n = Inf)

county_lookup %>%
  semi_join(ambiguous_counties, by = c("state_key", "county_key")) %>%
  dplyr::select(state, county, fips) %>%
  arrange(state, county) %>%
  print(n = Inf)

county_lookup_unique <- county_lookup %>%
  anti_join(ambiguous_counties, by = c("state_key", "county_key"))

histo_fips <- histo_clean %>%
  left_join(
    county_lookup_unique %>%
      dplyr::select(state_key, county_key, fips),
    by = c("state_key", "county_key"),
    relationship = "many-to-one"
  )

histo_fips %>%
  summarise(
    total = n(),
    matched = sum(!is.na(fips)),
    unmatched = sum(is.na(fips)),
    percent_matched = mean(!is.na(fips)) * 100
  )

histo_fips %>%
  filter(is.na(fips)) %>%
  dplyr::select(state, county, incidence) %>%
  arrange(state, county) %>%
  print(n = Inf)

manual_corrections <- tribble(
  ~ state,
  ~ county,
  ~ corrected_fips,
  "Alaska",
  "Prince of Wales-Hyder Census Are",
  "02198",
  "Maryland",
  "Baltimore County, Maryland",
  "24005",
  "Maryland",
  "Baltimore city, Maryland",
  "24510",
  "Missouri",
  "St. Louis County, Missouri",
  "29189",
  "Missouri",
  "St. Louis city, Missouri",
  "29510",
  "New Mexico",
  "Dona Ana County, New Mexico",
  "35013",
  "North Dakota",
  "Trail County, North Dakota",
  "38097",
  "Texas",
  "Kennedy County, Texas",
  "48261",
  "Virginia",
  "Charles City County, Virginia",
  "51036",
  "Virginia",
  "Fairfax County, Virginia",
  "51059",
  "Virginia",
  "Fairfax city, Virginia",
  "51600",
  "Virginia",
  "Franklin County, Virginia",
  "51067",
  "Virginia",
  "Franklin city, Virginia",
  "51620",
  "Virginia",
  "James City County, Virginia",
  "51095",
  "Virginia",
  "Richmond County, Virginia",
  "51159",
  "Virginia",
  "Richmond city, Virginia",
  "51760",
  "Virginia",
  "Roanoke County, Virginia",
  "51161",
  "Virginia",
  "Roanoke city, Virginia",
  "51770"
)

manual_corrections %>%
  left_join(
    county_lookup %>%
      dplyr::select(fips, census_state = state, census_county = county),
    by = c("corrected_fips" = "fips")
  ) %>%
  print(n = Inf)

histo_fips <- histo_fips %>%
  left_join(manual_corrections,
            by = c("state", "county"),
            relationship = "one-to-one") %>%
  mutate(fips = coalesce(fips, corrected_fips)) %>%
  dplyr::select(-corrected_fips)
histo_fips %>%
  summarise(
    total = n(),
    matched = sum(!is.na(fips)),
    unmatched = sum(is.na(fips)),
    percent_matched = mean(!is.na(fips)) * 100
  )

histo_fips %>%
  count(fips) %>%
  filter(n > 1)

histo_fips %>%
  filter(is.na(fips))

histo_fips %>%
  anti_join(census_fips, by = "fips")

histo_fips %>%
  anti_join(climate_fips, by = "fips") %>%
  dplyr::select(state, county, fips, incidence) %>%
  print(n = Inf)

climate_fips %>%
  anti_join(histo_fips, by = "fips") %>%
  dplyr::select(county_code, fips) %>%
  print(n = Inf)

histo_fips %>%
  semi_join(climate_fips, by = "fips") %>%
  nrow()

final_data <- histo_fips %>%
  dplyr::select(fips, state, county, incidence) %>%
  inner_join(climate_fips, by = "fips", relationship = "one-to-one") %>%
  arrange(state, county)

final_data %>%
  summarise(
    n_counties = n(),
    n_states = n_distinct(state),
    mean_incidence = mean(incidence),
    median_incidence = median(incidence),
    sd_incidence = sd(incidence),
    min_incidence = min(incidence),
    max_incidence = max(incidence),
    zero_incidence = sum(incidence == 0),
    percent_zero = mean(incidence == 0) * 100
  )

excluded_counties <- histo_fips %>%
  anti_join(climate_fips, by = "fips") %>%
  dplyr::select(state, county, fips, incidence) %>%
  mutate(
    exclusion_reason = case_when(
      state == "Hawaii" ~ "Incomplete historical climate coverage",
      fips == "02261" ~ "Geographic boundary incompatibility",
      fips == "51678" ~ "Missing climate records"
    )
  )

write_csv(excluded_counties, "processed_data/excluded_counties.csv")

write_csv(final_data, "processed_data/final_analytical_dataset.csv")
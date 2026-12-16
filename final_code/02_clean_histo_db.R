histo <- read_csv("data/histoplasmosis.csv")

histo_clean <- histo %>%
  rename(state = `US State`,
         county = `County Name`,
         incidence = Histoplasmosis) %>%
  mutate(state = str_squish(state), county = str_squish(county))

histo_clean %>%
  count(state, county) %>%
  filter(n > 1)

histo_clean %>%
  summarise(
    total_records = n(),
    missing = sum(is.na(incidence)),
    zero_incidence = sum(incidence == 0, na.rm = TRUE),
    positive_incidence = sum(incidence > 0, na.rm = TRUE),
    percent_zero = mean(incidence == 0, na.rm = TRUE) * 100
  )

histo_clean <- histo_clean %>%
  filter(!is.na(state) & !is.na(county) & !is.na(incidence))

write_csv(histo_clean, "processed_data/histoplasmosis_clean.csv")

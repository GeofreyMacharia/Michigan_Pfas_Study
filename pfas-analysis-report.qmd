---
title: "PFAS in Michigan Drinking Water: Distance to Listed PFAS Sites and the Hazard Index"
subtitle: "STA 418/518 Final Project: Michigan PFAS Analysis"
author: "Group members: Andrew Njiyo, Duncain Sichande, Geofrey Macharia"
format:
  html:
    theme: yeti
    toc: true
    self-contained: true
    embed-resources: true
    code-fold: true
editor: visual
execute:
  eval: true  # Evaluate code
  echo: true  # Show code
  warning: false  # Suppress warnings
  message: false  # Suppress messages
  error: true
date: today
---

# Introduction

PFAS are man-made "forever chemicals" that do not break down in the environment. The EPA **hazard index (HI)** combines four of them into one unitless number:

$$
HI = \frac{\text{PFHxS}}{10} + \frac{\text{PFNA}}{10} + \frac{\text{HFPO-DA}}{10} + \frac{\text{PFBS}}{2000} \quad \text{(each in ppt)}
$$

A hazard index above 1 exceeds the limit set in EPA's [2024 PFAS drinking water rule](https://www.federalregister.gov/documents/2024/04/26/2024-07773/pfas-national-primary-drinking-water-regulation). In May 2026 EPA [proposed rescinding](https://www.federalregister.gov/documents/2026/05/20/2026-10085/rescission-of-regulatory-determinations-and-removal-of-related-provisions-for-four-pfas-substances) the hazard index limit. We use HI = 1 only as a reference line.

We ask whether Michigan public water supply sampling locations closer to an officially listed PFAS contamination site are more likely to contain these chemicals, and whether counties with more PFAS sites have higher hazard index values.

## Hypotheses and tests of significance

We test two hypotheses at the 5% significance level ($\alpha = 0.05$). Hypothesis 1 is our primary hypothesis and Hypothesis 2 is secondary.

**Hypothesis 1** Sampling locations closer to a PFAS site are more likely to have a hazard index above 0, and have higher values.

We fit the logistic regression

$$
\text{logit}\, P(HI > 0) = \beta_0 + \beta_1 \log_2(\text{distance}) + \beta_2\, \text{municipal} + \text{sample year},
$$

where $\beta_1$ is the change in the log-odds of a hazard index above 0 for each doubling of the distance (km) to the nearest listed PFAS site. The test of significance is the one-sided Wald test of $\beta_1$:

$$ H_0: \beta_1 = 0 \quad \text{(the odds of HI > 0 do not change with distance)} $$ $$ H_1: \beta_1 < 0 \quad \text{(the odds of HI > 0 are higher closer to a site)} $$

Supporting tests compare locations within 5 km of a site with those farther away: Fisher's exact test for the share with HI \> 0, and a Wilcoxon rank-sum test of the hazard index among locations with HI \> 0 (the "higher values" part).

**Hypothesis 2** Counties with more PFAS sites have a higher maximum hazard index.

Let $\rho_S$ be the Spearman correlation between the number of listed PFAS sites in a Michigan county and the highest hazard index measured in that county. The test of significance is the one-sided Spearman correlation test across Michigan counties:

$$ H_0: \rho_S = 0 \quad \text{(no association)} $$ $$ H_1: \rho_S > 0 \quad \text{(more sites, higher maximum hazard index)} $$

# Load Packages

```{r}
library(tidyverse)
library(broom)
library(flextable)
library(ggthemes)
library(ggtext)
library(naniar)
library(plotly)

# Set ggplot theme for visualizations
theme_set(ggthemes::theme_few())

# Data source caption for the plots
data_source <- "Source: Michigan EGLE PFAS data"
```

# Datasets

We use three datasets

1.  `hazard_summary.csv`: the **highest** hazard index recorded at each public water supply sampling location (one row per location).
2.  `pfas_sites.csv`: Michigan's official list of PFAS contamination sites (one row per site).
3.  `census_data_county_2009-2024.csv`: U.S. Census Bureau American Community Survey (ACS) 5-year county estimates. We use the most recent 2024 data.

# Data Cleaning

## Importing the data

```{r}
# Repo URL
base_url <- "https://raw.githubusercontent.com/dilernia/STA418-518/refs/heads/main/Data/"

# Importing CSV files 
hazard_raw <- read_csv(paste0(base_url, "hazard_summary.csv"),
                       col_types = cols(geoid = col_character()))

sites_raw <- read_csv(paste0(base_url, "pfas_sites.csv"),
                      col_types = cols(geoid = col_character()))

census_raw <- read_csv(paste0(base_url, "census_data_county_2009-2024.csv"),
                       col_types = cols(geoid = col_character()))

# Number of rows and columns
dim(hazard_raw)
dim(sites_raw)
dim(census_raw)
```

Lets take glimpse at the data

```{r}
library(skimr)
# Skim through hazard data 
skim(hazard_raw)
```

- There are 11 columns and 1610 rows.
- `geoid` contains 71 missing rows, `system_name` contains 9 missing rows.

```{r}
# Skim PFAS sites
skim(sites_raw)

```

- `county` and `address` have each one missing value.

```{r}
# Demographics data
skim(census_raw)
```

- `median_income` has 7 missing, `median_monthly_rent_cost` has 47 missing and `median_monthly_home_cost` has 22 missing and `prop_poverty` has a single value.

## Cleaning each data set

```{r}
# Water samples: Michigan locations and outcome variables
hazard <- hazard_raw |>
  filter(is.na(geoid) | str_starts(geoid, "26")) |>    # 26 = Michigan
  mutate(location_id   = row_number(),
         any_detect    = hazard_index > 0,             # at least one chemical detected
         exceeds_limit = hazard_index > 1,             # above the EPA limit of 1
         municipal     = system_type == "MUN")

# drop staff contact columns 
sites <- sites_raw |>
  select(-site_lead, -site_lead_email, -site_lead_phone)

# filter for Michigan counties in 2024, with relevant demographics 
census_mi <- census_raw |>
  filter(year == 2024, str_starts(geoid, "26")) |>
  select(geoid, county_state, population, median_income, prop_poverty)

```

Our analysis has **`r nrow(hazard)` sampling locations**. Of these, `r sum(hazard$any_detect)` (`r round(100 * mean(hazard$any_detect), 1)`%) have a hazard index above 0, and `r sum(hazard$exceeds_limit)` exceed the EPA limit of 1.

# Merging Data Sets

We build one joined dataset, `pfas_joined`, with one row per sampling location.

**Join 1: nearest PFAS site.** We pair every sampling location with every PFAS site using `cross_join()`, compute the distance between them, and keep the closest site. We write a small function for the great-circle (haversine) distance in km.

```{r}
# Using location, Distance in km between two points given in degrees (haversine formula)
haversine_km <- function(lat1, lon1, lat2, lon2) {
  rad <- pi / 180
  a <- sin((lat2 - lat1) * rad / 2)^2 +
    cos(lat1 * rad) * cos(lat2 * rad) * sin((lon2 - lon1) * rad / 2)^2
  2 * 6371 * asin(sqrt(a))
}

# Every location paired with every site, then keep the nearest site
nearest_site <- hazard |>
  select(location_id, latitude, longitude) |>
  cross_join(sites |>
               select(nearest_facility = facility, nearest_type = type,
                      nearest_listed = facility_date,
                      site_lat = latitude, site_lon = longitude)) |>
  mutate(dist_km = haversine_km(latitude, longitude, site_lat, site_lon)) |>
  group_by(location_id) |>
  slice_min(dist_km, n = 1, with_ties = FALSE) |>
  ungroup() |>
  select(location_id, nearest_facility, nearest_type, nearest_listed, dist_km)
```

**Join 2: county site counts.** We count the PFAS sites in each county.

```{r}
# Number of PFAS sites in each county
county_sites <- sites |>
  count(geoid, name = "n_sites")
```

**Join 3: census demographics.** We add the 2024 county population, median income and poverty rate.

```{r}
# Joined dataset: locations + nearest site + county site counts + census
pfas_joined <- hazard |>
  left_join(nearest_site, by = join_by(location_id)) |>
  left_join(county_sites, by = join_by(geoid)) |>
  left_join(census_mi, by = join_by(geoid)) |>
  mutate(n_sites = if_else(is.na(geoid), NA, replace_na(n_sites, 0L)),  # no match = 0 sites
         sites_per_100k = 100000 * n_sites / population,                # adjust for population
         dist_band = cut(dist_km, breaks = c(0, 2, 5, 10, 20, Inf),
                         labels = c("0-2 km", "2-5 km", "5-10 km", "10-20 km", "Over 20 km")),
         proximity = factor(if_else(dist_km <= 5, "Within 5 km", "More than 5 km"),
                            levels = c("Within 5 km", "More than 5 km")))

# Check: the joins did not add or drop rows
nrow(hazard) == nrow(pfas_joined)
```

## Skim the joined dataset

```{r}
# Skim
skim(pfas_joined)
```

# Data Dictionary

```{r}
# Creating data dictionary for the final joined dataset
data_dictionary <- tibble(Variable = colnames(pfas_joined),
                          Description = c("County code: 2-digit state FIPS code + 3-digit county FIPS code (Michigan = 26)",
                                          "Latitude of the sampling location (decimal degrees)",
                                          "Longitude of the sampling location (decimal degrees)",
                                          "Name of the public water supply system",
                                          "Type of water system (MUN = municipal, SCH = school, INDUS = industry, CHLCMP = children's camp, DAYCARE = child care, MEDCAR = medical care, ...)",
                                          "Date of the sample with the location's highest hazard index",
                                          "PFHxS concentration (parts per trillion)",
                                          "PFNA concentration (parts per trillion)",
                                          "HFPO-DA (GenX) concentration (parts per trillion)",
                                          "PFBS concentration (parts per trillion)",
                                          "Highest hazard index at the location: PFHxS/10 + PFNA/10 + HFPO-DA/10 + PFBS/2000 (unitless; above 1 exceeds the EPA limit)",
                                          "Unique ID for each sampling location (created)",
                                          "TRUE if the hazard index is above 0, i.e. PFAS was detected (created)",
                                          "TRUE if the hazard index is above the EPA limit of 1 (created)",
                                          "TRUE if the system is municipal, system_type = MUN (created)",
                                          "Name of the nearest listed PFAS site (from the sites data)",
                                          "Kind of site of the nearest PFAS site (landfill, industrial, plating, airport, military, ...)",
                                          "Date the nearest PFAS site was listed on the Michigan PFAS Response website",
                                          "Distance from the location to the nearest listed PFAS site (km, created)",
                                          "Number of listed PFAS sites in the county (created from the sites data)",
                                          "County and state name (census, e.g. Kent County, Michigan)",
                                          "County population, 2018-2022 American Community Survey (census)",
                                          "County median household income in US dollars, 2018-2022 (census)",
                                          "Proportion of people in the county below the poverty line, 2018-2022 (census)",
                                          "PFAS sites in the county per 100,000 residents (created)",
                                          "Distance to the nearest site in bands: 0-2, 2-5, 5-10, 10-20, over 20 km (created)",
                                          "Within 5 km or more than 5 km from the nearest site (created)"))
```

```{r}
# Reviewing with flextable
flextable::flextable(data_dictionary) |> 
  autofit()
```

# String Manipulation

We clean three text columns with `stringr`:

```{r}
# Cleaning system names, nearest site types and county names
pfas_joined <- pfas_joined |>
  mutate(system_name  = str_to_title(str_squish(system_name)),
         nearest_type = str_replace(str_to_title(nearest_type), "Drycleaner", "Dry Cleaner"),
         county       = str_remove(county_state, " County, Michigan"))

```

```{r}
# Cleaning for the site list 
sites <- sites |>
  mutate(type = str_replace(str_to_title(type), "Drycleaner", "Dry Cleaner"))

```

```{r}
# Distinct values before and after cleaning
tibble(Variable = c("system_name", "site type"),
       Before   = c(n_distinct(hazard$system_name), n_distinct(sites_raw$type)),
       After    = c(n_distinct(pfas_joined$system_name), n_distinct(sites$type))) |>
  flextable() |>
  autofit()
```

```{r}
# System names that changed (raw names come from hazard, same rows as pfas_joined)
tibble(Before = hazard$system_name, After = pfas_joined$system_name) |>
  filter(Before != After) |>
  distinct() |>
  slice_head(n = 10) |>
  flextable() |>
  autofit()

```

```{r}
# Site types before and after cleaning, with counts
tibble(Before = sites_raw$type, After = sites$type) |>
  count(Before, After) |>
  flextable() |>
  set_caption("Site types before and after cleaning") |>
  autofit()
```

```{r}
# County names 
pfas_joined |>
  filter(!is.na(county_state)) |>
  distinct(Before = county_state, After = county) |>
  slice_head(n = 10) |>
  flextable() |>
  set_caption("County names before and after cleaning (first 10)") |>
  autofit()
```

# Date time functions

Both dates are stored as text such as `2020/12/14 00:00:00+00`. We convert them with `ymd_hms()` and `as_date()`, take the year with `year()`, and use `interval()` to find how long after its nearest site was listed each location was sampled.

```{r}
pfas_joined <- pfas_joined |>
  mutate(sample_date    = as_date(ymd_hms(sample_date)),     
         nearest_listed = as_date(ymd_hms(nearest_listed)),
         sample_year    = year(sample_date),                 
         listed_year    = year(nearest_listed),              # year the nearest site was listed
         years_after_listing = time_length(interval(nearest_listed, sample_date), "years"))

# Detection rate by year of the recorded sample
pfas_joined |>
  group_by(sample_year) |>
  summarize(Locations  = n(),
            `HI > 0 (%)` = 100 * mean(any_detect),
            `Municipal (%)` = 100 * mean(municipal)) |>
  flextable() |>
  colformat_double(j = c("HI > 0 (%)", "Municipal (%)"), digits = 1) |>
  autofit()
```

Among locations whose nearest site has a listing date, `r round(100 * mean(pfas_joined$years_after_listing < 0, na.rm = TRUE), 1)`% were sampled **before** that site was listed.

# Exploratory Data Analysis

## Missing data

```{r}
#| label: fig-miss-hazard
#| fig-cap: "Number of missing values in each variable of the water sample data."

# Missing values by variable: water samples
gg_miss_var(hazard_raw) +
  labs(title = "Missing values by variable in the water sample data",
       y = "Number of missing values")
```

**Interpretation:** Only two variables in the water sample data have missing values. `geoid` is missing for `r sum(is.na(hazard_raw$geoid))` locations and `system_name` for `r sum(is.na(hazard_raw$system_name))`. The chemical results, the hazard index and the coordinates are complete. Locations without a `geoid` still have coordinates, so they stay in our distance analysis.

```{r}
#| label: fig-miss-sites
#| fig-cap: "Number of missing values in each variable of the PFAS sites data."

# Missing values by variable: PFAS sites
gg_miss_var(sites_raw) +
  labs(title = "Missing values by variable in the PFAS sites data",
       y = "Number of missing values")
```

**Interpretation:** The three description columns (`site_background`, `drinking_water_information`, `anticipated_activities`) are missing together for `r sum(is.na(sites_raw$site_background))` of `r nrow(sites_raw)` sites, so only some sites have a written description. `facility_date` is missing for `r sum(is.na(sites_raw$facility_date))` sites, which only impacts the listing-date summary above.

## The hazard index outcome

```{r}
# How many locations fall in each hazard index category?
pfas_joined |>
  mutate(category = case_when(hazard_index == 0 ~ "0 (none detected)",
                              hazard_index <= 1 ~ "Above 0, up to 1",
                              TRUE ~ "Above 1 (exceeds EPA limit)")) |>
  count(category) |>
  mutate(Percent = 100 * n / sum(n)) |>
  flextable() |>
  colformat_double(digits = 1) |>
  autofit()
```

The hazard index is 0 for most locations and highly skewed (maximum `r round(max(pfas_joined$hazard_index), 1)`). We therefore model whether the index is above 0.

# Tables of Summary Statistics

```{r}
#| label: tbl-distance

# Summary by distance band
table_distance <- pfas_joined |>
  group_by(`Distance to nearest site` = dist_band) |>
  summarize(Locations      = n(),
            `HI > 0 (%)`   = 100 * mean(any_detect),
            `HI > 1 (%)`   = 100 * mean(exceeds_limit),
            `Median HI if > 0` = median(hazard_index[any_detect]))

table_distance |>
  flextable() |>
  colformat_double(digits = 2) |>
  autofit()
```

**Interpretation:** @tbl-distance shows that the share of locations with a hazard index above 0 falls from `r round(table_distance[["HI > 0 (%)"]][1], 1)`% within 2 km of a site to `r round(table_distance[["HI > 0 (%)"]][5], 1)`% beyond 20 km. Those exceeding the EPA limit are most common within 2 km (`r round(table_distance[["HI > 1 (%)"]][1], 1)`%). Among locations with a detection, the median hazard index does not fall steadily with distance: it is highest within 2 km (`r round(table_distance[["Median HI if > 0"]][1], 2)`), lowest at 2-5 km (`r round(table_distance[["Median HI if > 0"]][2], 2)`) and `r round(table_distance[["Median HI if > 0"]][5], 2)` beyond 20 km.

```{r}
#| label: tbl-systems
#| tbl-cap: "Detection rate and distance to the nearest PFAS site by water system type."

# Summary by system type 
pfas_joined |>
  mutate(system_type = fct_lump_min(system_type, min = 50),     # types with fewer than 50 locations -> Other
         system_type = fct_recode(system_type,
                                  "Municipal"             = "MUN",
                                  "School"                = "SCH",
                                  "Industry"              = "INDUS",
                                  "Children's camp"       = "CHLCMP",
                                  "Child care"            = "DAYCARE",
                                  "Medical care"          = "MEDCAR",
                                  "Other" = "Other")) |>
  group_by(`System type` = system_type) |>
  summarize(Locations              = n(),
            `HI > 0 (%)`           = 100 * mean(any_detect),
            `Median distance (km)` = median(dist_km),
            `Within 5 km (%)`      = 100 * mean(proximity == "Within 5 km")) |>
  arrange(desc(`HI > 0 (%)`)) |>
  flextable() |>
  colformat_double(digits = 1) |>
  autofit()
```

**Interpretation:** @tbl-systems shows that municipal systems (MUN) have by far the highest detection rate, about three times that of any other system type, while their distance to the nearest site is similar to the other types. From this, we are able to identify that system type is related to detection, this is a critical feature for the Logistic regression model.

```{r}
#| label: tbl-county
#| tbl-cap: "Michigan counties grouped by number of listed PFAS sites: demographics, sampling and the county maximum hazard index (medians across counties)."

# One row per county
county_summary <- pfas_joined |>
  filter(!is.na(geoid)) |>
  group_by(geoid, county) |>
  summarize(n_sites        = first(n_sites),
            sites_per_100k = first(sites_per_100k),
            population     = first(population),
            median_income  = first(median_income),
            prop_poverty   = first(prop_poverty),
            n_samples      = n(),
            max_hi         = max(hazard_index),
            .groups = "drop")

# Summary by number of sites in the county
county_summary |>
  mutate(site_group = cut(n_sites, breaks = c(-Inf, 0, 2, 5, Inf),
                          labels = c("0", "1-2", "3-5", "6 or more"))) |>
  group_by(`PFAS sites` = site_group) |>
  summarize(Counties               = n(),
            Population             = median(population),
            `Median income ($)`    = median(median_income),
            `Poverty (%)`          = 100 * median(prop_poverty),
            `Sampling locations`   = median(n_samples),
            `Max HI`               = median(max_hi)) |>
  flextable() |>
  colformat_double(j = c("Population", "Median income ($)"), digits = 0, big.mark = ",") |>
  colformat_double(j = c("Poverty (%)", "Sampling locations"), digits = 1) |>
  colformat_double(j = "Max HI", digits = 3) |>
  autofit()
```

**Interpretation:** @tbl-county covers all `r nrow(county_summary)` Michigan counties. Counties with more PFAS sites have a higher median maximum hazard index, but they are also much more populous and have many more sampling locations.

# Data Visualizations

```{r}
#| label: fig-site-types
#| fig-cap: "Number of listed PFAS sites in Michigan by site type."

# Bar chart of site types
sites |>
  count(type) |>
  ggplot(aes(x = n, y = fct_reorder(type, n))) +
  geom_col(fill = "#0072B2") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(title = "Listed PFAS sites in Michigan by site type",
       x = "Number of sites",
       y = "Site type",
       caption = data_source)
```

**Interpretation:** Each bar is the number of listed sites of one type after cleaning. Landfills (`r sum(sites$type == "Landfill")` sites) and industrial facilities (`r sum(sites$type == "Industrial")`) make up most of the `r nrow(sites)` sites, followed by plating and Wastewater sites.

```{r}
#| label: fig-distance-hist
#| fig-cap: "Distribution of the distance from each sampling location to its nearest listed PFAS site."

# Histogram of distance to the nearest site
pfas_joined |>
  ggplot(aes(x = dist_km)) +
  geom_histogram(binwidth = 2.5, boundary = 0, color = "white", fill = "#0072B2") +
  geom_vline(xintercept = 5, linetype = "dashed", color = "#D55E00") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(title = "Distance from sampling locations to the nearest listed PFAS site",
       subtitle = "Dashed line: 5 km",
       x = "Distance to nearest PFAS site (km)",
       y = "Number of sampling locations",
       caption = data_source)
```

**Interpretation:** Distance is right-skewed. The median location is `r round(median(pfas_joined$dist_km), 1)` km from its nearest site, `r round(100 * mean(pfas_joined$dist_km <= 5), 1)`% are within 5 km, and the farthest is `r round(max(pfas_joined$dist_km))` km away.

```{r}
#| label: fig-detect-band
#| fig-cap: "Proportion of sampling locations with a hazard index above 0, by distance band."

# Stacked proportion bar chart: detection status by distance band
pfas_joined |>
  mutate(status = if_else(any_detect, "HI above 0", "HI equal to 0")) |>
  ggplot(aes(x = dist_band, fill = status)) +
  geom_bar(position = "fill") +
  scale_fill_manual(values = c("HI above 0" = "#D55E00", "HI equal to 0" = "#56B4E9")) +
  scale_y_continuous(labels = scales::label_percent(), expand = expansion(mult = c(0, 0))) +
  labs(title = "Hazard index status by distance to the nearest PFAS site",
       x = "Distance to nearest PFAS site",
       y = "Percent of sampling locations",
       fill = "Hazard index",
       caption = data_source)
```

**Interpretation:** Each bar is one distance band, split by whether the location's hazard index is above 0. The orange share (HI above 0) is largest in the 0-2 km band and shrinks as distance grows, implying that proximity to a PFAS site impacts the Hazard Index.

```{r}
#| label: fig-box-positive
#| fig-cap: "Hazard index among locations with a hazard index above 0, within 5 km and more than 5 km from the nearest PFAS site (log scale)."

# Side-by-side box plots of the hazard index among detections
pfas_joined |>
  filter(any_detect) |>
  ggplot(aes(x = proximity, y = hazard_index, fill = proximity)) +
  geom_boxplot() +
  geom_hline(yintercept = 1, linetype = "dashed") +
  scale_y_log10(labels = scales::label_number(drop0trailing = TRUE)) +
  scale_fill_manual(values = c("#E69F00", "#56B4E9")) +
  labs(title = "Hazard index among locations with HI above 0, by distance group",
       subtitle = "Dashed line: EPA limit (HI = 1)",
       x = "Distance to nearest PFAS site",
       y = "Hazard index (log scale)",
       caption = data_source) +
  theme(legend.position = "none")
```

**Interpretation:** Only the `r sum(pfas_joined$any_detect)` locations with a hazard index above 0 are shown. The boxes overlap heavily and the medians are almost the same, so once PFAS is detected its level does not look clearly higher near a site.

```{r}
#| label: fig-year-line
#| fig-cap: "Percent of locations with a hazard index above 0 by year of the recorded sample."

# Line chart of detection rate by sample year
pfas_joined |>
  group_by(sample_year) |>
  summarize(pct_detect = 100 * mean(any_detect), n = n()) |>
  ggplot(aes(x = sample_year, y = pct_detect, group = 1)) +
  geom_line(color = "#009E73", linewidth = 1) +
  geom_point(color = "#009E73", size = 3) +
  geom_text(aes(label = paste0("n = ", n)), vjust = -1, size = 3.5) +
  scale_y_continuous(limits = c(0, 100)) +
  labs(title = "Percent of locations with a hazard index above 0, by sample year",
       x = "Year of the recorded sample",
       y = "Locations with HI > 0 (%)",
       caption = data_source)
```

**Interpretation:** This is a cumulative sum of PFAS sides over time. Increasing from 918 to 1605.

```{r}
#| label: fig-county-bubbles
#| fig-cap: "Highest hazard index in each Michigan county against its number of known PFAS sites. Hover over a bubble for the county's details."

# Hover text for each county
county_bubbles <- county_summary |>
  mutate(worst_result = if_else(max_hi > 1, "Above the safety limit", "At or below the limit"),
         hover = paste0("<b>", county, " County</b>",
                        "<br>Known PFAS sites: ", n_sites,
                        "<br>Highest hazard index: ", round(max_hi, 3),
                        "<br>Water sources tested: ", n_samples,
                        "<br>Population: ", scales::comma(population)))

# Bubble chart: size = water sources tested, colour = above or below the safety limit
county_bubble_plot <- county_bubbles |>
  ggplot(aes(x = n_sites, y = max_hi, size = n_samples, color = worst_result, text = hover)) +
  geom_point(alpha = 0.7, position = position_jitter(width = 0.2, height = 0, seed = 418)) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 0.01),
                     breaks = c(0, 0.1, 1, 10, 30),
                     labels = c("0", "0.1", "1", "10", "30")) +
  scale_size_continuous(range = c(2, 12), guide = "none") +   # bubble size explained on hover
  scale_color_manual(values = c("Above the safety limit" = "#D55E00",
                                "At or below the limit" = "#0072B2")) +
  labs(title = "Hazard index per County by Number of PFAS sites",
       x = "Number of PFAS sites in county (bubble size = water sources tested)",
       y = "Highest hazard index in county",
       color = "County's highest reading")

# Interactive version: hover over a bubble to see the county's details
ggplotly(county_bubble_plot, tooltip = "text") |>
  layout(legend = list(orientation = "h", x = 0, y = -0.2))
```

```{r}
#| label: fig-top10
#| fig-cap: "The 10 Michigan counties with the maximum hazard index, labelled with their number of listed PFAS sites."

# Lollipop chart of the 10 counties with the  maximum hazard index
county_summary |>
  slice_max(max_hi, n = 10) |>
  ggplot(aes(x = max_hi, y = fct_reorder(county, max_hi))) +
  geom_segment(aes(x = 0, xend = max_hi, yend = county), color = "grey60") +
  geom_point(color = "#D55E00", size = 3) +
  geom_text(aes(label = paste(n_sites, if_else(n_sites == 1, "site", "sites"))),
            hjust = -0.3, size = 3.5) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(title = "Top 10 Michigan counties by maximum Hazard Index",
       subtitle = "Dashed line: EPA limit (HI = 1)",
       x = "Maximum Hazard Index",
       y = "County",
       caption = data_source)
```

**Interpretation:** Orange points (HI above 0) cluster in the southern Lower Peninsula, where most listed sites (black triangles) are. Detections are rare in the north and the Upper Peninsula, where sites are sparse. Nearby locations often share water sources, so they are not fully independent. This makes the p-values below somewhat optimistic.

## Interactive map

```{r}
# Loading packages
library(leaflet)
library(sf)
library(htmltools)
library(crosstalk)
```

```{r}
# Leaflet choropleth + markers for the PFAS report, in the "Creating Maps with R" class format.
# Uses pfas_joined (from the report) and the cleaned sites table.
# Packages (add to the Load Packages chunk): leaflet, sf, htmltools, crosstalk

 
# Downloading county-level shape files from US Census Bureau
if(!file.exists("cb_2018_us_county_500k.zip")) {
  download.file(url = "https://www2.census.gov/geo/tiger/GENZ2018/shp/cb_2018_us_county_500k.zip",
                destfile = "cb_2018_us_county_500k.zip")
}
 
# Create directory for geospatial files
if(!dir.exists("geo_files")) {
  dir.create("geo_files")
}
 
# Unzipping files
utils::unzip("cb_2018_us_county_500k.zip",
             exdir = "geo_files")
 
# Loading the shapefiles and keeping Michigan counties (state FIPS 26)
county_shape <- st_read("geo_files/cb_2018_us_county_500k.shp",
                        quiet = TRUE) |>
  dplyr::filter(STATEFP == "26")
```

```{r}
# Share of each county's sampling locations with HI > 0
county_rates <- pfas_joined |>
  filter(!is.na(geoid)) |>
  group_by(geoid) |>
  summarize(pct_detect  = 100 * mean(any_detect),
            n_locations = n(),
            n_sites     = first(n_sites))
 
# Merge shape and PFAS county data
map_data <- county_shape |>
  dplyr::left_join(county_rates, by = c("GEOID" = "geoid"))
 
# Setting tile provider (free, no API key needed)
tile_provider <- "OpenStreetMap.HOT"
 
# Quantitative variable
my_variable <- round(map_data$pct_detect, 1)
 
```

```{r}

# Creating labels using str_glue
labels <- map_data |>
  dplyr::mutate(
    labels = str_glue(
      "<strong>{NAME} County</strong><br/>",
      "Locations with HI > 0: {round(pct_detect, 1)}% of {n_locations}<br/>",
      "Listed PFAS sites: {n_sites}"
    ) |>
      map(htmltools::HTML)
  ) |>
  dplyr::pull(labels)
 
bins <- c(0, 1, 10, 20, 35)
pal <- colorBin("YlOrRd", domain = my_variable, bins = bins)
```

```{r}
# Sampling locations with popups, colour and a distance band to filter on
pfas_points <- pfas_joined |>
  arrange(any_detect) |>   # detections drawn last, on top
  mutate(point_color = if_else(any_detect, "#D55E00", "#56B4E9"),
         popup_label = paste0("<b>", system_name, "</b>",
                              "<br><b>Hazard index:</b> ", round(hazard_index, 3),
                              "<br><b>Nearest PFAS site:</b> ", nearest_facility,
                              "<br><b>Distance:</b> ", round(dist_km, 1), " km"))
 
# Defining shared data so the dropdown can filter the points
shared_data <- SharedData$new(pfas_points, group = "pfas_map")
 
# Create the dropdown menu (select several bands to build a radius, e.g. 0-2 km + 2-5 km = within 5 km)
filter_widget <- filter_select(id = "band_filter",
                               label = "Distance to nearest PFAS site",
                               sharedData = shared_data,
                               group = ~dist_band)
 

# Detection rate per 100 locations within 5 km of a listed site and beyond 5 km
rate_near <- round(100 * mean(pfas_joined$any_detect[pfas_joined$proximity == "Within 5 km"]))
rate_far  <- round(100 * mean(pfas_joined$any_detect[pfas_joined$proximity == "More than 5 km"]))

# Static summary box shown on the map
summary_text <- paste0(
  "<b>Is water near a known PFAS site more likely to contain PFAS?</b><br>",
  "Within 5 km of a listed site: <b>", rate_near, " in every 100</b> water sources had PFAS.<br>",
  "Farther than 5 km: <b>", rate_far, " in every 100</b>.")
```

```{r}
# Create the leaflet map
pfas_leaflet <- shared_data |>
  leaflet(height = 700) |>
  setView(lng = -85.5, lat = 44.5, zoom = 6) |>
  addProviderTiles(provider = tile_provider) |>
  addPolygons(
    data = map_data,
    fillColor = ~pal(my_variable),
    weight = 0.80,
    opacity = 1,
    color = "black",
    fillOpacity = 0.6,
    highlightOptions = highlightOptions(color = "#666"),
    label = labels,
    labelOptions = labelOptions(textsize = "15px")) |>
  addCircleMarkers(
    lng = ~longitude, lat = ~latitude,
    radius = 5,
    weight = 1,
    color = "white",
    fillColor = ~point_color,
    fillOpacity = 0.9,
    popup = ~popup_label,
    label = ~lapply(popup_label, htmltools::HTML)) |>
  addCircleMarkers(
    data = sites,
    lng = ~longitude, lat = ~latitude,
    radius = 2,
    stroke = FALSE,
    color = "black",
    fillOpacity = 1,
    label = ~facility) |>
  addLegend(pal = pal,
            values = my_variable,
            opacity = 0.7,
            title = "County locations<br>with HI > 0 (%)",
            position = "bottomright") |>
  addLegend(colors = c("#ED2100", "#56B4E9", "black"),
            labels = c("PFAS detected (HI > 0)", "None detected", "Listed PFAS site"),
            title = "Sampling locations",
            position = "bottomleft") |>
  addControl(htmltools::div(id = "filter-container",
                            style = "background: rgba(255,255,255,0.8); padding: 10px; border-radius: 5px; width: 260px;",
                            filter_widget,
                            htmltools::HTML(summary_text)),
             position = "topright") |>
  htmlwidgets::onRender("
    function(el, x) {
      var container = document.getElementById('filter-container');
      L.DomEvent.disableScrollPropagation(container);
      L.DomEvent.disableClickPropagation(container);
    }
  ")
 

```

```{r}
# Print the map
pfas_leaflet
```

# Hypothesis Tests

## Hypothesis 1: logistic regression

```{r}
#| label: tbl-h1-model
#| tbl-cap: "Logistic regression for a hazard index above 0: odds ratios with 95% confidence intervals and two-sided p-values."

# Logistic regression: distance (log2), municipal and sample year
h1_model <- glm(any_detect ~ log2(dist_km) + municipal + sample_year,
                data = pfas_joined, family = binomial)

# Odds ratios with 95% confidence intervals
h1_results <- tidy(h1_model, exponentiate = TRUE, conf.int = TRUE)

h1_results |>
  flextable() |>
  colformat_double(digits = 3) |>
  autofit()

# Distance row and its one-sided p-value for H1: beta_1 < 0
h1_distance <- h1_results |> filter(term == "log2(dist_km)")
h1_p_one_sided <- pnorm(h1_distance$statistic)
h1_p_one_sided
```

**Decision:** The one-sided p-value for $\beta_1$ is `r format.pval(h1_p_one_sided, digits = 3)`, which is less than 0.05, so we reject $H_0$.

**Interpretation:** After adjusting for municipal status and sample year, each doubling of the distance to the nearest PFAS site multiplies the odds of a hazard index above 0 by `r round(h1_distance$estimate, 2)` (95% CI `r round(h1_distance$conf.low, 2)` to `r round(h1_distance$conf.high, 2)`). That is, the odds fall by about `r round(100 * (1 - h1_distance$estimate))`% per doubling. We have sufficient evidence at the 5% level that locations closer to a listed PFAS site are more likely to have PFAS detected.

## Non-parametric Tests for Hypothesis 1

```{r}
# Fisher's exact test: within 5 km vs farther, HI > 0 or not (one-sided)
h1_fisher <- fisher.test(table(pfas_joined$proximity,
                               factor(pfas_joined$any_detect, levels = c(TRUE, FALSE))),
                         alternative = "greater")

# Wilcoxon rank-sum test: hazard index among detections, within 5 km vs farther (one-sided)
h1_wilcox <- wilcox.test(hazard_index ~ proximity,
                         data = pfas_joined |> filter(any_detect),
                         alternative = "greater")

# Detection rate in each group
prox_rates <- pfas_joined |>
  group_by(proximity) |>
  summarize(Locations = n(),
            `HI > 0 (%)` = 100 * mean(any_detect),
            `Median HI if > 0` = median(hazard_index[any_detect]))

prox_rates |>
  flextable() |>
  colformat_double(digits = 2) |>
  autofit()

# Results of both tests
bind_rows(tidy(h1_fisher), tidy(h1_wilcox)) |>
  select(method, estimate, statistic, p.value, alternative) |>
  flextable() |>
  colformat_double(digits = 3) |>
  autofit()
```

**Fisher's exact test.** $H_0$: the odds of HI \> 0 are the same within 5 km and farther away; $H_1$: the odds are higher within 5 km. With `r round(prox_rates[["HI > 0 (%)"]][1], 1)`% of locations within 5 km having HI \> 0, against `r round(prox_rates[["HI > 0 (%)"]][2], 1)`% farther away (odds ratio `r round(h1_fisher$estimate, 2)`, p = `r format.pval(h1_fisher$p.value, digits = 3)`), we reject $H_0$. This agrees with the logistic regression.

**Wilcoxon rank-sum test.** $H_0$: among locations with HI \> 0, the hazard index has the same distribution within 5 km and farther away; $H_1$: it tends to be higher within 5 km. The p-value is `r format.pval(h1_wilcox$p.value, digits = 3)`, so we fail to reject $H_0$. The "higher values" part of Hypothesis 1 is not supported: distance is linked to **whether** PFAS is found. Once a PFAS site is found then distance becomes less relevant.

## Hypothesis 2: Spearman correlation

```{r}
# One-sided Spearman correlation test (exact = FALSE because of ties)
h2_test <- cor.test(county_summary$n_sites, county_summary$max_hi,
                    method = "spearman", alternative = "greater", exact = FALSE)

# Same test with sites per 100,000 residents (population-adjusted)
h2_per_capita <- cor.test(county_summary$sites_per_100k, county_summary$max_hi,
                          method = "spearman", alternative = "greater", exact = FALSE)

bind_rows(tidy(h2_test), tidy(h2_per_capita)) |>
  mutate(Measure = c("Number of sites", "Sites per 100,000 residents")) |>
  select(Measure, estimate, p.value, method, alternative) |>
  flextable() |>
  colformat_double(digits = 3) |>
  autofit()
```

**Decision:** Across the `r nrow(county_summary)` Michigan counties, the Spearman correlation between the number of PFAS sites and the county maximum hazard index is `r round(h2_test$estimate, 3)` with a one-sided p-value of `r format.pval(h2_test$p.value, digits = 3)`. This is less than 0.05, so we reject $H_0$.

**Interpretation:** We have sufficient evidence at the 5% level that counties with more listed PFAS sites tend to have a higher maximum hazard index. When we adjust for population (sites per 100,000 residents), the correlation drops to `r round(h2_per_capita$estimate, 3)` (p = `r format.pval(h2_per_capita$p.value, digits = 3)`). Part of the association therefore reflects larger counties having more sites and more sampling locations.

# Permutation or Randomization Test

We compute an observed test statistic, shuffle the group labels many times with `sample()` in a `for` loop, store the statistic from each shuffle, and compare the observed value to this null distribution. It suits our data because the outcomes are binary or highly skewed, so we do not rely on the normality assumption of the $t$-test.

## Hypothesis 1: detection within 5 km versus farther

Let $p_{\le 5}$ and $p_{>5}$ be the proportions of locations with a hazard index above 0 within 5 km and more than 5 km from the nearest PFAS site. The mean of a 0/1 variable is a proportion, so we can use the two-sample $t$ statistic.

$$ H_0: p_{\le 5} = p_{>5} $$ $$ H_1: p_{\le 5} > p_{>5} $$

```{r}
# 0/1 outcome for the t-test
h1_perm_data <- pfas_joined |>
  mutate(any_detect_num = as.numeric(any_detect)) |>
  select(any_detect_num, proximity)

# Two-sample t-test on the observed data
ttest_result <- t.test(formula = any_detect_num ~ proximity,
                       data = h1_perm_data,
                       alternative = "greater")

# Display results of the t-test
ttest_result |>
  broom::tidy() |>
  flextable() |>
  colformat_double(digits = 3) |>
  autofit()
```

```{r}
set.seed(648)

# Number of permutations to do
n_permutations <- 500

# Instantiating vector for test statistics
permutation_statistics <- vector(length = n_permutations)

# Calculating t-test statistic for each permutation
for(p in 1:n_permutations) {
  permutation_statistics[p] <- t.test(formula = any_detect_num ~ proximity,
                                      alternative = "greater",
                                      data = h1_perm_data |>
    mutate(proximity = sample(proximity, replace = FALSE))) |>
    broom::tidy() |>
    pull(statistic)
}
```

```{r}
#| label: fig-perm-h1
#| fig-cap: "Randomization null distribution of the t statistic for Hypothesis 1 (500 permutations)."

# Visualizing the randomization t-test
tibble(value = permutation_statistics) |>
  ggplot(aes(x = value)) +
  geom_histogram(aes(y = after_stat(density)), color = "white") +
  geom_density(color = "turquoise", linewidth = 1) +
  stat_function(fun = function(x) {
    dt(x, df = ttest_result$parameter)
  }, color = "violet", linewidth = 1) +
  geom_vline(xintercept = ttest_result$statistic,
             color = "dodgerblue",
             linetype = "dotted") +
  geom_vline(xintercept = quantile(permutation_statistics, probs = 0.95),
             color = "firebrick",
             linetype = "solid") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(title = "Randomization null distribution: detection within 5 km vs farther",
       subtitle = paste0(
         "<span style='color:turquoise;'><b>Empirical density</b></span> vs. ",
         "<span style='color:violet;'><b>t-distribution</b></span>"
       ),
       x = "Test Statistic value",
       y = "Density") +
  theme(plot.subtitle = element_markdown())
```

**Interpretation:** The histogram is the null distribution of the $t$ statistic when the 5 km labels are shuffled at random. It is centered near 0 and follows the $t$ curve closely. The solid red line is its 95th percentile (`r round(quantile(permutation_statistics, 0.95), 2)`). The dotted blue line is our observed statistic ($t$ = `r round(ttest_result$statistic, 2)`), which lies far to the right of every shuffled value.

We can calculate the p-value for this greater than test as the proportion of randomization test statistics greater than or equal to our observed $t$-test statistic.

```{r}
randomization_pvalue <- mean(permutation_statistics >= ttest_result$statistic)
randomization_pvalue
```

**Decision:** We reject the null hypothesis at the 5% significance level since the p-value of `r randomization_pvalue` is less than 0.05 (none of the `r n_permutations` permutations was as extreme, so p \< `r 1 / n_permutations`).

**Interpretation:** We have sufficient evidence at the 5% significance level that the proportion of Michigan sampling locations with a hazard index above 0 is greater within 5 km of a listed PFAS site than more than 5 km away.

## Hypothesis 2: county site count and county maximum hazard index

We use the same procedure with the Spearman correlation as the test statistic, shuffling the county maximum hazard index across counties.

$$ H_0: \rho_S = 0 $$ $$ H_1: \rho_S > 0 $$

```{r}
set.seed(648)

# Instantiating vector for test statistics
permutation_statistics_h2 <- vector(length = n_permutations)

# Calculating the Spearman correlation for each permutation
for(p in 1:n_permutations) {
  permutation_statistics_h2[p] <- cor(county_summary$n_sites,
                                      sample(county_summary$max_hi, replace = FALSE),
                                      method = "spearman")
}
```

```{r}
#| label: fig-perm-h2
#| fig-cap: "Randomization null distribution of the Spearman correlation for Hypothesis 2 (500 permutations)."

# Visualizing the randomization test
tibble(value = permutation_statistics_h2) |>
  ggplot(aes(x = value)) +
  geom_histogram(aes(y = after_stat(density)), color = "white") +
  geom_density(color = "turquoise", linewidth = 1) +
  geom_vline(xintercept = h2_test$estimate,
             color = "dodgerblue",
             linetype = "dotted") +
  geom_vline(xintercept = quantile(permutation_statistics_h2, probs = 0.95),
             color = "firebrick",
             linetype = "solid") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(title = "Randomization null distribution: county sites vs maximum hazard index",
       subtitle = "<span style='color:turquoise;'><b>Empirical density</b></span>",
       x = "Spearman correlation",
       y = "Density") +
  theme(plot.subtitle = element_markdown())
```

**Interpretation:** The histogram shows the Spearman correlations we get when the county maximum hazard index is shuffled at random. It is centered near 0. The solid red line is its 95th percentile (`r round(quantile(permutation_statistics_h2, 0.95), 3)`) and the dotted blue line is our observed correlation (`r round(h2_test$estimate, 3)`), which lies beyond it.

```{r}
randomization_pvalue_h2 <- mean(permutation_statistics_h2 >= h2_test$estimate)
randomization_pvalue_h2
```

**Decision:** We reject the null hypothesis at the 5% significance level since the p-value of `r randomization_pvalue_h2` is less than 0.05.

**Interpretation:** We have sufficient evidence at the 5% significance level that counties with more listed PFAS sites tend to have a higher maximum hazard index. This agrees with the Spearman test.

# Bootstrapping

We use the nonparametric bootstrap from class to put 95% confidence intervals on the size of each effect. We resample with replacement, recompute the statistic each time, and take the 2.5th and 97.5th percentiles.

## Hypothesis 1: difference in detection rates

The statistic is the difference in the proportion of locations with HI \> 0: within 5 km minus more than 5 km.

```{r}
# Observed difference in proportions
observed_diff <- mean(h1_perm_data$any_detect_num[h1_perm_data$proximity == "Within 5 km"]) -
  mean(h1_perm_data$any_detect_num[h1_perm_data$proximity == "More than 5 km"])

set.seed(648)

# Number of bootstrap samples
n_boots <- 10000

# Instantiating vector for bootstrap differences
boot_diffs <- vector(length = n_boots)

# Sampling with replacement n_boots times
for(b in 1:n_boots) {
  boot_diffs[b] <- h1_perm_data |>
    slice_sample(prop = 1, replace = TRUE) |>
    summarize(diff = mean(any_detect_num[proximity == "Within 5 km"]) -
                mean(any_detect_num[proximity == "More than 5 km"])) |>
    pull(diff)
}

# Nonparametric 95% percentile CI
boot_ci_h1 <- quantile(boot_diffs, probs = c(0.025, 0.975))
boot_ci_h1
```

```{r}
#| label: fig-boot-h1
#| fig-cap: "Bootstrap distribution of the difference in detection rates (within 5 km minus more than 5 km)."

# Creating a histogram of the bootstrap distribution
tibble(diff = boot_diffs) |>
  ggplot(aes(x = diff)) +
  geom_histogram(color = "white") +
  geom_vline(xintercept = observed_diff, color = "dodgerblue",
             linetype = "dotted", linewidth = 1) +
  geom_vline(xintercept = boot_ci_h1, color = "firebrick", linewidth = 1) +
  scale_x_continuous(labels = scales::label_percent()) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(title = "Bootstrap distribution of the difference in detection rates",
       subtitle = "Dotted line: observed difference; solid lines: 95% confidence interval",
       x = "Detection rate within 5 km minus detection rate beyond 5 km",
       y = "Frequency")
```

**Interpretation:** The histogram shows the difference in detection rates across `r format(n_boots, big.mark = ",")` bootstrap samples. It is roughly bell-shaped around the observed difference of `r round(100 * observed_diff, 1)` percentage points, and the whole distribution is above 0. We are 95% confident that the true detection rate within 5 km of a listed PFAS site is between `r round(100 * boot_ci_h1[1], 1)` and `r round(100 * boot_ci_h1[2], 1)` percentage points higher than beyond 5 km.

## Hypothesis 2: Spearman correlation

```{r}
set.seed(648)

# Instantiating vector for bootstrap correlations
boot_rhos <- vector(length = n_boots)

# Resampling counties with replacement n_boots times
for(b in 1:n_boots) {
  boot_rhos[b] <- county_summary |>
    slice_sample(prop = 1, replace = TRUE) |>
    summarize(rho = cor(n_sites, max_hi, method = "spearman")) |>
    pull(rho)
}

# Nonparametric 95% percentile CI
boot_ci_h2 <- quantile(boot_rhos, probs = c(0.025, 0.975))
boot_ci_h2
```

```{r}
#| label: fig-boot-h2
#| fig-cap: "Bootstrap distribution of the Spearman correlation between county site count and county maximum hazard index."

# Creating a histogram of the bootstrap distribution
tibble(rho = boot_rhos) |>
  ggplot(aes(x = rho)) +
  geom_histogram(color = "white") +
  geom_vline(xintercept = h2_test$estimate, color = "dodgerblue",
             linetype = "dotted", linewidth = 1) +
  geom_vline(xintercept = boot_ci_h2, color = "firebrick", linewidth = 1) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(title = "Bootstrap distribution of the county Spearman correlation",
       subtitle = "Dotted line: observed correlation; solid lines: 95% confidence interval",
       x = "Spearman correlation",
       y = "Frequency")
```

**Interpretation:** The histogram shows the Spearman correlation across `r format(n_boots, big.mark = ",")` bootstrap samples of counties. It is centered near the observed value of `r round(h2_test$estimate, 3)` and is wider than the Hypothesis 1 distribution because there are only `r nrow(county_summary)` counties. We are 95% confident that the true correlation is between `r round(boot_ci_h2[1], 3)` and `r round(boot_ci_h2[2], 3)`. The interval is above 0, which agrees with the tests, but its lower end shows the association could be weak.

# Conclusion

1.  **Hypothesis 1 is supported for detection.** Locations closer to a listed PFAS site are more likely to have a hazard index above 0. The odds fall by about `r round(100 * (1 - h1_distance$estimate))`% for each doubling of distance(x2) (one-sided p = `r format.pval(h1_p_one_sided, digits = 3)`), and the Fisher, randomization and bootstrap results confirm the output.
2.  **The "higher values" part of Hypothesis 1 is not supported.** Once PFAS is detected, the hazard index is not clearly higher near a site (Wilcoxon p = `r format.pval(h1_wilcox$p.value, digits = 3)`).
3.  **Hypothesis 2 is supported.** Counties with more PFAS sites have a higher maximum hazard index (Spearman $\rho_S$ = `r round(h2_test$estimate, 2)`, p = `r format.pval(h2_test$p.value, digits = 3)`). The association is weaker per 100,000 residents (`r round(h2_per_capita$estimate, 2)`), because larger counties have more sites and more sampling locations.
4.  **Limitations.** The file keeps only each location's highest reading, so locations tested more often have more chances to show a detection. Nearby locations share water sources, so p-values are somewhat optimistic. `r round(100 * mean(pfas_joined$years_after_listing < 0, na.rm = TRUE))`% of locations were sampled before their nearest site was listed, and some sites may have been listed because of the water results. EGLE generalizes public water supply locations, so distances contain some error. The census figures are 5-year estimates.

# Data Sources and References

- Michigan EGLE public water supply hazard index summary: [`hazard_summary.csv`](https://raw.githubusercontent.com/dilernia/STA418-518/refs/heads/main/Data/hazard_summary.csv).
- Michigan EGLE PFAS sites list: [`pfas_sites.csv`](https://raw.githubusercontent.com/dilernia/STA418-518/refs/heads/main/Data/pfas_sites.csv).
- U.S. Census Bureau ACS 5-year county estimates: [`census_data_county_2009-2024.csv`](https://raw.githubusercontent.com/dilernia/STA418-518/refs/heads/main/Data/census_data_county_2009-2024.csv) and `tidycensus`
- Walker, K. and Herman, M. [`tidycensus` R package](https://CRAN.R-project.org/package=tidycensus).
- U.S. EPA, [PFAS National Primary Drinking Water Regulation (2024)](https://www.federalregister.gov/documents/2024/04/26/2024-07773/pfas-national-primary-drinking-water-regulation) and [proposed rescission of the hazard index limit (May 2026)](https://www.federalregister.gov/documents/2026/05/20/2026-10085/rescission-of-regulatory-determinations-and-removal-of-related-provisions-for-four-pfas-substances).

# Contributions of each group member

```{r}
tribble(
  ~`Group member`, ~Contributions,
  "Duncain Sichande", "Data import, cleaning, data dictionary, Merging",
  "Andrew Njiyo", "String manipulation, date-time work, summary tables, Hypothesis 1",
  "Geofrey Macharia", "Visualizations, Hypothesis 2, permutation and bootstrap, conclusions"
) |>
  flextable() |>
  autofit()
```

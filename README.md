# PFAS in Michigan Drinking Water: Distance to Listed PFAS Sites and the Hazard Index
 
**STA 418/518 Final Project, Grand Valley State University**
 
Authors: Duncain Sichande, Andrew Njiyo, Geofrey Macharia
 
PFAS ("forever chemicals") do not break down in the environment. This project asks whether Michigan public water supply sampling locations that are closer to an officially listed PFAS contamination site are more likely to contain these chemicals, and whether counties with more listed sites have higher hazard index values.
 
## Research questions
 
| | Hypothesis | Test |
|---|---|---|
| **H1** (primary) | Sampling locations closer to a PFAS site are more likely to have a hazard index above 0, and have higher values. | One-sided Wald test in a logistic regression on log2(distance); Fisher's exact test; Wilcoxon rank-sum test; randomization test; bootstrap confidence interval |
| **H2** (secondary) | Counties with more PFAS sites have a higher maximum hazard index. | One-sided Spearman correlation test; randomization test; bootstrap confidence interval |
 
All tests use a 5% significance level.
 
The **hazard index (HI)** is the EPA measure that combines four PFAS chemicals into one unitless number:
 
```
HI = PFHxS/10 + PFNA/10 + HFPO-DA/10 + PFBS/2000     (each in parts per trillion)
```
 
An HI above 1 exceeds the limit in EPA's 2024 PFAS drinking water rule. We use HI = 1 only as a reference line.
 
## Key findings
 
- **Detection is more likely near a site (H1, supported).** Of 1,605 sampling locations, 221 (13.8%) have a hazard index above 0. Each doubling of the distance to the nearest listed site multiplies the odds of a detection by 0.71 (95% CI 0.63 to 0.81), a drop of about 29%, after adjusting for municipal status and sample year. Fisher's exact test, the randomization test and the bootstrap agree. The bootstrap puts the detection rate within 5 km of a site between 6.5 and 16 percentage points higher than beyond 5 km.
- **Higher values are not clearly supported (H1, second part).** Among locations with a detection, the hazard index is not clearly higher near a site (Wilcoxon p = 0.222). Distance is linked to whether PFAS is found, not how much.
- **More sites go with a higher county maximum (H2, supported).** Across 83 Michigan counties, the Spearman correlation between the number of sites and the county maximum hazard index is 0.362 (one-sided p = 0.0004). Per 100,000 residents it drops to 0.118 (p = 0.143), so part of the association reflects larger counties having more sites and more sampling locations.
 
## Repository contents
 
| File | Description |
|---|---|
| `pfas-analysis-report.qmd` | Quarto source with all code, tables, figures and write-up |
| `pfas-analysis-report.html` | Rendered report (self-contained, open it in a browser) |
| `README.md` | This file |
 
## Data
 
All data are read directly from the course repository, so nothing needs to be downloaded by hand.
 
| Dataset | Description |
|---|---|
| `hazard_summary.csv` | Highest hazard index at each public water supply sampling location (1,610 rows) |
| `pfas_sites.csv` | Michigan's official list of PFAS contamination sites (300 rows) |
| `census_data_county_2009-2024.csv` | U.S. Census Bureau American Community Survey 5-year county estimates (2024 rows used) |
 
Source: [STA418-518 course repository](https://github.com/dilernia/STA418-518/tree/main/Data). The interactive map also downloads the U.S. Census Bureau 2018 county shapefile (`cb_2018_us_county_500k.zip`) the first time it runs.
 
## Methods in brief
 
1. **Cleaning.** Keep Michigan locations (5 out-of-state records removed), create the outcome variables (`any_detect`, `exceeds_limit`, `municipal`) and clean text columns with `stringr`.
2. **Merging.** Use `cross_join()` and the haversine formula to find each location's nearest listed PFAS site, then join county site counts and census demographics. Check that the joins do not add or drop rows.
3. **Exploration.** Missing-data plots, summary tables by distance band, system type and county, and visualizations including an interactive map.
4. **Testing.** Logistic regression, Fisher's exact test, Wilcoxon test and Spearman correlation.
5. **Resampling.** Randomization tests with 500 permutations and nonparametric bootstrap confidence intervals with 10,000 resamples.
 
## Reproducing the report
 
**Requirements:** R, [Quarto](https://quarto.org/docs/get-started/), and an internet connection (data are fetched from GitHub).
 
Install the R packages once:
 
```r
install.packages(c("tidyverse", "broom", "flextable", "ggthemes", "ggtext",
                   "naniar", "plotly", "skimr", "leaflet", "sf",
                   "htmltools", "crosstalk"))
```
 
Then render the report from the repository folder:
 
```bash
quarto render pfas-analysis-report.qmd
```
 
This produces `pfas-analysis-report.html`. Random seeds are set in the code, so permutation and bootstrap results are reproducible.
 
## Limitations
 
- Each location keeps only its **highest** hazard index reading, so locations sampled more often have more chances to show a detection.
- Nearby locations share water sources, so observations are not independent and p-values are somewhat optimistic.
- Some sites were listed after the water was sampled, and some may have been listed because of the water results.
- Water supply locations are generalized by the state, so distances contain some error.
- The county-level result (H2) is ecological. It does not show that an individual water system near more sites is at higher risk.
 
## Contributions
 
| Group member | Contributions |
|---|---|
| Duncain Sichande | Data import, cleaning, data dictionary, merging |
| Andrew Njiyo | String manipulation, date-time work, summary tables, Hypothesis 1 |
| Geofrey Macharia | Visualizations, Hypothesis 2, permutation and bootstrap, conclusions |
 
## References
 
- Michigan EGLE public water supply hazard index summary and PFAS sites list (course repository, linked above).
- U.S. EPA, [PFAS National Primary Drinking Water Regulation (2024)](https://www.federalregister.gov/documents/2024/04/26/2024-07773/pfas-national-primary-drinking-water-regulation).
- Walker, K. and Herman, M., [`tidycensus` R package](https://CRAN.R-project.org/package=tidycensus).
 

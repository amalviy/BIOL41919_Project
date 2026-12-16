# Geographic Patterns of Histoplasmosis Incidence in Relation to Historical and Contemporary Climate

## Author
Archit Malviya
Purdue University
BIOL 41919 - Data Science for Biologists

## Project Overview

This project investigates the relationship between county-level
histoplasmosis incidence and historical and contemporary climatic
conditions across the United States.

The analysis incorporates data cleaning, feature engineering,
exploratory data analysis, statistical modeling, spatial analysis,
temporal sensitivity analysis, machine learning, and biological
suitability assessment.

## Repository Structure

- data/: Original input datasets
- final_code/: R scripts used for data processing and analysis

## Data Sources

- Histoplasmosis incidence: Mazi et al. (2023)
- Temperature: NOAA nClimDiv
- Precipitation: NOAA nClimDiv
- County-to-climate-division mapping file

## Analysis Workflow

1. Climate database cleaning
2. Histoplasmosis database cleaning
3. Feature engineering
4. Database integration
5. Exploratory data analysis
6. Statistical modeling
7. Advanced regression
8. Temporal analysis
9. Spatial analysis
10. Temporal sensitivity analysis
11. Machine learning preparation
12. Machine learning training
13. Machine learning evaluation
14. Biological suitability analysis

## Software

All analyses were conducted using R and RStudio.

## Interpretation

This project investigates climatic associations with the geographic
distribution of histoplasmosis incidence rather than establishing
causal relationships.

## Reproduction candidate for commit aa44520

This copy includes the original four input files. The amended scripts have been reviewed statically and still require an R run. Use a fresh extraction for each attempt. Run from the directory containing run_all.R. In R, install the dependencies once.

```r
install.packages(c("tidyverse","lubridate","tigris","sf","ggplot2","modelr","broom","glm2","car","spdep","spatialreg","patchwork","tidymodels","ranger","rpart","dplyr","yardstick"))
```

With Rscript on your path, use a terminal.

```sh
Rscript --vanilla run_all.R > run.log 2>&1
```

The runner parses the scripts and executes them in one session because some stages use objects from earlier stages. Use dplyr 1.1 or newer. 
Census shapes require internet or a populated tigris cache. Spatial permutations and forest tuning can take substantial time. Check run.log for the first failing script. Inspect results/paper_checks.csv for selected matches at the precision printed in .html report. The file is incremental. A complete run has 52 checks. Session information is saved after each successful stage.
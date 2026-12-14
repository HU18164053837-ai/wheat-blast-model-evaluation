# Source data and redistribution status

## Files

- `01_disease_field_studies.csv`: 143 field experiments conducted from 2012 to 2020 across 11 Brazilian locations in six states.
- `02_daily_weather.csv`: 8,151 daily records, corresponding to 57 days per experiment from 28 days before to 28 days after heading.

The tables are linked by the `study` identifier.

## Main fields

The disease table contains the experiment identifier, year, location, state, coordinates, heading date, mean incidence, mean disease index, and mean yield. The weather table contains date, mean/maximum/minimum temperature, relative humidity, rainfall, dew-point temperature, and coordinates.

## Provenance

- `r4pde` R package and documentation: https://emdelponte.github.io/r4pde/
- Dataset documentation: https://emdelponte.github.io/r4pde/reference/BlastWheat.html
- Associated teaching resource: https://r4pde.netlify.app/prediction-disease-modeling
- Public weather-table source: https://raw.githubusercontent.com/emdelponte/epidemiology-R/refs/heads/main/data/weather_windowpane.csv

De Cól M, Coelho M, Del Ponte EM (2024). Weather-Based Logistic Regression Models for Predicting Wheat Head Blast Epidemics. Plant Disease 108:2206–2213. https://doi.org/10.1094/PDIS-11-23-2513-RE

## Joining and interpreting the records

Match the unique field row to daily NASA POWER records by `study`, not coordinates.
Parse `heading` as day-month-year and `YYYYMMDD` as ISO year-month-day.
Only days −14 through −1 enter the primary predictors. The binary outcome is
`inc_mean` ≥ 20 percent. `index_mean` and `yld_mean` are not predictors.
`T2M`, `T2M_MIN`, `T2M_MAX` and `T2MDEW` are temperatures (°C),
`RH2M` is relative humidity (%) and `PRECTOTCORR` is daily precipitation (mm).
`LON` and `LAT` are geographic coordinates in degrees; `DOY` is day of year.

## Permission

The authors confirm that Emerson M. Del Ponte agreed to public inclusion of
these two CSVs in this reproducibility repository. Cite the original study.
This is not a general data license. Neither the software license here nor the
r4pde package license confers rights to redistribute third-party data elsewhere.
Consult the original providers for other uses.

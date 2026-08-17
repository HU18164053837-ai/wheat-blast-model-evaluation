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

The `r4pde` software package is distributed under the MIT License. This does not automatically establish identical redistribution terms for every dataset exposed through the package or teaching materials. The disease-data documentation identifies the source as Del Ponte Lab internal data, although the table is publicly accessible and Prof. Emerson M. Del Ponte has confirmed that citation of the source article is appropriate credit for the present analysis.

## Current repository status

The two CSV files are included here for **private co-author reproducibility review**. Before the repository is made public, the authors should explicitly confirm that the disease table may be redistributed in this repository. If public redistribution is not appropriate, the raw disease table should be removed and replaced with retrieval instructions and a checksum, while retaining derived outputs to the extent permitted.


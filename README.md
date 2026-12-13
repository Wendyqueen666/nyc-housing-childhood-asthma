# When Housing Becomes a Health Risk
## Rental conditions, indoor hazards and childhood asthma in New York City

[Analysis](analysis.py) · [Neighborhood panel](results/panel.csv) · [Regression estimates](results/regressions.csv) · [Sources](results/sources.csv)

How often do neighborhoods with widespread housing leaks also have high rates of childhood asthma emergency visits? This study compares 42 New York City neighborhoods and tracks their health outcomes over a decade.

| Data window | Coverage | Purpose |
| --- | --- | --- |
| 2014 and 2017 | 84 neighborhood observations | Match housing conditions to asthma visits and poverty |
| 2014–2023 | 308,343 pediatric asthma ED visits | Track neighborhoods with recurring overlap |
| FY2021–2025 | 419,774 citywide complaints | Describe reported indoor hazards separately |



**Main finding.** Seven of 42 neighborhoods ranked in the highest quarter for reported leaks and asthma emergency department (ED) visit rates among children ages 5–17 in both 2014 and 2017. In 2023, their mean visit rate was 289.8 per 10,000 versus 101.7 elsewhere. These are equally weighted neighborhood averages. The groups were selected partly on earlier ED rates, so persistence does not establish that leaks caused the subsequent disparity.

![Map](results/NYC_overlap.png)

## How large was the gap?

In 2017, the seven neighborhoods averaged 89.9% renter occupancy. Across all 42 neighborhoods, a 10-percentage-point difference in the share of households reporting leaks was associated with 80.8 more annual asthma ED visits per 10,000 children ages 5–17 after adjustment for poverty, renter share and year (95% CI 7.3 to 154.4). The data do not clearly establish whether that association varied with renter share.

[Seven neighborhoods](results/persistent.csv) · [Annual comparisons](results/repeat_annual.csv) · [Rental tenure groups](results/renter_quartiles.csv) · [Citywide complaints](results/HPD_citywide.csv)

## Reproduce

Use Python 3.12 from this extracted directory. Run the following in a fresh environment.

    python -m pip install -r requirements.txt
    python analysis.py

The included snapshot runs offline with dependencies installed. Poppler’s pdftotext, when available, regenerates the HPD text extract. Otherwise the script reads the saved extract. To retrieve newer versions, run python analysis.py --refresh in a copy with Poppler installed. Source revisions can change estimates. See results/sources.csv for URLs and SHA-256 hashes. The raw directory contains NYC Health EHDP indicator files, definitions, time and geography keys, boundaries, repository license and the official HPD report. Data used here are public aggregates. No person-level records were linked.

## Three distinct time windows

- **2014–2023.** results/annual.csv has 420 UHF42 neighborhood-years. NYC Health SPARCS indicators 2379 (measures 1195/1196) and 2048 (459/460) give counts and annual rates per 10,000 residents of each age group. Total visits include 192,812 ages 5–17 and 115,531 ages 0–4. Visits may repeat for the same child. The 2020 dip coincides with pandemic disruptions to ED attendance. Columns ending in 2017 are fixed baseline characteristics. See repeat_annual.csv and quartile_2017_annual.csv for unweighted group means.
- **2014 and 2017.** results/panel.csv matches 84 area-years by GeoID and year. NYCHVS household percentages cover external leaks (42/80), at least daily cockroach sightings over the last month (107/245), mice or rats in the building in the last 90 days (48/94), and a broad maintenance measure among renters only (2399/1248). The first three include owner households. Leaks do not measure mold. ACS poverty (103/221) and renter share (100 minus 17/29 owner percent) use 2010–14 and 2013–17. Newer housing data on different boundaries were excluded. A flag marks a source note.
- **FY2021–FY2025.** HPD_citywide.csv extracts table 1 of the FY25 Indoor Allergen Report. FY25 covers July 2024 to June 2025. There were 96,345 complaints in FY25, including 38,278 for mold, 28,240 for roaches and 29,827 for mice. The five-year total was 419,774. Reporting and repeat complaints affect counts. This series is separate from the neighborhood models.

![Trends](results/NYC_trends.png)

## Methods and interpretation

classified.csv uses annual 75th percentile thresholds (11 of 42 for leaks and ages 5–17 ED rates). Eight places met both thresholds each year. See persistent.csv for the seven that met both twice. Their mean renter share was 89.87% in 2017. overlap.csv includes Spearman correlations and joint rankings. renter_quartiles.csv groups neighborhoods by contemporaneous renter share. In 2017 the top and bottom groups averaged 20.15% versus 7.12% for leaks and 293.78 versus 93.85 ED visits per 10,000 ages 5–17.

regressions.csv reports pooled OLS using one hazard per model, an intercept and a 2017 indicator. Adjusted models add poverty and renter share. Hazard and renter percentages are centered and divided by ten. The interaction model adds their product. Standard errors use a neighborhood-clustered sandwich estimator with G/(G−1) × (N−1)/(N−K) correction and t reference with G−1 degrees of freedom. These are between- and within-area associations with no neighborhood fixed effects.

For ages 5–17 the adjusted leak estimate was +80.84 per 10,000 per 10 percentage points (95% CI 7.33 to 154.35). Removing source-flagged observations yielded +88.24 (74 rows, 39 neighborhoods, 95% CI 8.29 to 168.18). The leak × renter-share interaction was inconclusive (p = .327). Higher burdens in renter-heavy areas do not establish a stronger exposure effect. The adjusted cockroach and rodent intervals for ages 5–17 both included zero. The renter maintenance estimate was sensitive to flagged observations. Results are exploratory with nominal intervals, multiple comparisons, survey uncertainty, possible spatial dependence, changing diagnostic coding and residual confounding. Do not infer individual risk, asthma prevalence or intervention effects.

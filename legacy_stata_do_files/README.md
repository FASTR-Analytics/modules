# Legacy Stata do-files (FASTR origins)

The Stata do-files FASTR inherited, from which the R modules were developed (Dec 2024 to Mar 2025). Kept as a historical reference: the current modules (`m001`, `m002`, …) supersede them.

| Do-file | Became |
|---|---|
| `01 Master.do` | Runs the sequence below |
| `02 Import.do` | Data import |
| `03 CompletenessCheck.do`, `07 Completeness.do` | Completeness (data quality) |
| `04 Outlier.do` | Outlier detection |
| `05 Consistency.do` | Internal consistency |
| `08 ControlChart.do` | Control charts |
| `09`–`11` Disruption analysis (national, province, district, COVID-19) | Service disruptions |
| `12 CoverageEstimate*.do`, `99 Coverage Estimation Prepare.do` | Coverage estimates |
| `13 Combine CSVs.do` | Output assembly |
| `api/` | Helpers that fetch DHS, MICS, UN WPP and World Bank data |

`[Recovered]` files are autosave versions that differ slightly from the main ones. `surveys_province.dta` is the province survey input (updated Jan 2026). File names are unchanged because the do-files call each other by name.

User folders and the DHIS2 server address were replaced with `<PROJECT_FOLDER>` and `<DHIS2_SERVER>` before sharing.

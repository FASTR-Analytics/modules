cd "<PROJECT_FOLDER>\01 HMIS Data"
*import delimited "01 Output\UNWPP\unpopulation_dataportal_20230409111240.csv", clear
import delimited "01 Output\UNWPP\unpopulation_dataportal_20230508152146.csv", clear


keep indicatorshortname time location iso3 value

/*gen tokeep = .
replace tokeep = 1 if iso2 == "AF"
replace tokeep = 1 if iso2 == "BD"
replace tokeep = 1 if iso2 == "GH"
replace tokeep = 1 if iso2 == "LR"
replace tokeep = 1 if iso2 == "CM"
replace tokeep = 1 if iso2 == "CD"
replace tokeep = 1 if iso2 == "ET"
replace tokeep = 1 if iso2 == "GN"
replace tokeep = 1 if iso2 == "HT"
replace tokeep = 1 if iso2 == "MG"
replace tokeep = 1 if iso2 == "KE"
replace tokeep = 1 if iso2 == "MW"
replace tokeep = 1 if iso2 == "ML"
replace tokeep = 1 if iso2 == "NG"
replace tokeep = 1 if iso2 == "SO"
replace tokeep = 1 if iso2 == "SN"
replace tokeep = 1 if iso2 == "SL"
replace tokeep = 1 if iso2 == "UG"
replace tokeep = 1 if iso2 == "ZM"
replace tokeep = 1 if iso2 == "TJ"

*keep if tokeep == 1
*/
save "01 Output\DHS\WPP", replace


replace indicatorshortname = "mCPR" if indicatorshortname == "CP Modern"
replace indicatorshortname = "ModernUsers" if indicatorshortname == "Users of modern methods"
replace indicatorshortname = "IMR" if indicatorshortname == "Infant mortality rate (IMR)"
replace indicatorshortname = "U5MR" if indicatorshortname == "Under-five mortality rate (U5MR)"
replace indicatorshortname = "womenrepage" if indicatorshortname == "Female population of reproductive age (15-49 years)"
replace indicatorshortname = "CBR" if indicatorshortname == "Crude birth rate (births per 1,000 population)"
replace indicatorshortname = "livebirth" if indicatorshortname == "Total number of live births by sex"
replace indicatorshortname = "totu5pop" if indicatorshortname == "Annual population by 5-year age groups and by sex"
replace indicatorshortname = "totu1pop" if indicatorshortname == "Annual population by 1-year age groups and by sex"
replace indicatorshortname = "totpop" if indicatorshortname == "Total population by sex"



egen panel = group(location time)

rename value wpp
duplicates drop panel indicatorshort, force
reshape wide wpp, i(panel) j(indicatorshort) string
drop panel

rename location country
rename time year

replace country = "DRC" if country == "Dem. Rep. of the Congo"
replace country = "SierraLeone" if country == "Sierra Leone"
drop if country == "Tajikistan"

save "01 Output\UNWPP\WPP", replace

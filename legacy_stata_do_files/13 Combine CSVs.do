clear
set obs 1
gen x = 1

tempfile	temp 
save 		`temp'

local files : dir "03 Output\12 Annual Volume" files "*.dta"

foreach file in `files' {
	use "03 Output\12 Annual Volume\\`file'", replace
	foreach var of varlist province district  {
		decode `var', gen(temp)
		drop `var'
		rename temp `var'
	}

	append 		using 	`temp', force
	save 				`temp', replace
}
drop if missing(country)
compress
save "03 Output\99 Consolidated\Annual Volume", replace


* outlist
clear
set obs 1
gen x = 1

tempfile	temp 
save 		`temp'

local files : dir "03 Output\01 Outlier List" files "*.dta"
disp `files'

foreach file in `files' {
	use "03 Output\01 Outlier List\\`file'", replace

	foreach var of varlist district facility {
		decode `var', gen(temp)
		drop `var'
		rename temp `var'
	}

	append 		using 	`temp', force
	save 				`temp', replace
}
drop x
drop if missing(country)
format date %tmMonth_CCYY
cap:drop facility_type
compress
export 		delimited using "03 Output\99 Consolidated\outlist.csv", replace
save "03 Output\99 Consolidated\\outlist", replace


* Completeness
* Create seed file for the append loop
clear
set obs 1
gen x = 1

tempfile	temp 
save 		`temp'

local files : dir "03 Output\04 Completeness" files "*.dta"
disp `files'

foreach file in `files' {
	use "03 Output\04 Completeness\\`file'", replace

	foreach var of varlist province district indicatortype  {
		decode `var', gen(temp)
		drop `var'
		rename temp `var'
	}

	append 		using 	`temp', force
	save 				`temp', replace
}
drop x
drop if missing(country)
format date %tmMonth_CCYY
drop if missing(date)
*compress
export 		delimited using "03 Output\99 Consolidated\Completeness.csv", replace
save "03 Output\99 Consolidated\Completeness", replace



* COVID Regression
clear
set 		more off
capture 	log close

* Section 1 - Import DHIS2 API formatted indicators
local files : dir "03 Output\09 COVID Disruptions" files "*.dta" // Identify all CSVs in the folder and store into a local macro
disp `files'
* Create a dataset to which we will add data
tempfile	temp 
clear
set 		obs 1
gen  		x = .
save 		`temp',replace

foreach 	file in `files' {
    disp 		"`file'"
    use	"03 Output\09 COVID Disruptions/`file'", replace
	drop if missing(volume)
	bysort date indicatortype: gen num = _N
	collapse (mean) volume predict b p num, by(country date indicatortype)
	append 		using 	`temp'
	save 		`temp', replace
}

drop x
drop if missing(country)
drop if missing(volume)


compress
export 		delimited using "03 Output\99 Consolidated\COVID Disruptions.csv", replace



* Disruption Regression

clear
set 		more off
capture 	log close

local files : dir "03 Output\07 Disruptions National" files "*.dta" // Identify all CSVs in the folder and store into a local macro
disp `files'
* Create a dataset to which we will add data
tempfile	temp 
clear
set 		obs 1
gen  		x = .
save 		`temp',replace

** Generating volsum variable for Tableau.  volsum gives the total volume for each group, allowing for an aggregated view of volume across each grouping of country, date, and indicatortype.
foreach 	file in `files' {
    disp 		"`file'"
    use	"03 Output/07 Disruptions National/`file'", replace
	bysort date indicatortype: gen num = _N
	tostring date, force replace
	collapse (mean) volume predict b p num (sum) predictsum = predict volsum = volume, by(country date indicatortype)
	append 		using 	`temp'
	save 		`temp', replace
}

drop x
drop if missing(country)
drop if missing(volume)


compress
export 		delimited using "03 Output\99 Consolidated\Disruptions.csv", replace



* Regression Province

clear
set 		more off
capture 	log close

* Section 1 - Import DHIS2 API formatted indicators
*save 		"03 Output\Shock Identification Phase 2\Analysis_REG${country}", replace

local files : dir "03 Output\08 Disruptions Province" files "*.dta" // Identify all CSVs in the folder and store into a local macro
disp `files'
* Create a dataset to which we will add data
tempfile	temp 
clear
set 		obs 1
gen  		x = .
save 		`temp',replace


foreach 	file in `files' {
    disp 		"`file'"
    use	"03 Output/08 Disruptions Province/`file'", replace
	bysort date indicatortype: gen num = _N
	collapse (mean) volume predict b p num (sum) tag, by(country  province date indicatortype)
	*collapse (sum) volume predict b p num (sum) tag, by(country province date indicatortype)
	append 		using 	`temp'
	save 		`temp', replace
}
replace province = trim(subinstr(province,"RM ","",.))
replace province = trim(subinstr(province,"state","",.))
replace province = trim(subinstr(province,"-DHO","",.))
replace province = trim(subinstr(province,"State","",.))
replace province = trim(subinstr(province,"Region","",.))
replace province = trim(subinstr(province,"Province","",.))
replace province = trim(subinstr(province,"County","",.))
replace province = trim(subinstr(province,"District","",.))
replace province = trim(subinstr(province,"al Health Bureau","",.))
replace province = substr(province,3,.) if inlist(country,"DRC","Nigeria")

drop x
drop if missing(country)
*drop if missing(volume)
compress
export 		delimited using "03 Output\99 Consolidated\Disruptions_province.csv", replace




* Regression Province

clear
set 		more off
capture 	log close

* Section 1 - Import DHIS2 API formatted indicators
*save 		"03 Output\Shock Identification Phase 2\Analysis_REG${country}", replace

local files : dir "03 Output\08a Disruptions District" files "*.dta" // Identify all CSVs in the folder and store into a local macro
disp `files'
* Create a dataset to which we will add data
tempfile	temp 
clear
set 		obs 1
gen  		x = .
save 		`temp',replace


foreach 	file in `files' {
    disp 		"`file'"
    use	"03 Output\08a Disruptions District/`file'", replace
	bysort date indicatortype: gen num = _N
	collapse (mean) volume predict b p num (sum) tag, by(country province date indicatortype)
	append 		using 	`temp'
	save 		`temp', replace
}

drop x
drop if missing(country)
*drop if missing(volume)
compress
export 		delimited using "03 Output\99 Consolidated\Disruptions_district.csv", replace





* SampleStructure
* Create seed file for the append loop
clear
set obs 1
gen x = 1

tempfile	temp 
save 		`temp'

local files : dir "03 Output\SampleStructure" files "*sample.dta"
disp `files'

foreach file in `files' {
	use "03 Output\SampleStructure\\`file'", replace

/*	foreach var of varlist indicator indicatortype facility {
		decode `var', gen(temp)
		drop `var'
		rename temp `var'
	}*/

	append 		using 	`temp', force
	save 				`temp', replace
}
drop x
drop if missing(country)

compress
export 		delimited using "03 Output\SampleStructure\SampleStructure.csv", replace
save "03 Output\SampleStructure", replace



/*******************************************************************************

	   Coverage estimates


	   Output files:
	   - surveys
	   - external comparisons

*******************************************************************************/
** First need to run #13 to get the updated annual volume file per country
/*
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

*/





/* Now using each country's annual volume** ALH 2024/11/26
** 
 use "03 Output/99 Consolidated/Annual Volume", replace
*/

*"<PROJECT_FOLDER>\01 HMIS data\03 output\12 Annual Volume\Nigeria_annual.dta"

use "03 output\12 Annual Volume\\${country}_annual", replace

* Collapse at country level
collapse (sum) volIM* (max) nummonth, by(country year)
recode volIM* (0=.)

* Sierra Leone merge fix
*replace country = "Sierra Leone" if country == "SierraLeone"

* Merge in survey data
merge 1:1 country year using "03 Output/00 Supplemental Data/MICS/MICS"
drop _merge


merge 1:1 country year using "03 Output/00 Supplemental Data/DHS/DHS"
drop _merge
rename source dhsdatasource

merge 1:1 country year using "03 Output/00 Supplemental Data/UNWPP/WPP"
drop _merge
rename source* micsdatasource*

sort country year


* Year restrictions
drop if missing(year)
drop if year < 2000

*************************************
* Create survey averages for benchmarking
*************************************

foreach x in anc1 anc4 delivery bcg penta1 penta3 nmr imr {
	gen avgsurvey_`x' = dhs`x'
	replace avgsurvey_`x' = mics`x' if missing(avgsurvey_`x')
	gen datasource`x' = dhsdatasource if !missing(dhs`x')
	replace datasource`x' = micsdatasource`x' if missing(datasource`x') & !missing(micsdatasource`x' )
}

gen postnmr = avgsurvey_imr - avgsurvey_nmr // postnatal mortality rate

tempfile temp
save `temp'


*************************************
* Carryforward the average survey data needed for denominator calculations
*************************************
/* carryforward will carry values forward from one observation to the next, filling 
   in missing values with the previous value */
bysort country (year): carryforward avgsurvey_anc1, 		gen(anc1carry)
bysort country (year): carryforward avgsurvey_anc4, 		gen(anc4carry)
bysort country (year): carryforward avgsurvey_delivery, 	gen(deliverycarry)
bysort country (year): carryforward avgsurvey_bcg, 			gen(bcgcarry)
bysort country (year): carryforward avgsurvey_penta3, 		gen(penta3carry)
bysort country (year): carryforward avgsurvey_penta1, 		gen(penta1carry)
bysort country (year): carryforward postnmr,		gen(postnmrcarry)
bysort country (year): carryforward avgsurvey_imr, 			gen(imrcarry)
bysort country (year): carryforward avgsurvey_nmr, 			gen(nmrcarry)
bysort country (year): carryforward micsstill, 				gen(stillcarry)

foreach var of varlist *carry {
replace `var' = .5 if missing(`var' )
}

*************************************
* Adjustment factor defaults and survey inputs
*************************************


gen 	preg_loss =		0.03	// default pregnancy loss
gen 	twin_rate = 	0.015	// default twin rate
gen 	stillbirth = 	0.02	// default stillbirth rate
replace stillbirth = 	stillcarry/1000 if !missing(stillcarry)

gen 	nmr = 			0.03 // default neonatal mortality rate
replace nmr = 			nmrcarry/1000 if !missing(nmrcarry) // country observed neonatal mortality rate

gen 	pnmr = 			0.02	// default postnatal mortality rate
replace pnmr = 			postnmrcarry/1000 if !missing(postnmrcarry)	// country postnatal mortality rate 

gen 	imr = 			0.05 	// default infant mortality rate 
replace imr = 			imrcarry/1000 if !missing(imrcarry)	// country infant mortality rate 

*************************************
* Calculate denominators			*
*************************************




* Generate total pregnancies
gen totpreg_national_anc1=anc1/${anc1survey}

* Generate total deliveries
gen totdeliv_national_anc1=totpreg_national_anc1*(1-${pregloss})

* Generate total births
gen totbirths_national_anc1=totdeliv_national_anc1/(1-${twin}/2)

* Generate live births
gen totlbirths_national_anc1=totbirths_national_anc1*(1-${sbr})

* Generate total infants eligible for DPT1
gen totinftpenta_national_anc1=totlbirths_national_anc1*(1-${nmr})

* Generate total infants eligible for measles vaccination
gen totinftmeasles_national_anc1=totinftpenta_national_anc1*(1-${pnmr})




* Denominators calculated from HMIS ANC1 volume
*gen pregnancy_anc1 		= (volIManc1/(micsanc1carry/100))
gen danc1_livebirth 			= (volIManc1/(anc1carry/100)) * (1-preg_loss) * (1+twin_rate) * (1-stillbirth)
gen danc1_dpt 				= (volIManc1/(anc1carry/100)) * (1-preg_loss) / (1-(twin_rate/2)) * (1-stillbirth) * (1 - nmr)
gen dmcv_anc1 				= (volIManc1/(anc1carry/100)) * (1-preg_loss) * (1+twin_rate) * (1-stillbirth) * (1 - imr)

* Denominators calculated from HMIS Delivery volume
gen ddelivery_pregnancy		= (volIMdelivery/(deliverycarry/100)) / (1-preg_loss)
*gen ddelivery_livebirth		= (volIMdelivery/(deliverycarry/100)) * (1+twin_rate) * (1-stillbirth)
gen ddelivery_dpt			= (volIMdelivery/(deliverycarry/100)) * (1+twin_rate) * (1-stillbirth) * (1-nmr)
gen ddelivery_mcv			= (volIMdelivery/(deliverycarry/100)) * (1+twin_rate) * (1-stillbirth) * (1-imr)

* Denominators calculated from BCG volume
gen dbcg_pregnancy			= (volIMbcg/(bcgcarry/100)) / (1-preg_loss) / (1+twin_rate) / (1-stillbirth)
*gen dbcg_livebirth			= (volIMbcg/(bcgcarry/100))
gen dbcg_dpt					= (volIMbcg/(bcgcarry/100)) * (1-nmr)
gen dbcg_mcv					= (volIMbcg/(bcgcarry/100)) * (1-nmr) * (1-pnmr)


* Denominators calculated from Penta1 volume
cap: gen dpenta1_pregnancy		= (volIMpenta1/(penta1carry/100)) / (1-preg_loss) / (1+twin_rate) / (1-stillbirth) / (1-nmr)
cap: gen dpenta1_livebirth		= (volIMpenta1/(penta1carry/100)) / (1+twin_rate) / (1-stillbirth) / (1-nmr)
*cap: gen dpenta1_dpt			= (volIMpenta1/(penta1carry/100)) 
cap: gen dpenta1_mcv				= (volIMpenta1/(penta1carry/100)) * (1-pnmr)

* Denominators brought in from WPP
// add code to make current/most recent year instead of 2023 automatically change to the extrapolated estimate based on the number of months of data we have

gen dwpp_pregnancy = wppCBR/1000 * wpptotpop / (1+twin_rate)
replace dwpp_pregnancy = dwpp_pregnancy * nummonth/12 if year == 2023 // should we change this to 2024? (ALH 10-30-2024)

replace wpplivebirth = wpplivebirth * nummonth/12 if year == 2023
gen dwpp_livebirth = wpplivebirth
drop wpplivebirth

replace wpptotu1pop= wpptotu1pop* nummonth/12 if year == 2023
gen dwpp_dpt = wpptotu1pop

replace wpptotu5pop= wpptotu5pop* nummonth/12 if year == 2023
gen dwpp_mcv = wpptotu5pop


*************************************
**# Bookmark #1
* Remove known issues				*
*************************************
foreach var of varlist dmcv* ddelivery* dbcg* dpenta* danc* {
    replace `var' = . if inlist(country,"Liberia","Haiti","Somalia")
    replace `var' = . if country != ""
}



*************************************
* HMIS coverage estimates			*
*************************************

sort year
foreach var of varlist *pregnancy {
	gen cov_anc1_`var'	= volIManc1 		/ `var' * 100
	gen cov_anc4_`var'	= volIManc4 		/ `var' * 100
}
rename cov_anc*_pregnancy cov_anc*



foreach var of varlist *livebirth {
	gen cov_delivery_`var'	= volIMdeliver 		/ `var' * 100
	gen cov_bcg_`var'	= volIMbcg 		/ `var' * 100
}
rename cov_delivery*_livebirth cov_delivery*
rename cov_bcg*_livebirth cov_bcg*


foreach var of varlist *dpt {
	gen cov_penta1_`var'	= volIMpenta1 		/ `var' * 100
	gen cov_penta3_`var'	= volIMpenta3 		/ `var' * 100
}
rename cov_penta1*_dpt cov_penta1*
rename cov_penta3*_dpt cov_penta3*


sort country year
order *, alpha
keep country year cov* *carry* datasource*

*************************************
* Choose the denominator with the smallest error compared to surveys *
*************************************

foreach var in anc1 anc4 delivery penta1 penta3 bcg {
	egen panel = group(country year)
	reshape long cov_`var', i(panel) j(source_`var') string
	gen temp = (cov_`var'- `var'carry)^2
	bysort country source_`var': egen dev_`var' = mean(temp)
	bysort country: egen dev_`var'_total = min(dev_`var')
	keep if dev_`var'_total  == dev_`var' 

	drop dev* temp

	bysort country year: gen num = _n
	keep if num == 1
	drop num
	drop panel
}

keep cov_* source* country year datasource*

merge 1:1 country year using `temp'
drop _merge
drop mics* dhs*
* Rename for reshaping
rename cov_* 	*cov
rename volIM* 	*volIM
rename avgsurvey_* 	*avgsurvey

* Calculate the year by year coverage change from HMIS
egen panel = group(country)
tsset panel year


* Replace the missing years of survey data with projections based on delta from HMIS

foreach x in anc4 delivery anc1 bcg penta1 penta3 {
    foreach y in avgsurvey {
		sort panel year
		gen `y'_new`x' = d1.`x'cov
		replace `y'_new`x' = `x'`y' if !missing(`x'`y')


		bysort country: egen when_last_nonmissing = max(year / (!missing(`x'`y')))
		gen what_last_nonmissing  = 1 if year == (when_last_nonmissing+1)

		bysort country (year): replace what_last_nonmissing = sum(what_last_nonmissing)
		bysort country (year): gen `x'`y'projection = `x'`y' if when_last_nonmissing == year
		bysort country (year): replace `x'`y'projection = `y'_new`x' if what_last_nonmissing == 1
		bysort country (year): replace `x'`y'projection = sum(`x'`y'projection)
		recode `x'`y'projection (0=.)
		drop when_last_nonmissing what_last_nonmissing
	}
}
drop panel
* Reshape for Tableau

foreach var of varlist source* {
    replace `var' = subinstr(`var',"_d","",.)
}

egen panel = group(country year)
reshape long anc1 anc4 penta3 delivery opd bcg pnc1 penta1 livebirth, i(panel) j(source) string

foreach var of varlist anc1 anc4 bcg delivery opd penta1 penta3 pnc1 {
	rename `var' coverage`var'	
}

drop panel
egen panel = group(country year source)
reshape long coverage source_ datasource, i(panel) j(indicatortype) string

keep indicatortype source year country coverage source_ *datasource*

replace indicatortype = "ANC1" if indicatortype == "anc1"
replace indicatortype = "BCG" if indicatortype == "bcg"
replace indicatortype = "Institutional Delivery" if indicatortype == "delivery"
replace indicatortype = "Penta 1" if indicatortype == "penta1"
replace indicatortype = "OPD" if indicatortype == "opd"
replace indicatortype = "ANC4" if indicatortype == "anc4"
replace indicatortype = "Penta 3" if indicatortype == "penta3"
replace indicatortype = "PNC1" if indicatortype == "pnc1"

drop if missing(coverage)

bysort country indicatortype source (year): gen start = coverage[1]
bysort country indicatortype source (year): gen end = coverage[_N]
gen change = end - start
drop start end

bysort country indicatortype source (year): gen start = year[1]
bysort country indicatortype source (year): gen end = year[_N]
gen years = end - start
drop start end

rename source_ denominator_source

egen group = group(country indicatortype)
bysort group (year) : gen what_last_nonmissing = datasource if !missing(datasource) 
by group: replace what_last_nonmissing = what_last_nonmissing[_n-1] if missing(datasource) & _n > 1 
by group: replace what_last_nonmissing = what_last_nonmissing[_N]
rename what_last_nonmissing lastsource

replace lastsource = subinstr(lastsource,"Demographic and Health Survey ","DHS",.)
replace lastsource = subinstr(lastsource,"Multiple Indicator Cluster Survey","MICS",.)
replace lastsource = subinstr(lastsource,"Malaria Indicator Survey","MIS",.)

replace lastsource = "Afghanistan 2019-2020 Labour Force Survey" if lastsource == "Afghanistan 2019-2020 Income; Expenditure & Labour Force Survey; National Statistics and Information Authority"

split lastsource, parse(".") limit(1)
replace lastsource = lastsource1
drop lastsource1

split lastsource, parse(";") limit(1)
replace lastsource = lastsource1
drop lastsource1

sort country indicatortype source year


save "03 output/11 Coverage Estimation/${country}/DB_${country}", replace // this file contains country-specific coverage ALH 11/26/2024

export delimited using "03 output/11 Coverage Estimation/${country}/CSV_${country}"


/*
save "03 Output/11 Coverage Estimation/surveys", replace
export 		delimited using "03 Output/11 Coverage Estimation/Coverage Estimation.csv", replace

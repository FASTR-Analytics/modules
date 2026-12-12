use "03 Output/99 Consolidated/Annual Volume", replace
drop state
* Collapse at province level

replace province = trim(subinstr(province,"Division","",.))
replace province = "Chittagong" 			if province == "Chattogram"
replace province = "Barisal" 				if province == "Barishal"
replace province = "Daykundi" 				if province == "Dykundi"
replace province = "Herat" 					if province == "Hirat"
replace province = "Kunarha" 				if province == "Kunar"
replace province = "Sar-E-Pul" 				if province == "Sar-e-Pul"
replace province = "Beneshangul Gumuz" 		if province == "Benishangul Gumuz"
replace province = "Beneshangul Gumuz" 		if province == "Benishangul-Gumuz"
replace province = "Benishangul-Gumuz" 		if province == "Beneshangul Gumuz"
replace province = "North-Western" 			if province == "Northwestern"
replace province = "NZerekore" 			if province == "Nzerekore"
replace province = "North-Western" 			if province == "Northwestern"
replace province = "Extreme-Nord" 			if province == "Extreme Nord"
replace province = "Nord-Kivu" 			if province == "Nord Kivu"
replace province = "Sud-Kivu" 			if province == "Sud Kivu"
replace province = "Kasai Central" 			if province == "Kasai Occident"
replace province = "Gambela" 			if province == "Gambella"
replace province = "Oromia" 			if province == "Oromiya"
replace province = "SNNPR" 			if province == "SNNP"
replace province = "River Cess" 			if province == "Rivercess"
replace province = "Montserrado and Monrovia" 			if province == "Montserrado"
replace province = "Nkhata-Bay" 			if province == "Nkhata Bay"


collapse (sum) volumeanc1 volIManc1 volumeanc4 volIManc4 volumebcg volIMbcg volumedelivery volIMdelivery volumeopd volIMopd volumepenta1 volIMpenta1 volumepenta3 volIMpenta3 volumepnc1 volIMpnc1 (max) nummonth, by(year country province district  panel) // dropped state above
recode volIM* (0=.)



drop if missing(province) 

* Collapse at province level
collapse (sum) volIM*, by(country  province year) // dropped state
recode volIM* (0=.)

* Sierra Leone merge fix
*replace country = "Sierra Leone" if country == "SierraLeone"

merge m:1 country province year using "03 Output\00 Supplemental Data\DHS\DHS_Province.dta"
drop _merge
rename surveyname dhsdatasource


replace province = trim(subinstr(province,"Dhaka before 2015","",.))


tempfile temp
save `temp'

* Year restrictions
drop if missing(year)
drop if year < 2000


*keep if country == "Somalia"

*************************************
* Create survey averages for benchmarking
*************************************

foreach x in anc1 anc4 delivery {
	gen avgsurvey_`x' = dhs`x'
	gen datasource`x' = dhsdatasource if !missing(dhs`x')
}


tempfile temp
save `temp'


*************************************
* Carryforward the average survey data needed for denominator calculations
*************************************
/* carryforward will carry values forward from one observation to the next, filling 
   in missing values with the previous value */
bysort country province (year): carryforward avgsurvey_anc1, 		gen(anc1carry)
bysort country province (year): carryforward avgsurvey_anc4, 		gen(anc4carry)
bysort country province (year): carryforward avgsurvey_delivery, 	gen(deliverycarry)

foreach var of varlist *carry {
replace `var' = 70 if missing(`var' ) // look into this - different from national (national uses 0.5)
}


*************************************
* Adjustment factor defaults and survey inputs
*************************************


gen 	preg_loss =		0.03	// default pregnancy loss
gen 	twin_rate = 	0.015	// default twin rate
gen 	stillbirth = 	0.02	// default stillbirth rate

gen 	nmr = 			0.03 // default neonatal mortality rate

gen 	pnmr = 			0.02	// default postnatal mortality rate

gen 	imr = 			0.05 	// default infant mortality rate 

*************************************
* Calculate denominators			*
*************************************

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
*added state 2024/04/10 ALH
keep country province  year cov* *carry* datasource* // state
gen bcgcarry = 70
gen penta1carry = 70
gen penta3carry = 70 // look into these carry forward vals - not in national calculation of coverages

*************************************
* Choose the denominator with the smallest error compared to surveys *
*************************************
drop if missing(province)
foreach var in anc1 anc4 delivery penta1 penta3 bcg {
	egen panel = group(country province year)
	reshape long cov_`var', i(panel) j(source_`var') string
	gen temp = (cov_`var'- `var'carry)^2
	bysort country province source_`var': egen dev_`var' = mean(temp)
	bysort country province: egen dev_`var'_total = min(dev_`var')
	keep if dev_`var'_total  == dev_`var' 

	drop dev* temp

	bysort country province year: gen num = _n
	keep if num == 1
	drop num
	drop panel
}
*added state 2024/04/10 ALH
keep cov_* source*  province country year datasource* // state

merge 1:1 country province year using `temp'
drop _merge
drop dhs*
* Rename for reshaping
rename cov_* 	*cov
rename volIM* 	*volIM
rename avgsurvey_* 	*avgsurvey

* Calculate the year by year coverage change from HMIS
egen panel = group(country province)
tsset panel year


* Replace the missing years of survey data with projections based on delta from HMIS

foreach x in anc4 delivery anc1 {
    foreach y in avgsurvey {
		sort panel year
		gen `y'_new`x' = d1.`x'cov
		replace `y'_new`x' = `x'`y' if !missing(`x'`y')


		bysort country: egen when_last_nonmissing = max(year / (!missing(`x'`y')))
		gen what_last_nonmissing  = 1 if year == (when_last_nonmissing+1)

		bysort panel (year): replace what_last_nonmissing = sum(what_last_nonmissing)
		bysort panel (year): gen `x'`y'projection = `x'`y' if when_last_nonmissing == year
		bysort panel (year): replace `x'`y'projection = `y'_new`x' if what_last_nonmissing == 1
		bysort panel (year): replace `x'`y'projection = sum(`x'`y'projection)
		recode `x'`y'projection (0=.)
		drop when_last_nonmissing what_last_nonmissing
	}
}
drop panel
* Reshape for Tableau
drop if missing(province)
foreach var of varlist source* {
    replace `var' = subinstr(`var',"_d","",.)
}

egen panel = group(country province  year)
reshape long anc1 anc4 penta3 delivery opd bcg pnc1 penta1 livebirth, i(panel) j(source) string

foreach var of varlist anc1 anc4 bcg delivery opd penta1 penta3 pnc1 {
	rename `var' coverage`var'	
}

drop panel
egen panel = group(country province year source)

reshape long coverage source_ datasource, i(panel) j(indicatortype) string

keep indicatortype source  year province country coverage source_ *datasource* // deleted state

replace indicatortype = "ANC1" if indicatortype == "anc1"
replace indicatortype = "BCG" if indicatortype == "bcg"
replace indicatortype = "Institutional Delivery" if indicatortype == "delivery"
replace indicatortype = "Penta 1" if indicatortype == "penta1"
replace indicatortype = "OPD" if indicatortype == "opd"
replace indicatortype = "ANC4" if indicatortype == "anc4"
replace indicatortype = "Penta 3" if indicatortype == "penta3"
replace indicatortype = "PNC1" if indicatortype == "pnc1"

drop if missing(coverage)

bysort country province indicatortype source (year): gen start = coverage[1]
bysort country province indicatortype source (year): gen end = coverage[_N]
gen change = end - start
drop start end

bysort country province indicatortype source (year): gen start = year[1]
bysort country province indicatortype source (year): gen end = year[_N]
gen years = end - start
drop start end

rename source_ denominator_source

egen group = group(country province indicatortype)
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


save "03 Output\11 Coverage Estimation\surveys_province", replace
export 		delimited using "03 Output\11 Coverage Estimation\Coverage Estimation Province.csv", replace

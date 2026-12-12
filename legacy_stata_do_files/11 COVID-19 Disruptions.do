/********************** DATA CLEANING ************************************
   **************************************************************************
   Monitoring Disruptions in Essential Services due to COVID-19
   Stata code for analysis support the GFF-funded project
   * Section A: Data setup
   **************************************************************************
   *************************************************************************/

clear
set 		more off
capture 	log close

/*************************************************************************
   *Section A: Data load and setting up analysis directories
   *************************************************************************/

use "02 Analysis Data/${country}", replace

decode indicatortype, gen(temp)
drop indicatortype
rename temp indicatortype
*keep if strpos(upper(indicatortype),"SM") == 1
/*
decode facility_type, gen(temp)
drop facility_type
rename temp facility_type



drop if strpos(upper(facility_type),"HOSP") > 0
*/

if "$country" == "Bangladesh" {
	drop if indicatortype == "anc1" & date < ym(2018,10)
	drop if indicatortype == "anc4" & date < ym(2018,10)
	
}
drop if date < ym(2018,1)
drop if date > ym(2022,3)
keep if inlist(indicatortype,"opd","anc1","anc4","delivery","fp","penta3","penta1","bcg","pnc1")

replace volume = . if outlier == 1
drop 		if missing(volume)


egen 		panelvar = group(indicatortype uid)
duplicates drop panelvar date, force

tsset 		panelvar date


// Assertion: this line should not drop data if import was specified correctly
bys 		indicatortype date uid (volume): keep if _n ==1 
drop 		if missing(indicatortype)

// Generate calendar month dummies for seasonality
gen 		month 	= month(dofm(date))
label 		define month 1 "Jan" 2 "Feb" 3 "Mar" 4 "Apr" 5 "May" 6 "Jun" 7 "Jul" 8 "Aug" 9 "Sep" 10 "Oct" 11 "Nov" 12 "Dec"
label 		val month month

// Months dummies
su date, meanonly 
local maxdate = r(max)
disp "`maxdate'"

forval 		i = `=tm(2020m3)'/`maxdate' { 
    gen 		datemonth_`i' = date == `i'	
}
unab 		pandemicmonths: datemonth_*
disp "`pandemicmonths'"

// Generate facility dummies
gen 	postpandemic =  date>= `=tm(2020m3)'


// Timeset the data for xtreg regressions
cap: drop 	panelvar
egen 		panelvar = group(indicatortype uid)
xtset 		panelvar date


/*************************************************************************
   *Section B: Regressions
*************************************************************************/


levelsof 	indicatortype
local 		intvars "`r(levels)'"

// 	Initialization of variables for regression loop
gen 	predict = 		.
gen 	b = 			.
gen 	b_shortfall = 	.
gen		p = 			.
gen		se = 			.
gen		se_u = 			.
gen		se_l = 			.
gen		b_trend = 		.
bysort	indicatortype: gen 		temp = 		volume if date == `=tm(2019m1)'
*bysort	indicatortype: egen 	initial = 	mean(temp) 
drop 	temp

foreach indicatortype in `intvars' {
	disp 		"`indicatortype'"
	xtreg 		volume c.date i.month  `pandemicmonths' if indicatortype == "`indicatortype'", fe
	predict 	expect if indicatortype == "`indicatortype'"  & !missing(volume), xbu
		replace 	predict = expect  if indicatortype == "`indicatortype'"
		foreach 	var of varlist datemonth_* {
			replace 	predict = predict - _b[`var']*`var' if indicatortype == "`indicatortype'"
		}	
	gen 		diff = 							predict-volume  		if indicatortype == "`indicatortype'" 		 
	bysort 		date: egen diffmean = 			mean(diff) 					if indicatortype == "`indicatortype'" 	 
	bysort 		date: egen predictmean = 		mean(predict) 				if indicatortype == "`indicatortype'" 	 
	replace 	b_trend = 						_b[date] 					if indicatortype == "`indicatortype'"  

	foreach 	pmonth in `pandemicmonths' {
	replace 	b = 	-1*diffmean/predictmean if `pmonth' & indicatortype == "`indicatortype'"  
	replace 	se = 	_se[`pmonth'] if `pmonth' & indicatortype == "`indicatortype'"  
	replace 	p = 	2*ttail(e(df_r),abs(_b[`pmonth']/_se[`pmonth'])) if `pmonth' & indicatortype == "`indicatortype'"  
	
*	replace se_u = 	(diffmean+2*se)/predictmean if indicatortype == "`indicatortype'"  
*	replace se_l = 	(diffmean-2*se)/predictmean if indicatortype == "`indicatortype'"  
	}

	egen diffmean_shortfall = 		total(diff) if indicatortype == "`indicatortype'" & postpandemic == 1 	 
	egen predictmean_shortfall = 	total(predict) if indicatortype == "`indicatortype'" & postpandemic == 1 	 

	replace 	b_shortfall = 	-1*diffmean_shortfall/predictmean_shortfall if indicatortype == "`indicatortype'"   & postpandemic == 1 	

	drop 	expect diff diffmean* predictmean*
}


/*************************************************************************
   *Section D: Output
   *************************************************************************/
keep 		predict* state uid volume province date facility_type indicator* b* p* postpandemic district //*added state ALH 4/10/2024

*keep 		predict* uid date indicator* b* p* se* missing
gen 		country = "$country"

// Date cleaning
format date %tmM_CY

* Mapping cleaning

replace 	country = 		"Sierra Leone" if lower(country) == "sierraleone"
save 		"03 Output\09 COVID Disruptions\COVID_Disruption_${country}", replace // Somalia did not have a file named like this

cap: 		erase otherindicators.dta
cap: 		erase missing.dta
cap: 		erase temp.dta

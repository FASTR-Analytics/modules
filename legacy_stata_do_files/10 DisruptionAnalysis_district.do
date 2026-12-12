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

bysort district indicatortype: gen temp = _N
drop if temp < 100
drop temp

decode indicatortype, gen(temp)
drop indicatortype
rename temp indicatortype

keep if inlist(indicatortype,"penta1")

*keep if inlist(indicatortype,"opd","anc1","delivery","penta3")
*keep if inlist(indicatortype,"opd")
cap: drop _merge
merge m:1 date province indicatortype using "03 Output/06 Control Chart Output/${country}_chartout"
drop if _merge == 2
decode province , gen(temp)
drop province 
rename temp province 


decode district, gen(temp)
drop district
rename temp district




replace volume = . if outlier == 1
drop 		if missing(volume)


// Assertion: this line should not drop data if import was specified correctly
bys 		indicatortype date uid (volume): keep if _n ==1 
drop 		if missing(indicatortype)

// Indicator standardization
replace 	indicatortype = lower(indicatortype)

// Generate calendar month dummies for seasonality
gen 		month 	= month(dofm(date))
label 		define month 1 "Jan" 2 "Feb" 3 "Mar" 4 "Apr" 5 "May" 6 "Jun" 7 "Jul" 8 "Aug" 9 "Sep" 10 "Oct" 11 "Nov" 12 "Dec"
label 		val month month

// Tags
su date, meanonly 
local mindate = r(min)
disp "`mindate'"

local maxdate = r(max)
disp "`maxdate'"


forval x = `mindate'/`maxdate' {
	local tempyear = year(dofm(`x'))
	local tempmonth = month(dofm(`x'))
	gen 		datemonth_`tempyear'_`tempmonth' = date == `x' & tagged == 1
}

unab 		pandemicmonths: datemonth_*


// Timeset the data for xtreg regressions
cap: drop 	panelvar
egen 		panelvar = group(indicatortype uid)
xtset 		panelvar date

// Replace 0 if volume is negative
replace volume=0 if 0>volume

replace tagged = 1 if date > ym(2021,12)

/*************************************************************************
	   *Section B: Regressions
   *************************************************************************/

// Program efficiency: Heterogeneity regressions only on priority indicators


levelsof 	indicatortype, local(intvars)  
levelsof 	district, local(mapvars)

*added state ALH 4/10/2024
keep panelvar date state district district facility volume year volIM volume_adjust country indicatortype month datemonth* tagged province
compress


// 	Initialization of variables for regression loop
gen 	predict = 		volume
gen 	b = 			.
gen 	b_shortfall = 	.
gen		p = 			.
*gen		se = 			.
*gen		se_u = 			.
*gen		se_l = 			.
gen		b_trend = 		.

capture {
foreach indicatortype in `intvars' {
	noisily: disp 		"`indicatortype'"
	foreach district in `mapvars' {
		noisily: disp 		"`district'"
		*capture: xtreg 		volume c.date i.month  `pandemicmonths' if indicatortype == "`indicatortype'" & district == "`district'", fe cluster(districtdummy)
		xtreg 		volume c.date i.month `pandemicmonths' if indicatortype == "`indicatortype'" & district == "`district'", re

		predict 	expect if indicatortype == "`indicatortype'" & district == "`district'"  & !missing(volume), xbu
		replace 	predict = expect if tagged == 1 & indicatortype == "`indicatortype'" & district == "`district'"
		foreach 	var of varlist datemonth_* {
			replace 	predict = predict - _b[`var']*`var' if indicatortype == "`indicatortype'" & district == "`district'"
		}	
		gen 		diff = 							predict-volume  		if indicatortype == "`indicatortype'" & district == "`district'" 		 
		bysort 		date: egen diffmean = 			mean(diff) 					if indicatortype == "`indicatortype'" & district == "`district'" 	 
		bysort 		date: egen predictmean = 		mean(predict) 				if indicatortype == "`indicatortype'" & district == "`district'" 	 
		replace 	b_trend = 						_b[date] 					if indicatortype == "`indicatortype'" & district == "`district'"  

		foreach 	pmonth in `pandemicmonths' {
			replace 	b = 	-1*diffmean/predictmean if `pmonth' & indicatortype == "`indicatortype'" & district == "`district'"  
			*replace 	se = 	_se[`pmonth'] if `pmonth' & indicatortype == "`indicatortype'" & district == "`district'"  
			replace 	p = 	2*ttail(e(df_r),abs(_b[`pmonth']/_se[`pmonth'])) if `pmonth' & indicatortype == "`indicatortype'" & district == "`district'"  
		}
		drop 	expect diff diffmean* predictmean*

	}

}
}

replace predict = round(predict)
/*************************************************************************
	   *Section D: Output
   *************************************************************************/

drop datemonth*

*keep 		predict* uid date indicator* b* p* se* missing
cap: drop country
gen 		country = "$country"


// Date cleaning
gen 		temp = string(mdy(month(dofm(date)),1,year(dofm(date))),"%tdnn/dd/CCYY")
drop 		date
rename 		temp date


save 		"03 Output\08a Disruptions district\Disruptions_district_${country}", replace

cap: 		erase otherindicators.dta
cap: 		erase missing.dta
cap: 		erase temp.dta

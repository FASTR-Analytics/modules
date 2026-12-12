/********************** DATA CLEANING ************************************
	   **************************************************************************
	   Monitoring Disruptions in Essential Services due to COVID-19
	   Stata code for analysis support the GFF-funded project
	   * Section A: Data setup
	   **************************************************************************
   *************************************************************************/

clear
set 		more off
*capture 	log close

/*************************************************************************
	   *Section A: Data load and setting up analysis directories
   *************************************************************************/

use "02 Analysis Data/${country}", replace
keep if dofm(year(date)) >= 2018

bysort indicatortype: egen avgvolume = mean(volume)
drop if avgvolume < 5


decode indicatortype, gen(temp)
drop indicatortype
rename temp indicatortype

keep if inlist(indicatortype,"opd","fp","anc1","anc4","delivery","pnc1","bcg","penta1","penta3")
*keep if inlist(indicatortype,"opd")
cap: drop _merge
merge m:1 date province indicatortype using "03 Output/06 Control Chart Output/${country}_chartout"

replace volume = . if outlier == 1
drop 		if missing(volume)


// Assertion: this line should not drop data if import was specified correctly
bys 		indicatortype date uid (volume): keep if _n ==1 
drop 		if missing(indicatortype)

// Indicator naming standardization all lowercase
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


/*************************************************************************
	   *Section B: Regressions
   *************************************************************************/

// Program efficiency: Heterogeneity regressions only on priority indicators


levelsof 	indicatortype
local 		intvars "`r(levels)'"

*added state ALH 4/10/2024
keep panelvar state date province district facility volume year volIM volume_adjust country indicatortype month datemonth* tagged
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




foreach indicatortype in `intvars' {
	disp 		"`indicatortype'"
	*capture: xtreg 		volume c.date i.month  `pandemicmonths' if indicatortype == "`indicatortype'", fe cluster(districtdummy)
	xtreg 		volume c.date i.month `pandemicmonths' if indicatortype == "`indicatortype'", re cluster(district)
	quietly {
		predict 	expect if indicatortype == "`indicatortype'"  & !missing(volume), xbu
		replace 	predict = expect if tagged == 1 & indicatortype == "`indicatortype'"
		foreach 	var of varlist datemonth_* {
			replace 	predict = predict - _b[`var']*`var' if indicatortype == "`indicatortype'"
		}	
		gen 		diff = 							predict-volume  		if indicatortype == "`indicatortype'" 		 
		bysort 		date: egen diffmean = 			mean(diff) 					if indicatortype == "`indicatortype'" 	 
		bysort 		date: egen predictmean = 		mean(predict) 				if indicatortype == "`indicatortype'" 	 
		replace 	b_trend = 						_b[date] 					if indicatortype == "`indicatortype'"  

		foreach 	pmonth in `pandemicmonths' {
			replace 	b = 	-1*diffmean/predictmean if `pmonth' & indicatortype == "`indicatortype'"  
			*replace 	se = 	_se[`pmonth'] if `pmonth' & indicatortype == "`indicatortype'"  
			replace 	p = 	2*ttail(e(df_r),abs(_b[`pmonth']/_se[`pmonth'])) if `pmonth' & indicatortype == "`indicatortype'"  

		}

		drop 	expect diff diffmean* predictmean*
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
format date %tmM_CY

gen 		temp = string(mdy(month(dofm(date)),1,year(dofm(date))),"%tdnn/dd/CCYY")
drop 		date
rename 		temp date


**# Bookmark #1: this gets appended into tableau

save 		"03 Output\07 Disruptions National\Disruptions_${country}", replace

cap: 		erase otherindicators.dta
cap: 		erase missing.dta
cap: 		erase temp.dta

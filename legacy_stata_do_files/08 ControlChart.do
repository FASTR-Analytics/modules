/*******************************************************************************
Control chart 

This do-file aims at creating a control chart for each indicator and province.
Thanks to control charts we will study the change in the volumes of service over time. 
We defined the upper control limit as ....
and a lower control limit as ......
using historical data

Output files:
 - Ghana_control_chart
 - Ghana_chartout

*******************************************************************************/
clear
set 		more off
capture 	log close

*ssc inst carryforward
* Data setup
use "02 Analysis Data/${country}", replace


decode indicatortype, gen(temp)
drop indicatortype
rename temp indicatortype

*To use original volumes excluding outliers (4/5/2024)
*Don't need the missing values (Variable attached to dates for their completeness value)
replace volume = . if outlier == 1
drop if missing(volume)
drop if missing(province)

drop state // for guinea

*Drops in completeness can be interpreted as shocks
*Drops in completeness during the same months as a volume change should not exclude those dates from identification

*Remove previous verified shock events
*Keep all indicators where shocks will be identified (perhaps show OPD only in the presentation)
*keep if inlist(indicatortype,"opd","anc1","delivery","penta3")
*keep low volume indicators out for now

*collapse (sum) volume, by(indicatortype province date date2)
collapse (sum) volume, by(indicatortype date province ) //*need to add state for relevant countries



gen country = "$country"

// Timeset the data for xtreg regressions
cap: drop 	panelvar
*egen 		panelvar = group(indicatortype uid)
egen 		panelvar = group(indicatortype province ) // Instead of having a point representing a facility for each indicator now we will have a point for each province => WHY this change?


tsset panelvar  date
tsfill, full
xfill 		indicatortype province, i(panelvar) 

* drop months with abnormally low volume from contributing to the smoother
gen volume_old = volume

bysort panelvar: egen globalmean = mean(volume) // why choosing the mean that is more sensitive to extremely low/high changes in volume. USing the median can allow to change the next condition on the replacement
replace volume = . if volume/globalmean < .5 // if the change is more than 50% from the average we replace as missing-value

* foreach level of panelvar, the following code creates volume_i containing a 
* linear interpolation (and extrapolation) of volume on date for observations 
* with missing values of volume or tied values of date // filling in missing values
bysort panelvar: ipolate volume date, generate(volume_i) epolate
sort province indicator date


*Generate dummies for the panel structure
gen 		month 	= month(dofm(date))
label 		define month 1 "Jan" 2 "Feb" 3 "Mar" 4 "Apr" 5 "May" 6 "Jun" 7 "Jul" 8 "Aug" 9 "Sep" 10 "Oct" 11 "Nov" 12 "Dec"
label 		val month month


*Deseasonalize

levelsof panelvar, local(panelvar)
gen 		volume_predict = volume_i // why equalizing both?



quietly {
foreach panel of local panelvar {
	disp `panel'
	cap: reg 		volume_i c.date i.month 	if panelvar == `panel'
	*if the number of observation is insufficient ->
	if _rc != 2001 {
	local season_mean = (_b[1.month] +_b[2.month] +_b[3.month] +_b[4.month] +_b[5.month] +_b[6.month] +_b[7.month] +_b[8.month] +_b[9.month] +_b[10.month] +_b[11.month] +_b[12.month])/12
	forval 		x= 1/12 {
		replace 	volume_predict = volume - (_b[`x'.month]-`season_mean') if month == `x' & panelvar == `panel'
	}
	}

}





sort panelvar (date)
forval x = 1/12 {
	gen vf`x' = F`x'.volume_predict // F is the lead operator. F1 => one step lead operator=> takes values of volume_predict and shift it up one step and time. // F12 => 12 steps lead operator => takes values of volume_predict and shift it up 12 steps and time 
	gen vl`x' = L`x'.volume_predict // L is the lag operator. L1 => one step lag operator => takes values of volume_predict and shift if down one step and time. // L12 => 12 steps lag operator => takes values of volume_predict and shift it up 12 steps and time
}
egen volume_smooth = rowmean(vf* vl* volume_predict) // volume_smooth is defined as the (row) mean of the different lead/lag operator of volume predict and volume_predict

* if one of the variables specified is missing, the mean wouldn't consider this variable. other obs will contain the mean of all the specified observations. 
drop vf* vl*

foreach x of local panelvar {
su date if panelvar == `x', meanonly 
replace volume_smooth = . if date >= r(max)-6	& 	panelvar == `x' // WHY if date >= r(max)-6??
}
}

bysort indicatortype province: gen resid = volume_predict - volume_smooth
bysort indicatortype province: egen sd = sd(resid)
bysort indicatortype province: gen control = resid/sd
gen date2 = mdy(month(dofm(date)),1,year(dofm(date)))
format date2 %tdnn/dd/ccyy


* Control chart heuristics
gen tag = . // ??
sort panelvar (date)
* Sign change
*replace tag = 9 if L1.control < 0 & control >= 0 | L1.control >= 0 & control < 0 


* Tag timepoints which are unusual
replace tag = 1 if (control >= 2  | control <= -2 ) & !missing(control)

* Tag timepoints which are not unusual
gen pdiff = abs(volume-volume_smooth)/volume_smooth
replace tag = 0 if abs(volume-volume_smooth)/volume_smooth < .05 & !missing(control)
replace tag = 0 if (control <= .5  & control >= -.5 ) & !missing(control)


* Fill in the timepoint in between
bysort panelvar (date): carryforward tag, gen(tagged1) dynamic_condition(control > 0)
bysort panelvar (date): carryforward tagged1, replace dynamic_condition(control < 0)

gsort panelvar -date
* ""carryforward will carry values forward from one observation to the next, filling 
*in missing values with the previous value. This is not intended for imputing 
*missing values; it is regarded as a bad choice for missing-value imputation. The 
*intent is, rather, to fill in "holes", where a value should naturally prevail 
*from one observation to the next. The holes may be artifacts of data management 
*operations such as merging"" => do not understand the next 2 lines
carryforward tag, gen(tagged2) dynamic_condition(control > 0) 
carryforward tagged2, replace dynamic_condition(control < 0)

gen tagged = 0
replace tagged = 1 if tagged1 == 1 | tagged2 == 1
recode tagged (.=0)

bysort date: egen taggedmean = mean(tagged)

replace tagged = 1 if taggedmean > .3

egen temp = group(indicatortype province)
levels temp, local(temp)
foreach x of local temp {
	su date if temp == `x', meanonly 
	replace tagged = 1 if date >= r(max)-6	& 	temp == `x' // WHY if date >= r(max)-6??
}
drop temp

** MANUAL **
*replace tagged = 1 if date >= ym(2014,7) & date <= ym(2015,11) 
*replace tagged = 1 if date >= ym(2020,3) & date <= ym(2020,5) 

export 		delimited using "03 Output/05 Control Chart/${country}_control_chart.csv", replace
save "03 Output/05 Control Chart/${country}_control_chart", replace

import excel "04 Dictionary/Disruption Database/Disruption Database.xlsx", sheet("Sheet1") firstrow clear
keep if country_keep == "$country"
cross using "03 Output/05 Control Chart/${country}_control_chart" /// check this so we put an end date to covid

replace tagged = 1 if ym(startdate_year, startdate_month) <= date & ym(enddate_year, enddate_month) >= date & (indicatortype == indicatortype_keep | indicatortype_keep == "ALL")  
*added state ALH 4/10/2024
keep date  province indicatortype tagged disruption_reason // add state for relevant countries
keep if tagged == 1

bysort date province indicatortype tagged: keep if _n == 1

save "03 Output/06 Control Chart Output/${country}_chartout", replace


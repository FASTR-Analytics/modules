/*
                     Completeness checks
________________________________________________________________________________

This calculates the completeness indicator by indicatortype and date 
The completeness is defined as the number of reports by health facility/indicator, and/or date
divided by the median number of report of that facility, for the specific indicator and/or date

Output file:
 - Ghana_clean_P2
________________________________________________________________________________

*/

use "01 Raw Data/00 Raw Data/${country}_Source_Data", replace

// Measure completeness quickly by dividing by median reporting per month 
keep uid indicatortype date // uid is facility id code
collapse (count) uid, by(indicatortype date) // counting number of reporting facilities by indicator and date
 
* only keeping our core indicators list
// original
*keep if inlist(temp,"opd","fp","anc1","anc4","delivery","pnc1","bcg","penta1","penta3", "delivery_all", "pregnant", "underweight_kmc", "underweight")

// Ethiopia only
*keep if inlist(temp,"opd", "anc4","delivery","pnc1","penta3", "delivery_all", "pregnant", "underweight_kmc", "underweight")

// tagging the indicators we want to keep 
gen tokeep = .
replace tokeep = 1 if indicatortype == "opd":indicatortype
replace tokeep = 1 if indicatortype == "anc1":indicatortype
replace tokeep = 1 if indicatortype == "delivery":indicatortype
replace tokeep = 1 if indicatortype == "penta3":indicatortype
replace 	tokeep = 1 if indicatortype == "anc4":indicatortype
replace 	tokeep = 1 if indicatortype == "pnc1":indicatortype
replace 	tokeep = 1 if indicatortype == "penta1":indicatortype
replace 	tokeep = 1 if indicatortype == "bcg":indicatortype

** if we want to add indicators to analysis we need to add it here
if "$country" == "Ethiopia" {
replace 	tokeep = 1 if indicatortype == "delivery_all":indicatortype
replace 	tokeep = 1 if indicatortype == "pregnant":indicatortype
replace 	tokeep = 1 if indicatortype == "underweight_kmc":indicatortype
replace 	tokeep = 1 if indicatortype == "underweight":indicatortype
}


* generating the median number of reports by indicatortype
bysort 	indicatortype: egen median = median(uid)


// dividing facility id by its median reports
// d = completeness in month, dd = change from last month (dd <=> change between timepoints)
gen 	d = uid/median
* tsset declares the data in memory to be a time series with time variable date
tsset 	indicatortype date
gen 	dd = d.d // here we are using the difference operator (d1=d=D=D1 <=> 1st 
// order differencing) on the variable d (the completeness) <=> variation in 
// completeness from month t and t-1. (this is indicator specifc based on the median)
/*
First-order differencing is the process of taking differences between successive realizations of a time series. The resulting differences are irregular variations that are free from any long run trend or seasonality.*/
// IDEA: RENAME d (completeness) TO SOMETHING ELSE AS CONFUSING WITH d THE DIFFERENCE OPERATOR
*calculate overall mean of variation around the median across indicators sorted by date
bysort date: egen ddmean = mean(dd)
**# Bookmark #2 (ALH): this creates a single mean for all the indicators per month. ex: all indicators from February have the same mean difference in completeness. wouldn't it make more sense to do it per indicator? 

* -> spot issues in completeness and drop that data
gen todrop = 1 if d <= .15 | ddmean <= -.25 // arbitrary -> to adjust with data 

**ESTABLISHING entering and exiting windows frist and last six months (facility-dependent if they are reporting for that indicator)
* keep only the last and first 6 months -> consider the time a facility entered or left the market 
bysort 	indicatortype (date): gen num = _n
gen date2 = -date
bysort 	indicatortype (date2): gen num2 = _n
keep if num <= 6 | num2 <= 6

**# Bookmark #4 (ALH) this drops all the variables we created and keeps the "to drop" tag
keep date indicatortype todrop

// Merge to dataset and drop problematic dates
merge 1:m date indicatortype using "01 Raw Data/00 Raw Data/${country}_Source_Data", nogenerate
** (the variables created above: d dd and dd mean are not kept in this "raw"file-- check where they get dropped, only keeps the todrop variable) 
*only drops that month of data if it doesnt't meet the threshold 
drop if todrop == 1
**# Bookmark #3 (ALH) this would replace the data we have as "Source"

save "01 Raw Data/00 Raw Data/${country}_Source_Data", replace
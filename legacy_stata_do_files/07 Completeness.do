/*******************************************************************************
	   Data completeness

	   This do-file computes data completeness at different geographical levels
	   (national, regional, district)


	   *Output file(s):
	   - Ghana_completeness
	   - Ghana_completeness_disruption
   *******************************************************************************/
use 		"02 Analysis Data/${country}", replace

// Create panel and fill in missing data
egen 		panelvar = group(indicatortype uid)
*added state ALH 4/10/2024
keep 		date indicatortype year state province volume panelvar district indicatortype uid
duplicates drop panelvar date, force
tsset 		panelvar date // tsset declares the data in memory to be a time series 
*with panel identifier "panelvar" and time variable "date"
tsfill, 	full // this fill in gaps in time variable

*added state ALH 4/10/2024
xfill 		indicatortype province district state uid, i(panelvar)  //  the xfill function 
* allows to replace missing values in indicatortype, province and district (the 
* "cluster") using "panelvar"

replace year =  yofd(dofm(date)) if year == . //added March 22, 2024 to impute years from observations where volume was missing

// Create missingness indicator
gen 		completeness = !missing(volume)

// Generate negative date to use for identifying trailing missing data
gen negdate = date*-1

/* Identifying the first (resp. last) date of report of a facility and assuming that this 
	   facility probably existed 12 months before (resp. after) that report -> these facilities are 
	   then included in the denominator

	   This method allows to smooth out the beginning (resp. end) of the reporting time frame  
*/ 
* Identifying the date of first report for each facility and dropping data 12 months 
*BEFORE this date -> (assuming that the facility reported before that date, the 12 months allow to smooth the begining and end of reporting time frame
bysort panelvar (date): gen firstoccurence = sum(completeness)
bysort panelvar firstoccurence (negdate): gen num1 = _n 
drop if firstoccurence == 0 & num1 > 12 


* Identifying the date of last report for each facility and dropping data 12 months 
*AFTER this date
*=> "drop this facility from the denom 12 months from the last report" 
bysort panelvar (negdate): gen lastoccurence = sum(completeness)
bysort panelvar lastoccurence (date): gen num2 = _n 
drop if lastoccurence == 0 & num2 > 12 // specifying the drop of the facility from the denominator if it existed 12 months after the last occurrence

* calculating the completeness at the national level
bysort indicatortype date: egen completeness_national =  mean(completeness)

drop if completeness_national == 0 | completeness_national == .

keep date year indicatortype uid completeness* province district state //*added state ALH 4/10/2024
duplicates drop
merge 1:m date indicatortype uid using "02 Analysis Data/${country}",  nogen

//write code here for year change from missing

gen country= "$country"

decode indicatortype, gen(indicatortypetemp)

**# Bookmark #1 CREATING DQA
gen temp = outlier == 0  & completeness == 1 if inlist(indicatortypetemp,"opd","penta1","anc1") // removing family planning and replacing ANC4 with ANC1 and penta3 with penta1 (March 22, 2024)
replace temp = 0 if sconsistency == 0 & indicatortypetemp == "penta1"
replace temp = 0 if sconsistency == 0 & indicatortypetemp == "anc1" // should we do this with anc1 instead? 
*gen temp = (consistency == 1 | missing(consistency))  & completeness == 1 & outlier == 0 // Old code, not relevant anymore

/*Changed from consistency to sconsistency (March 22, 2024)*/

bysort uid indicatortype year: egen dqa = min(temp)
drop temp

egen district_ = group(province district)
// Create summary metrics 
*added state ALH 4/10/2024

foreach x in country state province district_ {
	bysort `x' indicatortype: egen volume_`x' = total(volume)
	bysort `x' indicatortype: egen volume_adjust_`x' = total(volume_adjust)
	gen deviance_`x' = (volume_`x' -volume_adjust_`x' )/volume_adjust_`x' 

	bysort indicatortypetemp date `x': egen completeness_`x' =  mean(completeness)

	bysort `x' year: egen dqa_`x' = mean(dqa) 
}
drop district_ indicatortypetemp
rename *_ *

preserve
collapse (mean) completeness* outlier* consistency* sconsistency* dqa* deviance*  volume* (count) numfacility = volume , by(state rollingyear country province district indicatortype date) // *added state ALH 4/10/2024 * this creates a district-level dataset by indicatortype and month (ALH 23/09)


save	"03 Output/04 Completeness/${country}_completeness", replace
restore

drop if missing(volume)

save "02 Analysis Data/${country}", replace


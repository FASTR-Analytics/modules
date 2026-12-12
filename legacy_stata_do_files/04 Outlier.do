/**************************************************************************
  * Section C: Outlier algorithm
  
  
This do-files aim to detects outliers in the volume of services reported by 
indicator and to set up some rules to correct for this

QUESTION : why are we replacing the outliers by the mean -> Cf 04-outlier do-file, l. 36-42??
           --> the mean is too sensitive to outliers and skewed data
KS SUGGESTION : replace it by the median
           --> in fact our graph do not falls on a normal distribution
		   --> the median is not influenced by extremely large values 
		       -> more reliable and more stable number than the mean
			   
output files:
 - ghana_clean_P2
 - ghana_outlist
 - ghana_outlier
*************************************************************************/

use "01 Raw Data/00 Raw Data/${country}_Source_Data", replace
/* (ALH)This creates the median volume per indicator and health facility. it gives the same value to all months for that facility. 
*/
bys 		uid indicatortype: 			egen med = median(volume) 	if !missing(volume)	//median service volumes for each facility & indicator	
* 1st definition of outlier - calculating the Median Absolute deviation
* The MAD is the average distance between each data point and the median. It is 
* a measure of variability in a dataset. The MAD might be preferable to the 
* variance or the standard deviation as it is less affected by extremely high or 
* extremely low values and non normality 					
bys 		uid indicatortype: 			egen mad = mad(volume) 		if volume >= med & !missing(volume)		 // compute the MAD

* the median *average absolute deviation residuals (mad_residuals) is used to 
* define the different degrees of outliers (mild vs severe) 

gen 		mad_resid = 				abs(volume - med)/mad 
gen			outlier_mad = 				mad_resid > 10 	& !missing(mad_resid)   // Why 10? 

gen year = year(dofm(date))

*2nd definition of outlier -using the pc function to scale each value to be a percentage of its own total (i.e. within each facility indicatortype & year)
bys 		uid indicatortype year: 	egen pc = pc(volume) 			if !missing(volume), prop					
gen			outlier_pc = 				pc > .8 	& !missing(mad_resid)       //if for a given facility, indicator and time period, the volume reported is greater than 80% of usual reports, tag as an outlier

*bys 		facility_type indicatortype:egen std_all = std(volume)														

*replace 	outlier = 					1 	if 	pc > .8 	 	& !missing(volume) & !missing(pc)							// replace if one datapoint is 75% of year total
* 3rd def of outlier: this rule do not apply on low volumes of service
**# Bookmark #3 (ALH) generating the outlier variable
gen outlier = (outlier_mad == 1 | outlier_pc == 1) & volume > 100               
drop outlier_* pc

gen temp = volume if outlier != 1
**# Bookmark #5 generating VolIM 
*added state 4/10/2024 ALH
bysort indicatortype facility_type date province district state: egen volIM = mean(temp)
drop temp 

*Adjusting the reported volume of service due to outliers. 
gen volume_adjust = .
replace volume_adjust = volIM if outlier == 1                                   // replace outlier volumes of services by the mean
replace volume_adjust = volume if outlier != 1                                  // None-outliers volumes of services are unchanged
*setting different level of outliers report
gen moderate = outlier == 1 & mad_resid > 10
gen severe = outlier == 1 & mad_resid > 20

*added state 4/10/2024 ALH
keep date indicatortype state province district facility indicator facility_type uid sysid volume year outlier volIM volume_adjust 

**# Bookmark #4 (ALH) this is the variable we use in Tableau to subset the data 
egen		maxdate = max(date)
gen 		rollingyear = floor((date-1 - maxdate)/12)
drop 		maxdate

**# Bookmark #1 (ALH) this would replace the existing analysis data. 
save "02 Analysis Data/${country}", replace


bys 		uid indicatortype: 			egen mean = mean(volIM) 	if !missing(volume)							

egen maxdate = max(date)
keep if date >= maxdate-12 // Utility -> for the summary sheet
drop maxdate

keep if outlier == 1
*calculating for the outliers, the percentage change between the volume of 
*service reported and the adjusted 
gen perchange = (volume - volIM)/volIM // perchange =0 => volume reported = volume adjusted
gsort -perchange
gen num = _n
keep if _n <= 5 // select the 5 facilities with the biggest outlier (<=> greatest perchange) 

keep state district facility perchange mean volIM volume indicatortype date

gen country = "$country"
save	"03 Output/01 Outlier List/${country}_outlist", replace 


// Summary Report card
use "02 Analysis Data/${country}", replace
gen country = "$country"

keep date indicatortype outlier volume volIM country province state

	foreach var of varlist indicatortype {
		decode `var', gen(temp)
		drop `var'
		rename temp `var'
	}

*keep if inlist(indicatortype,"opd","bcg","anc1","anc4","delivery","pnc","penta3")


*
gen volume_adjust = .
replace volume_adjust = volIM if outlier == 1
replace volume_adjust = volume if outlier != 1

bysort indicatortype: egen date_min = min(date)
bysort indicatortype: egen date_max = max(date)

*added state ALH 4/10/2024
collapse (sum) volume*, by(date date_min date_max indicatortype province state country)
gen pdiff = (volume-volume_adjust)/volume_adjust
save	"03 Output/02 Outlier Province/${country}_outlier", replace

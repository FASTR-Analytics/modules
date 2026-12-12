/**************************************************************************
  * Consistency
  
• The consistency check aims at determining if the data has any internal 
conflicts, e.g. whether or not the value of two or more data items are not in 
contradiction
• Through this do-file, we specifically calculate the consistency ratio, a metric 
that indicates the consistency between pairwise comparisons

			   
output file:
 - ghana_consistency
*************************************************************************/

use			"02 Analysis Data/${country}", replace

replace 	volume = . if outlier == 1

*bysort indicatortype uid: egen volume_impute2 = mean(volume)

cap: drop maxdate // drops maxdate from previous pull 
cap: drop mindate
cap: bysort year: egen		maxdate = max(date) //  maxdate with new pull information
cap: bysort year: egen		mindate = min(date)

*added state ALH 4/10/2024
collapse 	(sum) volume volIM, by(mindate maxdate province district state indicatortype year) // this uses the imputed volume 

decode 		indicatortype, gen(indictemp)

replace 	indictemp = subinstr(indictemp, " ", "_",.) // this doesnt change anything, indicatortype comes from JSON file and keeps relevant indicators in 02 import.

drop 		if strpos(indictemp,"+") > 0

drop 		if missing(district)
egen 		panel = group(year state province district)


reshape 	wide volume volIM indicatortype, i(panel) j(indictemp) string

cap: 		gen 		ratio_anc1 			= volumeanc1/volumeanc4 // should be > 1
cap: 		gen sratio_anc1 = ratio_anc1 > 1

* anc4 is legacy from previous code, no we use anc1 (they are calculated the same way, check)*
cap: 		gen ratio_anc4				= volumeanc1/volumeanc4 // should be > 1
cap: 		gen sratio_anc4 = ratio_anc4 > 1

cap: 		gen ratio_penta1		 	= volumepenta1/volumepenta3 // should be > 1
cap: 		gen sratio_penta1 = ratio_penta1 > 1

cap: 		gen ratio_penta3	 		= volumepenta1/volumepenta3 // should be > 1
cap: 		gen sratio_penta3 = ratio_penta3 > 1

cap: 		gen ratio_delivery 			= volumebcg/volumedelivery // should be within 30% of 1
cap: 		gen sratio_delivery 		= ratio_delivery <= 1.3 &  ratio_delivery >= .7 // should be within 30% of 1

cap: 		gen ratio_bcg					= volumebcg/volumedelivery  // should be within 30% of 1
cap: 		gen sratio_bcg				= ratio_bcg <= 1.3 &  ratio_bcg >= .7  // should be within 30% of 1

cap: 		gen ratio_pnc1 				= volumepnc1/volumedelivery  // should be within 30% of 1
cap: 		gen sratio_pnc1 			= ratio_pnc1 <= 1.3 &  ratio_pnc1 >= .7  // should be within 30% of 1

gen 		country= "$country"

save		"03 Output/03 Consistency/${country}_consistency", replace 

use "03 Output/03 Consistency/${country}_consistency", replace 

reshape 	long

gen ratio = .
cap: replace ratio = ratio_anc1 if indictemp == "anc1"
cap: replace ratio = ratio_anc4 if indictemp == "anc4"
cap: replace ratio = ratio_bcg if indictemp == "bcg"
cap: replace ratio = ratio_delivery if indictemp == "delivery"
cap: replace ratio = ratio_penta1 if indictemp == "penta1"
cap: replace ratio = ratio_penta3 if indictemp == "penta3"
cap: replace ratio = ratio_pnc1 if indictemp == "pnc1"
drop ratio_*
**# Bookmark #3
rename ratio consistency
replace consistency = . if consistency >= 1 & inlist(indictemp,"anc1","anc4","penta1","penta3") // not sure why originally replaces with missing but we're not using this consistency var moving forward - including only sconsistency (binary coded already whether it meets criteria outlier above)
replace consistency = abs(log(consistency)) //replace the values in the variable consistency with the absolute value of the natural log of each value in consistency.

** absolute ratios? 
gen sratio = .
cap: replace sratio = sratio_anc1 if indictemp == "anc1"
cap: replace sratio = sratio_anc4 if indictemp == "anc4"
cap: replace sratio = sratio_bcg if indictemp == "bcg"
cap: replace sratio = sratio_delivery if indictemp == "delivery"
cap: replace sratio = sratio_penta1 if indictemp == "penta1"
cap: replace sratio = sratio_penta3 if indictemp == "penta3"
cap: replace sratio = sratio_pnc1 if indictemp == "pnc1"
drop sratio_*

rename sratio sconsistency

*added state ALH 4/10/2024
keep indicatortype state province district year consistency sconsistency maxdate mindate
drop if missing(indicatortype) | missing(sconsistency) 

*merge m:1 indicatortype province district year using "${country}/02 Clean/${country}_clean_P2"

joinby indicatortype province district state year using "02 Analysis Data/${country}", unmatched(using)

save "02 Analysis Data/${country}", replace
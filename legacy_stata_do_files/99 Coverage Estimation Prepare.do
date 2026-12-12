
use "02 Analysis Data/${country}", replace

replace 	volume = . if outlier == 1

collapse 	(sum) volume volIM, by(province district indicatortype year)

decode 		indicatortype, gen(indictemp)

replace 	indictemp = subinstr(indictemp, " ", "_",.)

drop 		if strpos(indictemp,"+") > 0

gen 		keepvar = .x
replace 	keepvar = 1 if indictemp == "anc1"
replace 	keepvar = 1 if indictemp == "anc4"
*replace 	keepvar = 1 if strpos(indictemp,"fp") > 0 
replace 	keepvar = 1 if indictemp == "opd"
replace 	keepvar = 1 if indictemp == "pnc1"
replace 	keepvar = 1 if indictemp == "delivery"
replace 	keepvar = 1 if indictemp == "penta3"
replace 	keepvar = 1 if indictemp == "penta1"
replace 	keepvar = 1 if indictemp == "bcg"
keep if 	keepvar  == 1
drop 		keepvar

drop 		if missing(district)
egen 		panel = group(year province district)


reshape 	wide volume volIM indicatortype, i(panel) j(indictemp) string

gen 		country= "$country"

save		"03 Output/12 Annual Volume/${country}_annual", replace 

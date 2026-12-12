* WB Data Portal API

* you will need to install:
*ssc install  libjson
*ssc install  insheetjson

clear all
insheetjson using "http://api.worldbank.org/v2/country/LR/indicator/SP.DYN.CBRT.IN?mrv=10&format=json", showresponse  
 
* Now capture the information of interest
* Create variables for capturing the data
* Call the API and get just the variables of interest
 
 
 

 
set 		more off

* Create a dataset to which we will add data
tempfile	temp 
clear
set 		obs 1
gen  		x = .
save 		`temp',replace

*insheetjson using "http://api.worldbank.org/v2/country/LR/indicator/SP.DYN.CBRT.IN?format=json", showresponse

foreach 	ind in "SP.DYN.CBRT.IN" "SP.POP.TOTL" {
	clear all
	gen str4 date=""
	gen str10 value=""
	gen str20 country = "" 
	gen str20 indicator = "" 
	insheetjson indicator country date value using "http://api.worldbank.org/v2/country/LR/indicator/`ind'?mrv=10&gapfill=Y&format=json", table(2) col(indicator:id country:value date value)
	append 		using 	`temp'
	save 		`temp', replace
}

drop x
destring date value, replace force
drop if country == ""

replace indicator = "cbr" if indicator == "SP.DYN.CBRT.IN"
replace indicator = "totpop" if indicator == "SP.POP.TOTL"
reshape wide value, i(date) j(indicator) string

rename value* *
gen totalbirth = cbr * totpop/1000


save "${country}/02 Clean/${country}_wb_data", replace
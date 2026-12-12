/*******************************************************************************
*	DHIS2 import and mapping code 				

________________________________________________________________________________

The import do-files imports the dataset to perform:
•	Cleanings 
  -> Correcting for the indicators format 
        --> storage type should be consistent with the reported values
        -->	For instance, Stata dates are seen as numbers => important to apply 
		the default %t formats for Stata to interpret these numbers as years, 
		quarters, months… 
           •	%tc, %tC, %td, %tw, %tm, %tq, %th, and %ty 
 ->	Creating IDs, particularly the Unique Identifier 
        -->	UID identifier that marks that particular record as unique from each 
		other record
•	Indicators’ mapping
•	Saving the outputs for later use
______________________________________________________________________________*/


import excel "$path/04 Dictionary/JSONSelection.xlsx", sheet("Sheet1") firstrow allstring clear
drop if missing(dataid)
*import excel "$path/04 Dictionary/JSONSelection.xlsx", sheet("Sheet1") firstrow allstring clear
keep if upper(country) == upper("$country")
drop dataname
compress
keep country dataid category indicatortype 	project initiation pdo

gen drop = 1 if country == "$country"

if "$country" == "DRC" {
replace drop  = 0 if indicatortype=="pfpp" | indicatortype == "fp_ado" | indicatortype == "fp_short" | indicatortype == "fp_long" |  /// also used this row for the target setting
indicatortype == "delivery" | indicatortype == "bcg" | indicatortype == "penta1" | indicatortype == "penta3" |  indicatortype == "opd" | /// these are part of our core that we requested
 indicatortype == "diu" | indicatortype == "implanon" |  indicatortype == "jadelle" | indicatortype == "injectable"  
}

if "$country" == "Nigeria" {
replace drop  = 0 if indicatortype == "delivery" | indicatortype == "bcg" | indicatortype == "penta1" | indicatortype == "penta3" | indicatortype == "pnc1" | indicatortype == "anc1" | indicatortype == "anc4" 
}


replace drop = 0 if indicatortype == "opd" | indicatortype == "anc1" | ///
					indicatortype == "anc4" | indicatortype == "delivery" |	///
					indicatortype == "bcg" | indicatortype == "penta1" | ///
					indicatortype == "penta3" | indicatortype == "pnc1" 
drop if drop == 1

save 		"JSONSelection", replace


clear
set 		more off
capture 	log close
* mkdir creates a new directory (folder)
cap: mkdir "01 Raw Data/${country}/DB"
* Section 1 - Import DHIS2 API formatted indicators
local files : dir "01 Raw Data/${country}" files "*.csv"                             // Identify all CSVs in the folder and store into a local macro


* Creating a temporary file to which we will add data
* Stata temporary files allows to save changes to the data for later use in the 
* same session by avoiding the creation of multiple intermediate files in our 
* hard drive 
tempfile	temp 
clear
set 		obs 1
gen  		x = .
save 		`temp',replace


foreach 	file in `files' {
    disp 		"`file'"
    import 		delimited 	"01 Raw Data/${country}/`file'", encoding("utf-8") clear varn(1) bindquote(strict) //import each file from the list of "files"
	drop 		if missing(total)                                               //drop observations with missing service volume
	cap: tostring organisationunitcode , replace                                // making sure facility ids are recorded as string in all files (otherwise we could have issues when appending)
	cap: tostring orgunitlevel5, replace                                // making sure facility ids are recorded as string in all files (otherwise we could have issues when appending)

	cap: tostring organisationunitid, replace                                   // making sure facility ids are recorded as string in all files (otherwise we could have issues when appending)
	capture: keep 		orgunit* periodid periodcode total dataname dataid organisationunitcode organisationunitid date_downloaded //keep the variables of interest only
	if _rc == 111 {
		keep 		orgunit* periodid total dataname dataid organisationunitcode organisationunitid
	}
	cap: 		destring 	total, replace force                                // sometimes numeric variables are stored as strings, we correct this here
	cap: 		destring 	periodid, replace force                             // sometimes numeric variables are stored as strings, we correct this here
	append 		using 	`temp'                                                  // appending the newly imported/"cleaned" dataset to the temporary file
	save 		`temp', replace                                                 //save the updated temporary file
}

local dbs : dir "01 Raw Data/${country}/DB" files "*.dta"                            
foreach 	db in `dbs' {
	use "01 Raw Data/${country}/DB/`db'", replace // this file will contain the appended and clean file for quicker replacement next time
	cap drop indicatortype
	cap drop category
	append 		using 	`temp'                                                  // appending the newly imported/"cleaned" dataset to the temporary file *** Note (ALH-2024-08-18) this appends new data, but does not replace old data. Important if we are downloading all months since 2018 because the "date downloaded" variable will identify it as new data and add it to the previous 2018 onwards data.
	save 		`temp', replace  //save the updated temporary file
	cap tostring periodid, replace format(%6s)
}


drop 		x                                                                   // drop the empty var x which have been created just for the purpose of appending datasets using temp vars
drop if missing(dataid)   
merge m:1 dataid using "JSONSelection"
drop if _merge == 2
*variable category even in the "DB" data files, how has this indicator appeared in the raw data?
replace category= "ERR" if missing(category)

* Section 2 - Data Cleaning
* At this point of the code, we have a complete Stata dataset of all the CSVs in the folder

* the indicatortype variable is found in the JSONSelection excel file-Data dictionnary

gen temp = date(date_downloaded, "YMD")
drop date_downloaded
rename temp date_downloaded
format date_downloaded %td

** this is dropping duplicate data from previous pulls (if any) // check this because it might not work when we redownload the data again (ALH 8/17/2024)
replace date_downloaded = mdy(1,1,2025) if missing(date_downloaded) 
bysort orgunit* periodid dataname (date_downloaded): keep if _n == _N

*this might not be needed based on code above
collapse 	(max) total (firstnm) dataid organisationunitcode organisationunitid indicatortype category, by(orgunit* periodid dataname)  fast
compress


save "01 Raw Data/${country}/DB/DB_${country}", replace // this file will contain the appended and clean file for quicker replacement next time... If we do not want to replace the DTA, archive it first and then run this line.


* Create a facility ID
* using the code, which may not be availablr for old data so we take the mode
replace organisationunitcode = "" if organisationunitcode == "."                 
bysort orgunit*: egen temp = mode(organisationunitcode), maxmode                // (?true?) foreach facility, this line identifies the most frequent organisationunitcode and replace that code by this most frequent value
replace organisationunitcode = temp
drop temp

* if code isn't there use the orgunit system ID
replace organisationunitcode = organisationunitid if missing(organisationunitcode)
bysort orgunit*: egen temp = mode(organisationunitcode), maxmode
replace organisationunitcode = temp
drop temp

* if that isn't there, take the group of the orgunits
egen temp = group(orgunit*)
replace organisationunitcode = "F" + string(temp) if missing(organisationunitcode)


collapse 	(min) total (firstnm) dataid indicatortype organisationunitcode organisationunitid, by(category orgunit* periodid dataname)  fast
* Convert string dates into Stata date variables. NOTE: Using the tm format
gen 		date = ym(floor(periodid/100), mod(periodid, 100))
format 		date %tm


rename 		total 					volume
rename 		dataname 				indicator
rename 		organisationunitcode 	uid
rename 		organisationunitid 		sysid


* UID creation - checking for data uniqueness 
* The Unique IDentifier marks a particular record as unique from every other record
order 		orgunitlevel?, seq
*drop 		orgunitlevel1 
gen facility = ""
foreach 	var of varlist orgunitlevel? {
			replace 	facility = `var' if !missing(`var')
}
* harmonising the naming of string variables -> especially useful for francophone 
* countries beaucse of the use of accents 
* dealing with this accent issue avoid losing information during our analysis .... NEED TO BE COMPLETED
foreach var of varlist orgunit* {
replace `var' = subinstr(`var',"'","",.)
replace `var' = subinstr(`var',"Ã©","e",.)
replace `var' = subinstr(`var',"Ã¨","e",.) // KS
replace `var' = subinstr(`var',"é","e",.)
replace `var' = subinstr(`var',"è","e",.) // KS
replace `var' = subinstr(`var',"à","a",.)
replace `var' = subinstr(`var',"â","",.)
replace `var' = subinstr(`var',"ô","o",.) // KS
replace `var' = subinstr(`var',"Ã","",.)
replace `var' = subinstr(`var',"Ã¼","u",.)
replace `var' = subinstr(`var',"ü","u",.) // KS
}


do 			"00 Do/02 Mappings/${country}" //  
*''
/*
*keeping provinces of interest for family planning
if "$country" == "DRC" {
keep if (province== "Kasai Central Province"  | province == "Kwilu Province"   |  province == "Kasai Province" | province == "Sud Kivu Province" )
}

dropping Somaliland regions
if "$country" == "Somalia" {
drop if province== "Togdher Region" 
drop if province== "Sanag Region"
}
*/

*keeping provinces of interest for RBF/PDSS
if "$country" == "DRC" {
keep if (province == "Haut Katanga Province" | province == "Haut Lomami Province" | province == "Kwango Province" |  province == "Kwilu Province" | province == "Kinshasa Province" | province == "Lualaba Province" |  province == "Maindombe Province" | province == "Mongala Province" | province == "Maniema Province" | province == "Nord Kivu Province" | province == "Sud Ubangi Province" | province == "Tshuapa Province" | province == "Equateur Province")
}


** Added state in loops below (ALH-4/10/2024)
*drop 		if missing(indicatortype)
keep  	state province district facility uid sysid date volume indicatortype facility_type //state

*drop if strpos(indicatortype,"ancqoc") > 0

* Compress data
foreach var of varlist state facility province district facility_type indicatortype uid  sysid {
encode `var', gen(temp) label(`var')
drop `var'
rename temp `var'
}

*assign the facility number (UID) the mode of province district and type for consistency
foreach var of varlist state facility province district facility_type {
bysort uid: egen temp = mode(`var'), minmode 
replace `var' = temp
drop temp
}
compress                                                                        // reduce the dataset size

*** If we want to add indicators to the analysis we need to modify the JSON file to keep them
*drop if it is not classified in the JSON file indicator type variable (opd, ANC, FP)
drop 		if missing(indicatortype)

// Check if this does not drop relevant data. Fix in the import file.
*no missing values in variable date and if there are missing values in dates, the volume must not be missing. IF FALSE, THIS WILL FLAG/STOP THE CODE AND LOOK AT THE DATA TO UNDERSTAND WHY IT IS HAPPENING.
assert 		missing(date) == 0 | (missing(date) == 1 & (missing(volume) | volume == 0)) 
drop		if missing(date) 

*Checking if there are duplicates in volume per facility-month 
sort 		uid date indicatortype volume
collapse 	(max) volume, by(uid sysid date indicatortype facility_type province district facility state) fast


compress
order state province district facility date facility_type indicatortype uid  volume
sort  state province district facility indicatortype date 


drop if missing(province)
drop if missing(facility)

*keep if inlist(indicatortype,"opd","penta3","delivery","anc1","csection")
cap: drop todrop
save 		"01 Raw Data/00 Raw Data/${country}_Source_Data", replace 



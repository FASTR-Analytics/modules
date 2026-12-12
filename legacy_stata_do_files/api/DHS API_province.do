
clear all


local base = "https://api.dhsprogram.com/rest/dhs/data?"
local subnational = "breakdown=subnational&"

* indicator list: https://api.dhsprogram.com/rest/dhs/indicators?f=html
local indicator ///
"RH_DELP_C_DHF" /// insitutional delivery
"RH_ANCP_W_SKP" /// skilled delivery
"RH_ANCN_W_N4P" /// ANC4
"FP_SRCM_W_TOT" /// mCPR
"CH_VAC1_C_DP1" /// penta1
"CH_VAC1_C_DP3" /// penta3
"CH_VAC1_C_BCG" /// bcg
"CM_PNMR_C_NSB" /// stillbirth
"CM_ECMT_C_IMR" /// infant mortality rate
"CM_ECMR_C_NNR" /// neonatal mortality rate
"CM_ECMR_C_NNR" /// neonatal mortality rate
"FE_FRTY_W_NPG" /// women reproductive age
"FE_FRTR_W_CBR" /// crude birth rate
"FE_FRTR_W_TFR" /// total fertility rate

* country list: https://api.dhsprogram.com/rest/dhs/countries?f=html
local country "AF,BD,GH,LB,CM,CD,ET,GN,HT,MD,KE,MW,ML,NG,SN,SL,UG,ZM,GU,TJ"

/*"AF" 	///	"Afghanistan" 	
"BD" 	///	"Bangladesh" 	
"GH" 	///	"Ghana" 		
"LB" 	///	"Liberia" 		
"CM" 	///	"Cameroon" 		
"CD" 	///	"DRC" 			
"ET" 	///	"Ethiopia" 		
"GN" 	///	"Guinea" 		
"HT" 	///	"Haiti" 		
"MD" 	///	"Madagascar" 	
"KE" 	///	"Kenya" 		
"MW" 	///	"Malawi" 		
"ML" 	///	"Mali" 			
"NG" 	///	"Nigeria" 		
"SN" 	///	"Senegal" 		
"SL" 	///	"SierraLeone" 	
"UG" 	///	"Uganda" 		
"ZM" 	///	"Zambia" 		
*/
local fmat = "csv"

*import delimited using "https://api.dhsprogram.com/rest/dhs/data?breakdown=subnational&indicatorIds=RH_DELP_C_DHF&countryids=KE&lang=en&f=csv"


* Create a dataset to which we will add data
tempfile	temp 
clear
set 		obs 1
gen  		x = .
save 		`temp',replace


foreach 	c in "`country'"{
	foreach 	ind in "`indicator'"{
		clear all
		local url = "`base'" + "`subnational'" + "indicatorIds=" + "`ind'" + "&countryids=" + "`c'" +  "&lang=en&f=" + "`fmat'"
		disp "`url'"
		capture noisily: import delimited using "`url'", stringcols(_all)
		if _rc != 603 {
			append 		using 	`temp'
			save 		`temp', replace
		}
		sleep 1000
	}
}
use 		`temp', replace
drop x

keep indicator value countryname characteristiclabel surveyyear indicatorid characteristiclabel surveytype surveyid		//updated to include surveyid (10/04/2023)
replace characteristiclabel = subinstr(characteristiclabel,".","",.)
rename characteristiclabel region

bysort surveyyear indicator region countryname: keep if _n == 1

drop if countryname == ""
destring surveyyear, replace
destring value, replace

sort indicatorid surveyyear


rename surveytype source
drop if source == "MIS"		//new restriction (10/04/2023)
gen source2 = "DHS"
rename countryname country
rename surveyyear year
rename surveyid surveyname 	//added (10/04/2023)
gen indicatortype = ""
replace indicatortype = "bcg" 		if indicatorid == "CH_VAC1_C_BCG"
replace indicatortype = "penta1" 	if indicatorid == "CH_VAC1_C_DP1"
replace indicatortype = "penta3" 	if indicatorid == "CH_VAC1_C_DP3"
replace indicatortype = "delivery" 	if indicatorid == "RH_DELP_C_DHF"
replace indicatortype = "anc4" 		if indicatorid == "RH_ANCN_W_N4P"
replace indicatortype = "anc1" 		if indicatorid == "RH_ANCP_W_SKP"
replace indicatortype = "fp" 		if indicatorid == "FP_EVUA_W_MOD"
replace indicatortype = "still" 	if indicatorid == "CM_PNMR_C_NSB" // stillbirth
replace indicatortype = "imr" 		if indicatorid == "CM_ECMT_C_IMR" // infant mortality rate
replace indicatortype = "nmr" 		if indicatorid == "CM_ECMR_C_NNR" // neonatal mortality rate
replace indicatortype = "womenrepage" 		if indicatorid == "FE_FRTY_W_NPG" // women reproductive age
replace indicatortype = "crudebr" 	if indicatorid == "FE_FRTR_W_CBR" // crude birth rate
replace indicatortype = "tfr" 		if indicatorid == "FE_FRTR_W_TFR" // total fertility rate


drop indicatorid

keep if !missing(indicatortype)

drop source*
rename value value_dhs
rename indicator indicator_dhs


rename value dhs
egen panel = group(country region year)
drop indicator_dhs
reshape wide dhs surveyname, i(panel) j(indicatortype) string		//included surveyname
keep dhs* country year region surveynamewomenrepage
rename surveynamewomenrepage surveyname 		//all survey names are the same across indicators & within a year and region in the sample
order surveyname, first
replace country = "DRC" if country == "Congo Democratic Republic"
replace country = "SierraLeone" if country == "Sierra Leone"

rename region province

foreach var of varlist province {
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
replace `var' = subinstr(`var',"¡","i",.) 
replace `var' = subinstr(`var',"¯","i",.) 
replace `var' = subinstr(`var',"ª","e",.) 
}
save "<PROJECT_FOLDER>\01 HMIS Data\01 Output\DHS\DHS_Province.dta", replace


clear all


local base = "https://api.dhsprogram.com/rest/dhs/data?"
*local subnational = "breakdown=subnational&"
local subnational = ""

* indicator list: https://api.dhsprogram.com/rest/dhs/indicators?f=html
local indicator "RH_DELP_C_DHF" "RH_ANCP_W_SKP" "RH_ANCN_W_N4P" "CH_VACS_C_BCG" "CH_VACS_C_PT3" "FP_EVUA_W_MOD"



* country list: https://api.dhsprogram.com/rest/dhs/countries?f=html
local country "AF,BD,GH,LB,CM,CD,ET,GN,HT,MD,KE,MW,ML,NG,SN,SL,UG,ZM"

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

/*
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
	}
}
use 		`temp', replace
drop x
*/


import delimited using "https://<DHIS2_SERVER>/api/29/analytics.csv?dimension=ou:LEVEL-1;LHNiyIWuLdc&dimension=dx:Npn5Klx9e3N&dimension=pe:2020&displayProperty=NAME&ignoreLimit=TRUE&hierarchyMeta=true&hideEmptyRows=TRUE&skipMeta=true&rows=ou;pe;dx;suIsiOSQf21", stringcols(_all) clear
                        

save "<PROJECT_FOLDER>\01 HMIS Data\01 Output\DHIS2", replace
clear
set 		more off
capture 	log close


global	pdir "C:\Users\\`c(username)'\OneDrive - WBG"
global	path "$pdir\Essential Health Service Monitoring in times of COVID\"

cd 			"$path"

local files : dir "$path\\99 Supplemental Materials\MICS\MICS DATA" files "*.csv" // Identify all CSVs in the folder and store into a local macro
disp `files'
* Create a dataset to which we will add data
tempfile	temp 
clear
set 		obs 1
gen  		x = .
save 		`temp',replace


foreach 	file in `files' {
    disp 		"`file'"
    import delimited "$path\\99 Supplemental Materials\MICS\MICS DATA/`file'", delimiter(comma) bindquote(strict) varnames(1) stripquote(yes) asfloat clear encoding("utf-8") stringcols(_all)
	append 		using 	`temp'
	save 		`temp', replace
}

drop if missing(dataflow)


/* Downloaded from https://data.unicef.org/resources/data_explorer/unicef_f/?ag=UNICEF&df=GLOBAL_DATAFLOW&ver=1.0&dq=.CME_MRM0+CME_MRY0T4+DM_POP_GRT+DM_POP_TOT+DM_POP_U5+IM_BCG+IM_HEPBB+IM_HPV+IM_HIB3+IM_DTP3+IM_DTP1+MNCH_ANC1+MNCH_ANC4+MNCH_INSTDEL+MNCH_IPTP+MNCH_MMR+MNCH_PNCMOM+NT_ANT_BAZ_NE3..&startPeriod=2010&endPeriod=2022
*/
gen keep = .
replace keep = 1 if indicator == "CME_MRM0: Neonatal mortality rate"
replace keep = 1 if indicator == "CME_MRY0: Infant mortality rate"
replace keep = 1 if indicator == "CME_MRY0T4: Under-five mortality rate"
replace keep = 1 if indicator == "CME_MRY1T4: Child mortality rate (aged 1-4 years)"
replace keep = 1 if indicator == "CME_SBR: Stillbirth rate"
replace keep = 1 if indicator == "DM_POP_GRT: Population annual growth rate"
replace keep = 1 if indicator == "DM_POP_TOT: Total population"
replace keep = 1 if indicator == "DM_POP_U18: Population under age 18"
replace keep = 1 if indicator == "DM_POP_U5: Population under age 5"
replace keep = 1 if indicator == "DM_POP_URBN: Share of urban population"
replace keep = 1 if indicator == "IM_BCG: Percentage of live births who received bacille Calmette-Guerin (vaccine against tuberculosis)"
replace keep = 1 if indicator == "IM_DTP1: Percentage of surviving infants who received the first dose of DTP-containing vaccine"
replace keep = 1 if indicator == "IM_DTP3: Percentage of surviving infants who received the third dose of DTP-containing vaccine"
replace keep = 1 if indicator == "IM_HEPB3: Percentage of surviving infants who received the third dose of hep B-containing vaccine"
replace keep = 1 if indicator == "IM_HEPBB: Percentage of live births who received hepatitis-B-containing vaccine within 24 hours of birth"
replace keep = 1 if indicator == "IM_HIB3: Percentage of surviving infants who received the third dose of Hib-containing vaccine"
replace keep = 1 if indicator == "IM_IPV1: Percentage of surviving infants who received the first dose of inactivated polio-containing vaccine"
replace keep = 1 if indicator == "IM_MCV1: Percentage of surviving infants who received the first dose of measles-containing vaccine"
replace keep = 1 if indicator == "IM_MCV2: Percentage of children who received the 2nd dose of measles-containing vaccine, as per administered in the national schedule"
replace keep = 1 if indicator == "IM_PCV3: Percentage of surviving infants who received the third dose of pneumococcal conjugate-containing vaccine (PCV)"
replace keep = 1 if indicator == "IM_POL3: Percentage of surviving infants who received the third dose of inactivated polio-containing vaccine"
replace keep = 1 if indicator == "IM_ROTAC: Percentage of surviving infants who received the last dose of rotavirus-containing vaccine (2nd or 3rd dose depending on vaccine used)"
replace keep = 1 if indicator == "MNCH_ANC1: Antenatal care 1+ visit - percentage of women (aged 15-49 years) attended at least once during pregnancy by skilled health personnel"
replace keep = 1 if indicator == "MNCH_ANC4: Antenatal care 4+ visits - percentage of women (aged 15-49 years) attended at least four times during pregnancy by any provider"
replace keep = 1 if indicator == "MNCH_CSEC: C-section rate - percentage of deliveries by cesarean section"
replace keep = 1 if indicator == "MNCH_DEMAND_FP: Demand for family planning satisfied with modern methods - percentage of women (aged 15-49 years)"
replace keep = 1 if indicator == "MNCH_INSTDEL: Institutional deliveries - percentage of deliveries in a health facility"
replace keep = 1 if indicator == "MNCH_MATERNAL_DEATHS: Maternal deaths (estimated)"
replace keep = 1 if indicator == "MNCH_MLRACT: Malaria, first line treatment - percentage of febrile children (under age 5) receiving ACT (first line antimalarial drug), among those receiving any antimalarial drugs"
replace keep = 1 if indicator == "MNCH_MMR: Maternal mortality ratio (number of maternal deaths per 100,000 live births)"
replace keep = 1 if indicator == "MNCH_ORS: Diarrhoea treatment - percentage of children (under age 5) with diarrhoea who received ORS (packets or pre-packaged fluids)"
replace keep = 1 if indicator == "MNCH_ORSZINC: Diarrhoea treatment - percentage of children (under age 5) with diarrhoea who received ORS and zinc"
replace keep = 1 if indicator == "MNCH_PNCMOM: Postnatal care for mothers - percentage of women (aged 15-49 years) who received postnatal care within 2 days of giving birth"
replace keep = 1 if indicator == "MNCH_PNCNB: Postnatal care for newborns - percentage of newborns who have a postnatal contact with a health provider within 2 days of delivery"
replace keep = 1 if indicator == "MNCH_SAB: Skilled birth attendant - percentage of deliveries attended by skilled health personnel"
drop if keep != 1
drop keep


drop dataflow
drop time_period_methodtimeperiodacti
drop obs_statusobservationstatus
drop obs_confobservationconfidentaili
drop wgtd_sampl_sizeweightedsamplesiz 
drop obs_footnoteobservationfootnote 
drop series_footnoteseriesfootnote 
drop source_linkcitationoforlinktothe 
drop custodiancustodian
drop lower_boundlowerbound 
drop upper_boundupperbound
drop ref_periodreferenceperiod
drop agecurrentage
drop coverage_timetheperiodoftimeforw
drop unit_measureunit


gen keep = .
replace keep = 1 if ref_areageographicarea == "AFG: Afghanistan"
replace keep = 1 if ref_areageographicarea == "BGD: Bangladesh"
replace keep = 1 if ref_areageographicarea == "LBR: Liberia"
replace keep = 1 if ref_areageographicarea == "GHA: Ghana"
replace keep = 1 if ref_areageographicarea == "CMR: Cameroon"
replace keep = 1 if ref_areageographicarea == "COD: Democratic Republic of the Congo"
replace keep = 1 if ref_areageographicarea == "ETH: Ethiopia"
replace keep = 1 if ref_areageographicarea == "GIN: Guinea"
replace keep = 1 if ref_areageographicarea == "HTI: Haiti"
replace keep = 1 if ref_areageographicarea == "KEN: Kenya"
replace keep = 1 if ref_areageographicarea == "MWI: Malawi"
replace keep = 1 if ref_areageographicarea == "MLI: Mali"
replace keep = 1 if ref_areageographicarea == "NGA: Nigeria"

replace keep = 1 if ref_areageographicarea == "SEN: Senegal"
replace keep = 1 if ref_areageographicarea == "SOM: Somalia"
replace keep = 1 if ref_areageographicarea == "UGA: Uganda"
replace keep = 1 if ref_areageographicarea == "ZMB: Zambia"
replace keep = 1 if ref_areageographicarea == "GTM: Guatemala"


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


*WHO_AFRO: Africa

*drop if keep != 1
drop keep

drop if sex == "M: Male"
sort indicator sex
bysort ref_areageographicarea indicator (sex): gen sexkeep = sexsex[_N]
drop if sexkeep != sexsex
drop sexkeep sexsex

rename obs_valueobservationvalue value
rename time_period year
destring year, replace force
drop if missing(year)

destring value, replace

replace value = value * 1000 if unit_mult == "3: Thousands"
drop unit_mult

split ref_areageographicarea, parse(":")
rename ref_areageographicarea2 country
drop ref_areageographicarea ref_areageographicarea1
replace country = trim(country)

rename indicatorindicator indicator
rename data_sourcedatasource source

gen indicatortype = ""
*replace indicatortype = "popgrowth" 	if indicator == "DM_POP_GRT: Population annual growth rate"
*replace indicatortype = "poptot" 		if indicator == "DM_POP_TOT: Total population"
*replace indicatortype = "popu5" 		if indicator == "DM_POP_U5: Population under age 5"
replace indicatortype = "nmr" 		if indicator == "CME_MRM0: Neonatal mortality rate"
replace indicatortype = "imr" 		if indicator == "CME_MRY0: Infant mortality rate"
replace indicatortype = "still" 		if indicator == "CME_SBR: Stillbirth rate"
replace indicatortype = "penta1" 		if indicator == "IM_DTP1: Percentage of surviving infants who received the first dose of DTP-containing vaccine"
replace indicatortype = "penta3" 		if indicator == "IM_DTP3: Percentage of surviving infants who received the third dose of DTP-containing vaccine"
replace indicatortype = "delivery" 		if indicator == "MNCH_INSTDEL: Institutional deliveries - percentage of deliveries in a health facility"
replace indicatortype = "fp" 			if indicator == "MNCH_DEMAND_FP: Demand for family planning satisfied with modern methods - percentage of women (aged 15-49 years)"
replace indicatortype = "anc4" 			if indicator == "MNCH_ANC4: Antenatal care 4+ visits - percentage of women (aged 15-49 years) attended at least four times during pregnancy by any provider"
replace indicatortype = "anc1" 			if indicator == "MNCH_ANC1: Antenatal care 1+ visit - percentage of women (aged 15-49 years) attended at least once during pregnancy by skilled health personnel"
replace indicatortype = "bcg" 			if indicator == "IM_BCG: Percentage of live births who received bacille Calmette-Guerin (vaccine against tuberculosis)"
replace indicatortype = "pnc1" 			if indicator == "MNCH_PNCMOM: Postnatal care for mothers - percentage of women (aged 15-49 years) who received postnatal care within 2 days of giving birth"
keep if !missing(indicatortype)
drop indicator

bysort year country indicatortype: gen sourcekeep = _n
drop if sourcekeep != 1
drop sourcekeep

replace source = "WUENIC" if strpos(source,"WHO/UNICEF estimates of national immunization") > 0
compress

rename value mics
egen panel = group(country year)

duplicates drop

reshape wide mics source, i(panel) j(indicatortype) string
drop panel

replace country = "DRC" if country == "Democratic Republic of the Congo"

save "<PROJECT_FOLDER>\99 Supplemental Materials\MICS\MICS", replace


export delimited using "<PROJECT_FOLDER>\99 Supplemental Materials\MICS\MICS.csv", replace

use "01 Output/MICS/MICS", replace
rename source* micsdatasource*


merge 1:1 country year using "01 Output/DHS/DHS"
drop _merge
rename source dhsdatasource

keep *source* year country dhsdatasource 
drop *bcg* *penta*
drop micsdatasourceimr micsdatasourcenmr micsdatasourcestill micsdatasourcefp
gen source = ""
foreach var of varlist mics*source* dhs*source* {
	replace `var' = "" if strpos(`var',"Multiple") == 0 & "`var'" != "dhsdatasource"
	replace source = `var' if !missing(`var')
}

keep country year source
drop if missing(source)
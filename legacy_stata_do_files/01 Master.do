/********************** MASTER FILE **************************************
**************************************************************************

QUIC Update
**************************************************************************
*************************************************************************/
clear
set more off
capture log close

*Install all packages that this project requires:
*net install xfill, from( https://www.sealedenvelope.com/)

if _rc != 0 {
	net install xfill, from( https://www.sealedenvelope.com/)
	}

/*************************************************************************
	   *Section A: Project folder globals per user
*************************************************************************/
global	pdir "C:\Users\\`c(username)'\OneDrive - WBG"
global	path "<PROJECT_FOLDER>\01 HMIS data"

cd 			"$path"

/*************************************************************************
*Section B: Set globals	
*************************************************************************/
global enrolledcountries ///
	   "Nigeria" 	
	   
* To run for all countries, keep the below as empty quotes
global tempcountry		"Nigeria"


/**************************************************************************
* Section C: Run project files looping through enrolled countries
**************************************************************************/
if "$tempcountry" != "" {
	global country 				"${tempcountry}"
	global enrolledcountries	"${tempcountry}"
}
foreach country in "$enrolledcountries" 	{
	global country = "`country'"
	do "00 Do\01 Master\02 Import"
	do "00 Do\01 Master\03 CompletenessCheck"
	do "00 Do\01 Master\04 Outlier"
	do "00 Do\01 Master\05 Consistency" 
	do "00 Do\01 Master\07 Completeness"
	
	do "00 Do\01 Master\08 ControlChart" // covid
	do "00 Do\01 Master\09 DisruptionAnalysis" // covid
	do "00 Do\01 Master\10 DisruptionAnalysis_province" // covid
	*do "00 Do\01 Master\11 COVID-19 Disruptions" // covid
	*do "00 Do\01 Master\11 COVID-19 Disruptions Province" // covid

	do "00 Do\01 Master\AnnualVolume" 
	*do "00 Do\01 Master\facility_characteristics" 	
	*do "00 Do\01 Master\AnnualVolume_SDR" 	
}

do "00 Do\01 Master\13 Combine CSVs"
do "00 Do\01 Master\12 CoverageEstimate"
do "00 Do\01 Master\12 CoverageEstimate_province.do"

/*
	   "Afghanistan" 	///
	   "Bangladesh" 	///
	   "Cameroon" 		///
	   "DRC" 			///
	   "Ethiopia" 		///
	   "Ghana" 			///
	   "Guinea" 		///
	   "Haiti" 			///
	   "Kenya" 			///
	   "Liberia" 		///
	   "Madagascar" 	///
	   "Malawi" 		///	
	   "Mali" 			///
	   "Nigeria" 		///
	   "Senegal" 		/// 
	   "SierraLeone" 	///
	   "Somalia" 		///
	   "Uganda" 		

*		do "00 Do\01 Master\indicators" 	//  IN DEVELOPMENT
*		do "00 Do\01 Master\PDO_DD" 		//  IN DEVELOPMENT
*		do "00 Do\01 Master\PDO"		 	//  IN DEVELOPMENT

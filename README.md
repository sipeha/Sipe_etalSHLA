Repository in progress and will be updated as the manuscript is finalized
## *Reintroduction strategy development and evaluation for a threatened grassland passerine using decision analysis* 

#### Hannah A. Sipe, Gary L. Slater, Abby E. Bratt, Scott F. Pearson, and Sarah J Converse

##### Please contact the first author for questions about the code or data: (HA Sipe: sipeh369@gmail.com)
##### Secondary contact: Sarah Converse (sconver@usgs.gov)

_______________________________________________________________________________________

## Abstract

Conservation translocations, including reintroduction, are increasingly common management actions used to conserve species and restore ecosystem function. Reintroduction is challenging due to the complexity of management alternatives and the uncertain outcomes of novel management actions. Decision-analytic methods provide a structured approach that facilitates decision making. We engaged in a decision-analytic process to develop a framework for reintroduction of a threatened grassland passerine, the Streaked Horned Lark (SHLA; Eremophila alpestris strigata), in the state of Washington, USA. SHLA reintroduction has the potential to expand the number of breeding sites for a migratory population that exists in isolated patches of remnant habitat in a highly fragmented landscape. Our goal was to develop a framework that would be useful for making decisions about reintroduction efforts and that could be adapted as needed throughout the reintroduction planning process. This was a collaborative process involving decision makers, stakeholders, and scientific experts. We generated various management alternatives that captured the entire reintroduction process, including the reintroduction site, the release method, and post-release management actions. To evaluate these alternatives in terms of their ability to meet conservation goals, we developed a multi-site population model. To parameterize the model, we elicited expert judgments about demographic parameters under the different reintroduction strategies. Expert judgments were combined with empirical demographic estimates from an integrated population model to predict site-level abundance and persistence. Our predictions identified the reintroduction site and the strategy that resulted in the highest expected number of breeding sites. By assessing the outcomes of reintroduction in terms of the source sites, we found that existing breeding sites had slightly higher abundance and persistence probability when reintroduction occurred. Our framework allowed us to identify an alternative for SHLA reintroduction that best advances SHLA conservation. More broadly, this work offers insight about the development and evaluation of reintroduction strategies for populations in fragmented landscapes.

### Table of Contents 

Folders include scripts, data, results, and figures. See files listed below.

### [scripts](./scripts)

scripts/Elicitation folder:
Format Elicitation data for sim.R
Functions for Format.R

Simulation folder contains scripts for analysis with No Movement (manuscript main text) and Movement (Appendix 3). 

scripts/Simulation/No Movement:

FunctionsforSim_updated_multistrats.R
ProcessAbby'sOutput_updated.R
ReleaseComboFunctions.R
SimCodeToRun_updated_multiStrats.R
StatusQuoSim_updated.R
ToRunMulti_strats.R
ToRunStatusQuo.R
processSimOutput_updated.R
ProcessSimOutputupdated_EV.R

scripts/Simulation/No Movement/Figures:
Figs3and4.R
Figs5_8.R


scripts/Simulation/Movement:

FunctionsforSim_updated_multistrats.R
ProcessAbby'sOutput_updated.R
ReleaseComboFunctions.R
SimCodeToRun_updated_multiStrats.R
StatusQuoSim_updated.R
ToRunMulti_strats.R
ToRunStatusQuo.R
processSimOutput_updated.R
ProcessSimOutputupdated_EV.R

scripts/Simulation/Movement/Figures:
Figs3and4.R
Figs5_8.R


### [data](./data) 

data/Elicitation/Phase 1:

hyperparams part1.csv
Part 1 Anon.csv
Part 1.csv

data/ElicitationPhase 2:
Round 1.csv
Round 2.csv

data/Simulation:
area_updated.csv
SHLAParams.csv

data/Simulation/AbbyOutputandData:
cmrData.RData
nestData.RData

data/Simulation/Bratt_etal IPM output:
cmrData.RData
nestData.RData
out_withburnin_thinned.RData

data/Distmat/POINT:
shapefiles for SHLA sites



### [results](./results)
Movement and No Movement folders both have summarized output from analysis. Raw output too large to store on github, contact author for more information. 

### [figures](./figures)

Manuscript figures ('No Movement' folder):
Figures 3 through 8

Appendix 3 figures ('Movement' folder):
Figures A3_2 through A3_4

### Details of Article 

Sipe, H. A., G. L. Slater, A. E. Bratt, S. F. Pearson, and S. J. Converse. 2026. “ Reintroduction Strategy Development and Evaluation for a Threatened Grassland Passerine Using Decision Analysis.” Animal Conservation 1–17. https://doi.org/10.1111/acv.70122.

### How to Use this Repository 

Not necessary to run scripts in 'scripts/Elicitation' for analysis, elicitation output is already processed and stored in data folder. 

'scripts/Simulation/No Movement/ToRunMulti_strats.R' and 
'scripts/Simulation/No Movement/ToRunStatusQuo.R' run the analysis.

'scripts/Simulation/No Movement/processSimOutput_updated.R' and 
'scripts/Simulation/No Movement/ProcessSimOutputupdated_EV.R' use the raw output from the above analysis scripts and create .RDS files in results folder.



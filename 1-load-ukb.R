# Section 0: Data prepration

rm(list = ls())
options(digits=2)
library(tableone)
library(Publish)
library(scitb)
library(data.table)
library(mice)
library(ggsci)
library(mediation)
library(tidyverse)
library(survival)
library(survminer)
library(patchwork)
library(writexl)

load("~/ukb/covars/covars.rda")        # covariates
load("~/ukb/lifestyle/ls-score.rda")   # lifestyle
load("~/ukb/ho/ho_algo-240809.rda")    # 
load("~/ukb/ho/ho_death-240111.rda")   # Death in registry
load("~/ukb/ho/ho-cmd-fo.rda")         # CMD first occurrences
load("/ukb-newdat/olink3k_ins0.RData") # Proteomics

# Data preparation
names(olink_ins0) <- names(olink_ins0) |> str_replace("olink_instance_0.", "")
prot_list <- names(olink_ins0)[-1]
data_ls_score <- data_ls_score |> 
  filter(eid %in% olink_ins0$eid) |> 
  mice(seed = 123) |> 
  complete() |> # MICE for the low missing rates
  mutate(ls_jama_crude = ls_smo + ls_pa + ls_diet + ls_alco,
         ls_jama_wgt = 0.174*ls_smo + 0.201*ls_pa + 0.004*ls_diet + 0.128*ls_alco,
         ls_7_crude = ls_smo + ls_pa + ls_diet + ls_alco + 
           ls_sleep + ls_tv + ls_socact,
         ls_7_wgt = 0.135*ls_smo + 0.149*ls_pa + 0.114*ls_alco + 
           0.209*ls_sleep + 0.130*ls_tv + 0.265*ls_socact 
         # In main analysis, weights were derived from Cox model within ~50w sample size
  )

eof_dem <- max(data_ho_algo$algo_dem_date,na.rm=T)
alldata <- left_join(data_ls_score, data_cov, by = "eid") |> 
  left_join(data_ho_algo, by = "eid") |> 
  left_join(cmd_processed, by = "eid") |> 
  left_join(ho_death, by = "eid") |> 
  mutate(dem_status = ifelse(is.na(algo_dem_date), 0, 1),
         dem_eof = ifelse(dem_status==1, as.numeric(algo_dem_date),
                          ifelse(death==1, death_date, eof_dem)), # defining end of follow-up - death/dementia/or eof
         dem_tol = dem_eof - as.numeric(date_ins0), # defining time of follow-up
         self_cvd = ifelse(self_angina + self_hrtatt + self_strk>=1, 1, 0), # 10.1038/s41598-022-22469-6
         fo_cvd_base = ifelse(is.na(date_fo_cvd), 0, 
                              ifelse(date_fo_cvd-as.numeric(date_ins0)<=0, 1, 0)), # 10.1001/jamacardio.2022.3191
         fo_strk_base = ifelse(is.na(date_fo_strk), 0, 
                               ifelse(date_fo_strk-as.numeric(date_ins0)<=0, 1, 0)), # stroke
         Dyslipid  = ifelse(is.na(date_fo_dyslipid), 0, 
                            ifelse(date_fo_dyslipid-as.numeric(date_ins0)<=0, 1, 0)),
  )


covs <- alldata |> 
  dplyr::select(eid, age_rec, sex, eth_white,
                tdi, edu_college, smoking, bmi_cat, bmi, pa_mets, pa_cat, 
                dm_baseline, hbp_baseline, fo_cvd_base, fo_strk_base, Dyslipid, phq2_dep) |> 
  mice(seed = 123456) |> 
  complete()

cox_paras <- alldata |> 
  dplyr::select(eid, dem_tol, dem_status) |> 
  filter(dem_tol >=0)

data_analysis <- covs |> 
  left_join(cox_paras, by = "eid") |> 
  left_join(data_ls_score, by = "eid") |> 
  mutate(
    exclude_55 = ifelse(age_rec<55, 1, 0),
    exclude_dem = ifelse(is.na(dem_tol) | dem_tol<=365.25*2, 1, 0),
    exclude_strk = ifelse(fo_strk_base==1, 1, 0),
  )

# Inclusion and exclusion
data_analysis <- filter(data_analysis, exclude_55==0) # 33142
data_analysis <- filter(data_analysis, exclude_dem==0) # 32786
data_analysis <- filter(data_analysis, exclude_strk==0) # 32029

data_analysis <- data_analysis |> 
  left_join(olink_ins0, by = "eid") |> 
  mutate(ls_jama_4 = cut_number(ls_jama_wgt, 4, labels = FALSE),
         ls_7_5 = cut_number(ls_7_wgt, 5, labels = FALSE),
         ls_7_bi = cut_number(ls_7_wgt, 2, labels = FALSE)-1,
         Lifestyle_Score_Quintile = factor(ls_7_5),
         ls_diet = as.numeric(ls_diet),
         ls_alco = as.numeric(ls_alco)
  )
rm(cmd_processed,data_cov,data_ho_algo)

# QC: remove prots with high missing rates
narate <- function(in_var){
  na_obs <- sum(is.na(data_analysis[,in_var]))
  tot_obs <- nrow(data_analysis)
  return(c(var = in_var, na_obs = na_obs, tot_obs = tot_obs, narate = na_obs/tot_obs))
}
narate_prot <- map_df(prot_list, narate) |> 
  mutate(narate = as.numeric(narate))

prot_list <- prot_list[!narate_prot$narate>=0.2]

save.image("ls_prot.RData", compress = TRUE)
load("ls_prot.RData")

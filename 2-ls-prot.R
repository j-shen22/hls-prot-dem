# Section 1: Association between Lifestyle, proteins, and dementia; Explore the potrntial mediation role of proteins
rm(list = ls())
load("ls_prot.RData")

# Analysis 0: Baseline characteristics (Table 1) -----
vars <- c("age_rec","sex","tdi","eth_white","edu_college",
          "ls_smo","ls_pa","ls_diet","ls_alco",
          "ls_sleep","ls_tv","ls_socact",
          "bmi",
          "phq2_dep","dm_baseline","hbp_baseline",
          "fo_cvd_base","Dyslipid")
cat_vars <- c("sex","eth_white","edu_college",
              "ls_smo","ls_pa","ls_diet","ls_alco",
              "ls_sleep","ls_tv","ls_socact",
              "dm_baseline","hbp_baseline",
              "fo_cvd_base","Dyslipid")
tableone <- CreateTableOne(vars = vars, strata = "Lifestyle_Score_Quintile",
                           factorVars = cat_vars, data = data_analysis,
                           addOverall = TRUE) |> 
  print(contDigits=1, test = FALSE, noSpaces = TRUE, printToggle = FALSE)

rownames_list <- c("n",
                        "Age at recruitment (mean (SD))",
                        "Male (n(%))",
                        "TDI (mean (SD))",
                        "White ethnicity (n(%))",
                        "College or university degree (n(%))",
                        "No current smoking (n(%))",
                        "Regular physical activity (n(%))",
                        "Healthy diet (n(%))",
                        "Moderate alcohol consumption (n(%))",
                        "Healthy sleeping duration (n(%))",
                        "Low sedentary behavior (n(%))",
                        "Adequate social activities (n(%))",
                        "BMI  (mean (SD))",
                        "PHQ-2 score (mean (SD))",
                        "Diabetes (n(%))",
                        "Hypertension (n(%))",
                        "Cardiovascular disease (n(%))",
                        "Dyslipidemea (n(%))")
rownames(tableone) <- rownames_list
colnames(tableone) <- c("Overall", paste("Quintile", 1:5))
write.csv(tableone, file = "~/hchen/ls-prot/TableOne.csv")

data_lshigh <- data_analysis |> filter(ls_7_bi == 1)
data_lslow <- data_analysis |> filter(ls_7_bi == 0)
tableone1 <- CreateTableOne(vars = vars, strata = "Lifestyle_Score_Quintile",
                           factorVars = cat_vars, data = data_lshigh,
                           addOverall = TRUE) |> 
  print(contDigits=1, test = FALSE, noSpaces = TRUE, printToggle = FALSE)
rownames(tableone1) <- rownames_list
tableone2 <- CreateTableOne(vars = vars, strata = "Lifestyle_Score_Quintile",
                           factorVars = cat_vars, data = data_lslow,
                           addOverall = TRUE) |> 
  print(contDigits=1, test = FALSE, noSpaces = TRUE, printToggle = FALSE)
rownames(tableone2) <- rownames_list
tableone12 <- cbind(tableone1[,1],tableone2[,1])
colnames(tableone12) <- c("HLS-High", "HLS-Low")
write.csv(tableone12, file = "~/hchen/ls-prot/TableOne_HLSsubgroup.csv")



# Analysis 1: lifestyle and dementia (Figure 2) -----
## 1a: Weighted HLS =====
km.xy <- surv_fit(Surv(dem_tol, dem_status) ~ Lifestyle_Score_Quintile, data = data_analysis)
km <- ggsurvplot(km.xy, 
                 xlim = c(0,365.25*15), ylim = c(0,0.08), xscale = "d_y",
                 xlab = "Time since baseline (year)",
                 fun = "cumhaz", censor = FALSE, 
                 break.x.by = 365.25*5,
                 test.for.trend = TRUE,pval = TRUE,
                 risk.table = FALSE,  palette = 'npg', ggtheme = theme_bw(),
                 legend.labs = c("HLS Quintile 1", "HLS Quintile 2", "HLS Quintile 3", "HLS Quintile 4", "HLS Quintile 5"))

controlled.hr <- coxphSeries(Surv(dem_tol, dem_status)~age_rec + sex + tdi + eth_white + edu_college,
                             vars=c("Lifestyle_Score_Quintile","ls_7_5",
                                    "ls_smo","ls_pa","ls_diet","ls_alco", "ls_sleep","ls_tv","ls_socact"), 
                             data=data_analysis)

hr.xy <- controlled.hr |> 
  slice(1:6) |> 
  mutate(Quintile = c(paste0("Quintile ",1:5), "Per Quintile"))

hr.xy.plot <- hr.xy |> 
  mutate(
    label = paste0(str_sub(HazardRatio, 1, 4), " (",
                   str_sub(Lower, 1, 4), ", ",
                   str_sub(Upper, 1, 4), ")"
    ),
    label = ifelse(HazardRatio==1, "1.00 (Ref)", label),
    Quintile = factor(Quintile, levels = c("Per Quintile", 
                                           "Quintile 5", "Quintile 4", "Quintile 3", "Quintile 2", "Quintile 1"))
  ) |> 
  ggplot(aes(x = HazardRatio, y = Quintile))+
  geom_point(color = "#2A6EBB") + 
  geom_errorbar(aes(xmin = Lower, xmax = Upper), 
                width=0.2, color = "#2A6EBB") + 
  geom_text(aes(label = label), nudge_y = 0.2) + 
  geom_vline(xintercept = 1)+
  theme_bw() + 
  scale_x_continuous(limits = c(0.4, 1.1)) + labs(y = "Overall healthy lifestyle score (weighted)") 

## 1b: seven individual lifestyle factors =====
hr.ind <- controlled.hr |> 
  slice(7:13) |> 
  mutate(Factor = c("No current smoking",
                    "Regular physical activity",
                    "Healthy diet",
                    "Moderate alcohol consumption",
                    "Healthy sleeping duration",
                    "Low sedentary behavior",
                    "Adequate social activities"),
         label = paste0(str_sub(HazardRatio, 1, 4), " (",
                        str_sub(Lower, 1, 4), ", ",
                        str_sub(Upper, 1, 4), ")")
         )

hr.ind.plot <- ggplot(data = hr.ind, aes(x = HazardRatio, y = Factor))+
  geom_point(color = "#2A6EBB") + 
  geom_errorbar(aes(xmin = Lower, xmax = Upper), 
                width=0.2, color = "#2A6EBB") + 
  geom_text(aes(label = label), nudge_y = 0.2) + 
  geom_vline(xintercept = 1)+
  theme_bw()+theme(axis.title.y = element_blank())

Plots_XY <- km$plot / (hr.xy.plot | hr.ind.plot) + plot_annotation(tag_level = "A")
ggsave(plot = Plots_XY, filename="Plots_XY.pdf", 
       width = 11, height = 8)



# Analysis 2: Proteins associated with overall lifestyle and dementia (Figure 3A-C) -----
## Complete case analysis with prots -----
# HLS ~ 406 prots; 23 prots ~ dem; 12 prots associated with both
prot_lm <- function(prot){
  model_i <- lm(eval(parse(text = prot)) ~ ls_7_5 + age_rec + sex + tdi + eth_white + edu_college + phq2_dep+
                  dm_baseline + hbp_baseline + fo_cvd_base + Dyslipid, 
                data = data_analysis)
  return(c(prot = prot, summary(model_i)$coefficients[2,]))
}

prot_lm(prot = prot_list[1])
prot_lm_df <- map_df(prot_list, prot_lm)
ls_prot_table <- prot_lm_df |> 
  data.frame() |> 
  mutate_at(c("Estimate","Std..Error", "t.value", "Pr...t.."), 
            as.numeric) |> 
  mutate(Pbon = p.adjust(Pr...t..,method = "bonferroni"),
         Pfdr = p.adjust(Pr...t..,method = "fdr"),
         rlog10_P = -log10(Pr...t..),
         sig = ifelse(Pbon<0.05, "Bonferroni", 
                      ifelse(Pr...t..<0.05, "Nominal", "Non-sig"))
  ) |> 
  mutate(label = ifelse(rlog10_P %in% sort(rlog10_P, decreasing = TRUE)[1:10], toupper(prot), NA))
ls_prot_sig <- ls_prot_table |> filter(sig == "Bonferroni") 

prot_cox <- function(prot){
  model_i <- coxph(Surv(dem_tol, dem_status) ~ eval(parse(text = prot)) + age_rec + sex + tdi + eth_white + edu_college, 
                   data = data_analysis)
  return(c(prot = prot, summary(model_i)$coefficients[1,]))
}
prot_cox_df <- map_df(prot_list, prot_cox)
dem_prot_table <- prot_cox_df |> 
  data.frame() |> 
  mutate_at(c("coef","exp.coef.", "se.coef.", "z", "Pr...z.."), 
            as.numeric) |> 
  mutate(Pbon = p.adjust(Pr...z..,method = "bonferroni"),
         Pfdr = p.adjust(Pr...z..,method = "fdr"),
         rlog10_P = -log10(Pr...z..),
         sig = ifelse(Pbon<0.05, "Bonferroni",
                      ifelse(Pr...z..<0.05, "Nominal", "Non-sig"))
  ) |> 
  mutate(label = ifelse(rlog10_P %in% sort(rlog10_P, decreasing = TRUE)[1:10], toupper(prot), NA))
dem_prot_sig <- dem_prot_table |> filter(sig == "Bonferroni") 

library(ggrepel)
ls_prot_pt <- ls_prot_table |> 
  ggplot(aes(x = Estimate, y = rlog10_P, color = sig)) + 
  geom_point() + 
  scale_color_bmj() + 
  theme_bw() + 
  geom_text_repel(aes(label = label), size = 3.5, box.padding = 0.3, point.padding = 0.2, force = 1,
                  segment.color = "grey50", segment.size = 0.3) + 
  labs(x = "Beta", y = "-log10(P)", colour = "Significance level")

dem_prot_pt <- dem_prot_table |> 
  ggplot(aes(x = exp.coef., y = rlog10_P, color = sig)) + 
  geom_point() + 
  scale_color_bmj() + 
  theme_bw() + 
  geom_text_repel(aes(label = label), size = 3.5, box.padding = 0.3, point.padding = 0.2, force = 1,
    segment.color = "grey50", segment.size = 0.3) +
  labs(x = "Hazard Ratio", y = "-log10(P)", colour = "Significance level") + 
  scale_x_continuous(trans="log", labels = scales::label_number(accuracy = 0.01))
       
ls_x_dem <- dem_prot_table |> 
  left_join(ls_prot_table, by = "prot") |> 
  mutate(sig = ifelse(Pbon.x < 0.05 & Pbon.y < 0.05, 
                      "Bonferroni",
                      ifelse(Pr...z.. < 0.05 & Pr...t.., 
                             "Nominal", "Non-sig")))
write.csv(ls_x_dem, "Prots_lifestyle_dem.csv")

ls_x_dem_sig <- ls_x_dem |> # 12 proteins retained in mediation analyses
  filter(Pbon.x < 0.05 & Pbon.y < 0.05) |> 
  mutate(Beta = Estimate,
         Beta_lo = Estimate - 1.96*Std..Error,
         Beta_hi = Estimate + 1.96*Std..Error,
         HR = exp.coef.,
         HR_lo = exp(coef - 1.96*se.coef.),
         HR_hi = exp(coef + 1.96*se.coef.))

ls_x_dem_pt <- ls_x_dem_sig |> 
  ggplot(aes(x = Beta, y = exp.coef.)) + 
  geom_point(alpha = 0.8, color = "#2A6EBB") + 
  geom_errorbar(aes(ymin = HR_lo, ymax = HR_hi), alpha = 0.3) + 
  geom_errorbar(aes(xmin = Beta_lo, xmax = Beta_hi), alpha = 0.3) + 
  geom_hline(yintercept = 1.0, alpha = 0.3) + 
  geom_vline(xintercept = 0, alpha = 0.3) + 
  geom_text_repel(aes(label = toupper(prot)), size = 3.5, box.padding = 0.3, point.padding = 0.2, force = 1,
                  segment.color = "grey50", segment.size = 0.3) +
  theme_bw() + 
  labs(y = "Hazard ratio (95% CI) for dementia", 
       x = "Beta (95% CI) for healthy lifestyle score (per quintile)")

ggsave(plot = (ls_prot_pt | dem_prot_pt | ls_x_dem_pt) + plot_annotation(tag_level = "A") & 
         theme(legend.position = "bottom"), 
       filename="Plots_prots.pdf", width = 12, height = 4)



# Analysis 3. Mediation analyses of proteins in the weighted HLS-dementia association (Figure 3D) -----
data_analysis <- data.frame(data_analysis)
covars_main <- c("age_rec", "sex", "tdi", "eth_white", "edu_college")
covars_sen <- c("age_rec", "sex", "tdi", "eth_white", "edu_college", "bmi", "phq2_dep", "dm_baseline", "hbp_baseline", "fo_cvd_base", "Dyslipid")

# each protein mediation
prot_med <- function(prot, covars){
  data_analysis$curr_prot <- data_analysis[, prot]
  all_vars <- c("curr_prot", "ls_7_bi", "dem_tol", "dem_status", covars)
  data_new <- data_analysis |> 
    dplyr::select(all_of(all_vars)) 
  data_new <- data_new[complete.cases(data_new),]
  
  form_xm <- as.formula(paste("curr_prot ~ ls_7_bi +", paste(covars, collapse = " + ")))
  form_xmy <- as.formula(paste("Surv(dem_tol, dem_status) ~ ls_7_bi + curr_prot +", 
                               paste(covars, collapse = " + ")))
  
  model.xm <- lm(form_xm, data = data_new)
  model.xmy <- survreg(form_xmy, data = data_new)
  model.med <- mediate(model.xm, model.xmy, treat = "ls_7_bi", mediator = "curr_prot")
  sum.med <- summary(model.med)
  return(c(prot = prot, quantile(sum.med$n.avg.sims, c(0.025, 0.5, 0.975)), 
           pval=sum.med$n.avg.p))
}
med_prots <- map_df(ls_x_dem_sig$prot, ~ prot_med(.x, covars_main))
med_prots <- med_prots |> 
  mutate_at(.vars = c(2:5), .fun = as.numeric)

# combined proteins mediation
paste(ls_x_dem_sig$prot, collapse = "+")
multi_med_models <- function(prots, covars){
  all_vars <- unique(c("dem_tol", "dem_status", "ls_7_bi", prots, covars))
  data_new <- data_analysis |> 
    dplyr::select(all_of(all_vars)) 
  data_new <- data_new[complete.cases(data_new),]
  
  idx <- sample(nrow(data_new), replace = TRUE)
  data_new <- data_new[idx, ]
  
  form_xy <- as.formula(paste("Surv(dem_tol, dem_status) ~ ls_7_bi +", 
                              paste(covars, collapse = " + ")))
  form_xmy <- as.formula(paste("Surv(dem_tol, dem_status) ~ ls_7_bi +", 
                               paste(c(prots, covars), collapse = " + ")))
  model.xy <- tryCatch(coxph(form_xy, data = data_new), error = function(e) NULL)
  model.xmy <- tryCatch(coxph(form_xmy, data = data_new), error = function(e) NULL)
  
  if (is.null(model.xy) || is.null(model.xmy)) {
    return(c(NA, NA, NA))
  }
  
  coef0 <- model.xy$coefficients[1]
  coef1 <- model.xmy$coefficients[1]
  prop <- (coef0 - coef1) / coef0
  return(c(coef0 = coef0, coef1 = coef1, prop = prop))
}
set.seed(123) 
boot_results <- replicate(1000, multi_med_models(ls_x_dem_sig$prot, covars_main)) # combined mediation for 12 proteins, Bootstrap -> 95% CI
med_combined_prots <- apply(boot_results, 1, function(x) quantile(x, c(0.025, 0.5, 0.975), na.rm = TRUE))

med_plot <- bind_rows(med_prots, tibble(prot = "Combined",
                                        `2.5%` = 0.1050391,`50%`  = 0.1768609,`97.5%` = 0.2993242,pval = 0)) |>
  mutate(prop = `50%` * 100,
         label = paste0(sprintf("%.1f", prop), " (", sprintf("%.1f", `2.5%` * 100), ", ", sprintf("%.1f", `97.5%` * 100), ")")) |>
  arrange(prop) |>
  ggplot(aes(x = prop, y = reorder(toupper(prot), prop, decreasing = FALSE))) + 
  geom_col(aes(fill = prop), width = 0.8, alpha = 0.9) +
  geom_errorbar(aes(xmin = `2.5%`*100, xmax = `97.5%`*100), width=0.2, color = "gray40", linewidth = 0.3) + 
  geom_vline(xintercept = 0, alpha=0.5) + 
  scale_fill_gradient2(low = "#acd2e6", high = "#115fa4") +
  scale_x_continuous(limits = c(-8, 30)) +
  geom_text(aes(label = label, x = -8), col ="black", hjust = 0.2, size = 2.8) +
  theme_bw() + theme(axis.text = element_text(color ="black"), legend.position = "none") + 
  labs(y= NULL, x = "Mediation Proportion (%)", size = NULL)
ggsave(plot = med_plot, filename="Plots_med.pdf", width = 4.6, height = 5.5)



# Analysis 4. Mediation analyses of proteins in the individual lifestyle factors-dementia association (Figure 4E) -----
## 4a: Proteins associated with individual lifestyle factors =====
prot_cmp_lm <- function(prot){
  model_i <- lm(eval(parse(text = prot)) ~ ls_smo + ls_pa + ls_diet + ls_alco + 
                  ls_sleep + ls_tv + ls_socact + age_rec + sex + tdi + 
                  eth_white + edu_college + phq2_dep+
                  dm_baseline + hbp_baseline + fo_cvd_base + Dyslipid, 
                data = data_analysis)
  out_df <- cbind(summary(model_i)$coefficients[2:8,], prot = prot) |> 
    data.frame()
  out_df$component <- rownames(out_df)
  return(out_df)
}

prot_cmp_lm(prot = prot_list[2])
prot_cmp_lm_df <- map_df(prot_list, prot_cmp_lm)

prot_cmp_long <- prot_cmp_lm_df |> 
  mutate_at(.vars = c(1:4), .funs = as.numeric) |> 
  mutate(Comp = case_match(component,
                           "ls_pa" ~ "Regular physical activity",
                           "ls_diet" ~ "Healthy diet",
                           "ls_tv" ~ "Low sedentary behavior",
                           "ls_alco" ~ "Moderate alcohol consumption",
                           "ls_smo" ~ "No current smoking",
                           "ls_sleep" ~ "Healthy sleeping duration",
                           "ls_socact" ~ "Adequate social activities"),
         Protein = prot,
         Beta = Estimate,
         SE = Std..Error,
         P = Pr...t..,
         `P-Bonferroni` = p.adjust(Pr...t.., method = "bonferroni"),
         `Pfdr` = p.adjust(Pr...t.., method = "fdr")) |> 
  dplyr::select(Protein, Comp, Beta:`Pfdr`)
prot_cmp_wide <- prot_cmp_long |> 
  pivot_wider(names_from = Comp,
              names_sep = " for ",
              values_from = Beta:`Pfdr`)

prot_cmp_lm_sig <- prot_cmp_long |> 
  filter(`P-Bonferroni`<0.05) 

write_csv(prot_cmp_wide, file = "Prots_lifestyle_components.csv")


## 4b: proteomic mediation of lifestyle and dementia =====
prot_dem <- read_csv("Prots_lifestyle_dem.csv") |> 
  select(prot, coef, se.coef., Pr...z.., Pbon.x)
prot_dem_sig <- prot_dem |> 
  filter(Pbon.x<0.05) |> 
  mutate(Protein = prot,
         Comp = "Risk of incident dementia",
         Beta = coef,
         SE = se.coef.,
         P = Pr...z..
         ) |> 
  select(Protein, Comp, Beta, SE, P)
prot_cmp_med_sig <- prot_cmp_lm_sig |> 
  filter(Protein %in% prot_dem_sig$Protein)
unique(prot_cmp_med_sig$Protein) 

heat_df1 <- prot_dem_sig |> 
  mutate(HR = exp(Beta),
         HR_lo = exp(Beta - 1.96*SE),
         HR_hi = exp(Beta + 1.96*SE),) |> 
  filter(Protein %in% prot_cmp_med_sig$Protein) |> 
  data.frame()
heat_df2 <- prot_cmp_med_sig |> 
  mutate(Beta_lo = Beta - 1.96*SE,
         Beta_hi = Beta + 1.96*SE) |> 
  data.frame()

heat1 <- ggplot(heat_df1, aes(x = toupper(Protein), y = Comp, fill = HR)) + 
  geom_tile(color = "black") + 
  scale_fill_gradient2(low = "#115fa4", 
                       mid = "white",
                       high = "#CD202C",
                       midpoint = 1,
                       name = "Hazard Ratio for dementia") + 
  theme_pubclean() + 
  theme(axis.text.x = element_text(colour = "black", size = 9),
        axis.text.y = element_text(colour = "black", size = 11)) + 
  labs(x = NULL, y = NULL)

heat2 <- ggplot(heat_df2, aes(x = toupper(Protein), y = Comp, fill = Beta)) + 
  geom_tile(color = "black") + 
  scale_fill_gradient2(low = "#115fa4", 
                       mid = "white",
                       high = "#CD202C",
                       name = "Beta for healthy lifestyle factors") + 
  theme_pubclean()+ 
  theme(axis.text.x = element_text(colour = "black", size = 9),
        axis.text.y = element_text(colour = "black", size = 11)) + 
  labs(x = NULL, y = NULL)
area <- "AA
         BB
         BB
         BB
         BB
         BB"
Plots_cmp_prot <- heat1 / heat2 + plot_layout(design = area, guides = "collect") & 
  theme(legend.position = "bottom")

ggsave(Plots_cmp_prot, filename="Plots_cmp_prot.pdf", width = 10.8, height = 4.5)











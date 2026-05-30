# Section 2: Lifestyle x proteins, and dementia ~ Proteome-Wide Interaction Testing 

rm(list = ls())
load("ls_prot.RData")

# Analysis 1: weighted HLS x proteins interaction (effect modification) (Figure 4A-D) -----
## 1a: Proteome-Wide Interaction Testing: 333 prots for nominal interactions =====
int_cox <- function(prot){
  data_int <- data_analysis |> 
    dplyr::select(dem_tol, dem_status, age_rec, sex, tdi, eth_white, edu_college, 
                  all_of(prot), ls_7_bi, ls_7_5) |> 
    mutate(curr_prot = eval(parse(text = prot)),
           curr_prot = cut_number(curr_prot, 2, labels = FALSE)-1,
           int = curr_prot*ls_7_bi)
  model_i <- coxph(Surv(dem_tol, dem_status) ~ int + curr_prot+ ls_7_bi + age_rec + sex + tdi + eth_white + edu_college, 
                   data = data_int)
  return(c(prot = prot, summary(model_i)$coefficients["int",]))
}

map_df(prot_list[1:2], int_cox)
int_cox_df <- map_df(prot_list, int_cox)
int_cox_df <- int_cox_df |> 
  data.frame() |> 
  mutate_at(.vars = c(2:6), .funs = as.numeric)|> 
  mutate(Pbon = p.adjust(Pr...z..,method = "bonferroni"),
         Pfdr = p.adjust(Pr...z..,method = "fdr"),
         rlog10_P = -log10(Pr...z..),
         # conservative framework for subgroup interaction testing
         # 10.1001/jama.2013.282190, 10.1161/CIRCULATIONAHA.121.056355
         sig = ifelse(Pbon<0.10, "Bonferroni", 
                      ifelse(Pr...z..<0.10, "Nominal", "Non-sig")),
         Protein = prot,
         Coefficient = coef,
         `SE of Coefficients` = se.coef.,
         `P-value` = Pr...z..,
         `P-value (Bonferroni corrected)` = Pbon,
         `P-value (FDR corrected)` = Pfdr)

int_pts <- int_cox_df |> 
  mutate(label = ifelse(rlog10_P %in% sort(rlog10_P, decreasing = TRUE)[1:10], toupper(prot), NA)) |> 
  ggplot(aes(x = coef, y = rlog10_P, color = sig)) + 
  geom_point(alpha = 0.75) + 
  scale_color_bmj() + 
  theme_bw() + 
  theme(legend.position = "bottom") + 
  #geom_text(aes(label = label, x = coef-0.05*coef, y = rlog10_P*1.1)) + 
  geom_text_repel(aes(label = label), size = 3.5, box.padding = 0.3, point.padding = 0.3, force = 1,
                  segment.color = "grey50", segment.size = 0.3) + 
  labs(y = "-log10(P)", x = "Interaction Coefficient", 
       color = "Significance level")

int_cox_df |> 
  mutate(Protein = toupper(Protein)) |> 
  dplyr::select(Protein, Coefficient:`P-value (FDR corrected)`) |> 
  write_csv("Int_hls.csv")

int_cox_sig <- int_cox_df |> 
  filter(Pr...z..<0.10) # 333 proteins showed nominal significance in the interactions with the overall healthy lifestyle score in relation to dementia risk 

## 1b: K-M Plots & Subgroup analyses: 2 prots for Bonforonni significant interactions =====
int_cox_sig_bon <- int_cox_df |> 
  filter(Pbon<0.10) 

kmdata <- data_analysis |> 
  mutate(AGRN = cut_number(agrn, 2, labels = FALSE) |> factor(labels = c("1" = "Low", "2" = "High")),
         PLA2G7 = cut_number(pla2g7, 2, labels = FALSE) |> factor(labels = c("1" = "Low", "2" = "High")),
         Lifestyle = ls_7_bi|> factor(labels = c("0" = "Low", "1" = "High")))

# AGRN 
surv.int1 <- surv_fit(Surv(dem_tol, dem_status) ~ Lifestyle, data = kmdata)
km.int1 <- ggsurvplot_facet(surv.int1,data = kmdata, 
                       xlim = c(0,365.25*15), ylim = c(0,0.08), 
                       xscale = "d_y",
                       xlab = "Time since baseline (year)",
                       fun = "cumhaz", censor = FALSE, 
                       break.x.by = 365.25*5,
                       conf.int = TRUE,
                       facet.by = c("AGRN"),
                       risk.table = FALSE, pval = TRUE, 
                       palette = pal_nejm("default", alpha = 0.6)(8), ggtheme = theme_bw()) +
  theme(strip.text = element_text(size = 11.5)) 
# PLA2G7
km.int2 <- ggsurvplot_facet(surv.int1,data = kmdata, 
                            xlim = c(0,365.25*15), ylim = c(0,0.08), 
                            xscale = "d_y",
                            xlab = "Time since baseline (year)",
                            fun = "cumhaz", censor = FALSE, 
                            break.x.by = 365.25*5,
                            conf.int = TRUE,
                            facet.by = c("PLA2G7"),
                            risk.table = FALSE, pval = TRUE, 
                            palette = pal_nejm("default", alpha = 0.6)(8), ggtheme = theme_bw()) +
  theme(strip.text = element_text(size = 11.5)) 

# Subgroup analysis for AGRN and PLA2G7
fit_mv <- coxph(Surv(dem_tol, dem_status)~Lifestyle + age_rec + sex + tdi + 
                  eth_white + edu_college, data=kmdata)
sub_mv <- subgroupAnalysis(fit_mv, kmdata, treatment="Lifestyle",
                           subgroups=~AGRN+PLA2G7, 
                           factor.reference="inline")

int.hrs <- sub_mv |> 
  data.frame() |> 
  mutate(label = paste0(str_sub(HazardRatio, 1, 4), " (",
                        str_sub(Lower, 1, 4), ", ",
                        str_sub(Upper, 1, 4), ")")
  ) |> 
  ggplot(aes(x = HazardRatio, y = level, color = level))+
  geom_point(size = 2.5, position = position_dodge(width = 0.5)) + 
  geom_errorbar(aes(xmin = Lower, xmax = Upper), 
                width=0.125, linewidth = 1, 
                lineend = "round") + 
  geom_text(aes(label = label), nudge_y = 0.2, size = 4.2) + 
  geom_vline(xintercept = 1)+
  scale_color_manual(values = pal_nejm("default", alpha = 0.8)(8)) + 
  theme_bw() +scale_x_continuous(limits = c(0.4, 1.1)) + 
  labs(x = "Hazard ratio (95% CI) for high v. low healthy lifestyle score", y = "Level of protein") + 
  facet_wrap(facets = vars(subgroups)) +
  theme(strip.text = element_text(size = 11.5)) 

areas <- "ABC
          ADD"
Plot_Int <- int_pts + km.int1 + km.int2 + int.hrs + 
  plot_layout(design = areas, guides = "collect") + plot_annotation(tag_level = "A") &
  theme(legend.position='bottom')
ggsave(Plot_Int, filename="Plot_Int.pdf", width = 10, height = 6.5)



# Analysis 2: Individual lifestyle factors x proteins interaction (effect modification) -----
int_cmp_cox <- function(prot){
  data_int <- data_analysis |> 
    dplyr::select(dem_tol, dem_status, age_rec,sex,tdi,
                  ls_smo, ls_pa, ls_diet, ls_alco, ls_sleep, 
                  ls_tv, ls_socact, 
                  eth_white, edu_college, all_of(prot)) |> 
    mutate(curr_prot = eval(parse(text = prot)),
           curr_prot = cut_number(curr_prot, 2, labels = FALSE)-1)
  model_i <- coxph(Surv(dem_tol, dem_status) ~ curr_prot*(ls_smo+ls_pa+ls_diet+ls_alco+ls_sleep+
                                                            ls_tv+ls_socact) + 
                     age_rec + sex + tdi + eth_white + edu_college, data = data_int)
  
  int_list <- c("curr_prot:ls_smo",
                "curr_prot:ls_pa",
                "curr_prot:ls_diet",
                "curr_prot:ls_alco",
                "curr_prot:ls_sleep",
                "curr_prot:ls_tv",
                "curr_prot:ls_socact")
  
  out_df <- cbind(summary(model_i)$coefficients[int_list,], prot = prot, interaction = int_list) |> 
    data.frame()
  return(out_df)
}

int_cmp_cox_df <- map(prot_list, int_cmp_cox)
int_cmp_long <- bind_rows(int_cmp_cox_df) |> 
  group_by(interaction) |> 
  mutate(
    coef = as.numeric(coef),
    HR = exp(coef),
    Pr...z.. = as.numeric(Pr...z..),
    Pbon = p.adjust(Pr...z.., method = "bonferroni"),
    Pfdr = p.adjust(Pr...z.., method = "fdr"),
    rlog10_P = -log10(Pr...z..),
    sig = ifelse(Pbon<0.10, "Bonferroni", 
                 ifelse(Pr...z..<0.10, "Nominal", "Non-sig")),
    Protein = toupper(prot),
    Coefficient = coef,
    `SE of Coefficients` = se.coef.,
    `P-value` = Pr...z..,
    `P-value (Bonferroni corrected)` = Pbon,
    `P-value (FDR corrected)` = Pfdr,
    Comp = case_match(interaction,
                      "curr_prot:ls_pa" ~ "Regular physical activity",
                      "curr_prot:ls_diet" ~ "Healthy diet",
                      "curr_prot:ls_tv" ~ "Low sedentary behavior",
                      "curr_prot:ls_alco" ~ "Moderate alcohol consumption",
                      "curr_prot:ls_smo" ~ "No current smoking",
                      "curr_prot:ls_sleep" ~ "Healthy sleeping duration",
                      "curr_prot:ls_socact" ~ "Adequate social activities")
  )

int_cmp_wide <- int_cmp_long |> 
  ungroup() |> 
  dplyr::select(Protein:Comp) |> 
  pivot_wider(names_from = Comp,
              names_sep = " for interaction with ",
              values_from = Coefficient:`P-value (FDR corrected)`) |> 
  mutate(Protein = toupper(Protein))
write_csv(int_cmp_wide, file = "Int_cmp.csv")


######
int_pa_sig <- int_cmp_long |> 
  filter(Comp == "Regular physical activity") |>
  filter(Pr...z..<0.10) # 255 nominal sig interaction
int_diet_sig <- int_cmp_long |> 
  filter(Comp == "Healthy diet") |>
  filter(Pr...z..<0.10) # 271 nominal sig interaction
int_tv_sig <- int_cmp_long |> 
  filter(Comp == "Low sedentary behavior") |>
  filter(Pr...z..<0.10) # 304 nominal sig interaction
int_alco_sig <- int_cmp_long |> 
  filter(Comp == "Moderate alcohol consumption") |>
  filter(Pr...z..<0.10) # 219 nominal sig interaction
int_smo_sig <- int_cmp_long |> 
  filter(Comp == "No current smoking") |>
  filter(Pr...z..<0.10) # 235 nominal sig interaction
int_sleep_sig <- int_cmp_long |> 
  filter(Comp == "Healthy sleeping duration") |>
  filter(Pr...z..<0.10) # 347 nominal sig interaction
int_socact_sig <- int_cmp_long |> 
  filter(Comp == "Adequate social activities") |>
  filter(Pr...z..<0.10) # 297 nominal sig interaction

int_cmp_df |> 
  ggplot(aes(x = coef, y = rlog10_P, color = sig)) + 
  geom_point(alpha = 0.75) + 
  scale_color_bmj() + 
  facet_wrap(facets = vars(interaction)) + 
  theme_bw() + labs(y = "-log10(P)")


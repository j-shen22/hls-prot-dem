# Section 2: Protein Score to Stratify Lifestyle-Dementia Associations

rm(list = ls())

setwd("~/Desktop/Projects/About UKB/ls-prot")
load("ls_prot.RData")  

# Analysis 1. Stepwise-derived LPSS, main analysis -----
## Overall lifestyle score stratification (LPSS-HLS) =====
int_hls <- read_csv("2. Interaction/Int_hls.csv")

int_hls <- int_hls |> 
  filter(`P-value` < 0.10) |>
  mutate(Protein = tolower(Protein)) |> 
  arrange(`P-value`) # 333 prot

set.seed(2024)
id_train <- sample(data_analysis$eid, size = length(data_analysis$eid)*0.5)
id_test <- data_analysis$eid[!(data_analysis$eid %in% id_train)]
data_analysis$ls_7_bi <- factor(data_analysis$ls_7_bi)
data_analysis$ls_smo <- factor(data_analysis$ls_smo)
data_analysis$ls_pa <- factor(data_analysis$ls_pa)
data_analysis$ls_diet <- factor(data_analysis$ls_diet)
data_analysis$ls_sleep <- factor(data_analysis$ls_sleep)
data_analysis$ls_alco <- factor(data_analysis$ls_alco)
data_analysis$ls_tv <- factor(data_analysis$ls_tv)
data_analysis$ls_socact <- factor(data_analysis$ls_socact)
data_analysis[is.na(data_analysis)] <- 0 # Mean in N(0,1) for imputation
data_train <- data_analysis |> filter(eid %in% id_train)
data_test <- data_analysis |> filter(eid %in% id_test)

candi_list <- NULL
for (prot in int_hls$Protein){
  # prot <- int_hls$Protein[1]
  candi_list <- c(candi_list, prot)
  prot_plus <- paste0(unlist(candi_list), collapse = "+")
  formula <- paste0("model_i <- coxph(Surv(dem_tol, dem_status) ~ (",
                    prot_plus,
                    ")*ls_7_bi + age_rec + sex + tdi + eth_white + edu_college, data = data_train)"
  )
  model_i <- eval(parse(text = formula))
  coef_i <- summary(model_i)$coefficients
  
  sig_int <- coef_i |> 
    data.frame() |> 
    filter(Pr...z..<0.10) |> 
    rownames()
  sig_int <- sig_int[str_detect(sig_int, ":")]
  sig_int <- str_replace(sig_int, ":ls_7_bi1", "")
  candi_list <- sig_int
}
data_analysis$ls_7_bi <- factor(data_analysis$ls_7_bi)
prot_plus <- paste0(unlist(candi_list), collapse = "+")
formula <- paste0("model_i <- coxph(Surv(dem_tol, dem_status) ~ (",
                  prot_plus,
                  ")*ls_7_bi + age_rec + sex + tdi + eth_white + edu_college, data = data_analysis)"
)

model_final <- eval(parse(text = formula))
coef_final <- summary(model_final)$coefficients
coefs <- coef_final[paste0(candi_list, ":ls_7_bi1"),"coef"]


# HR in training set
pros <- as.matrix(data_train |> dplyr::select(candi_list)) %*% coefs
data_train$pros <- (cut_number(pros, 2, labels = FALSE) - 1) |> factor()
model_ls <- coxph(Surv(dem_tol, dem_status) ~ ls_7_bi + age_rec + sex + tdi + eth_white + edu_college, data = data_train)
sg_train_hr <- subgroupAnalysis(model_ls, data=data_train, treatment = "ls_7_bi",
                          subgroups = "pros")

# HR in testing set
pros <- as.matrix(data_test |> dplyr::select(candi_list)) %*% coefs
data_test$pros <- (cut_number(pros, 2, labels = FALSE) - 1) |> factor()
model_ls <- coxph(Surv(dem_tol, dem_status) ~ ls_7_bi + age_rec + sex + tdi + eth_white + edu_college, data = data_test)
sg_test_hr <- subgroupAnalysis(model_ls, data=data_test, treatment = "ls_7_bi",
                          subgroups = "pros")
data_analysis <- rbind(data_train, data_test)
sg_hr <- subgroupAnalysis(model_ls, data=data_analysis, treatment = "ls_7_bi",
                               subgroups = "pros")
print(sg_hr)



## Individual lifestyle stratification (LPSS for lifestyle factors) =====
int_cmp_wide <- read_csv("2. Interaction/Int_cmp.csv") |>
  mutate(Protein = tolower(Protein))


## No current smoking
int_smo <- int_cmp_wide |> 
  filter(`P-value for interaction with No current smoking` < 0.10) |> 
  arrange(`P-value for interaction with No current smoking`)

candi_list_smo <- NULL
for (prot in int_smo$Protein){
  cat(".")
  candi_list_smo <- c(candi_list_smo, tolower(prot))
  prot_plus <- paste0(unlist(candi_list_smo), collapse = "+")
  formula <- paste0("model_i <- coxph(Surv(dem_tol, dem_status) ~ (",
                    prot_plus,
                    ")*ls_smo + age_rec + sex + tdi + eth_white + edu_college, data = data_train)"
  )
  model_i <- eval(parse(text = formula))
  coef_i <- summary(model_i)$coefficients
  
  sig_int <- coef_i |> 
    data.frame() |> 
    filter(Pr...z..<0.10) |> 
    rownames()
  sig_int <- sig_int[str_detect(sig_int, ":")]
  sig_int <- str_replace(sig_int, ":ls_smo1", "")
  candi_list_smo <- sig_int
}

prot_plus <- paste0(unlist(candi_list_smo), collapse = "+")
formula_smo <- paste0("model_i <- coxph(Surv(dem_tol, dem_status) ~ (",
                      prot_plus,
                      ")*ls_smo + age_rec + sex + tdi + eth_white + edu_college, data = data_train)"
)

model_final_smo <- eval(parse(text = formula_smo))
coef_final_smo <- summary(model_final_smo)$coefficients
coefs_smo <- coef_final_smo[paste0(candi_list_smo, ":ls_smo1"),"coef"]

pros_smo <- as.matrix(data_train[,candi_list_smo]) %*% coefs_smo
data_train$ls_smo <- factor(data_train$ls_smo)
data_train$pros_smo <- (cut_number(pros_smo, 2, labels = FALSE) - 1) |> factor()
model_ls <- coxph(Surv(dem_tol, dem_status) ~ ls_smo + age_rec + sex + tdi + eth_white + edu_college, data = data_train)
sg_train_hr_smo <- subgroupAnalysis(model_ls, data=data_train, treatment = "ls_smo",
                              subgroups = "pros_smo")
pros_smo <- as.matrix(data_test[,candi_list_smo]) %*% coefs_smo
data_test$ls_smo <- factor(data_test$ls_smo)
data_test$pros_smo <- (cut_number(pros_smo, 2, labels = FALSE) - 1) |> factor()
model_ls <- coxph(Surv(dem_tol, dem_status) ~ ls_smo + age_rec + sex + tdi + eth_white + edu_college, data = data_test)
sg_test_hr_smo <- subgroupAnalysis(model_ls, data=data_test, treatment = "ls_smo",
                                    subgroups = "pros_smo")
data_analysis <- rbind(data_train, data_test)
sg_hr_smo <- subgroupAnalysis(model_ls, data=data_analysis, treatment = "ls_smo",
                             subgroups = "pros_smo")


## Regular physical activity
int_pa <- int_cmp_wide |> 
  filter(`P-value for interaction with Regular physical activity` < 0.10) |> 
  arrange(`P-value for interaction with Regular physical activity`)

candi_list_pa <- NULL
for (prot in int_pa$Protein){
  cat(".")
  candi_list_pa <- c(candi_list_pa, tolower(prot))
  prot_plus <- paste0(unlist(candi_list_pa), collapse = "+")
  formula <- paste0("model_i <- coxph(Surv(dem_tol, dem_status) ~ (",
                    prot_plus,
                    ")*ls_pa + age_rec + sex + tdi + eth_white + edu_college, data = data_train)"
  )
  model_i <- eval(parse(text = formula))
  coef_i <- summary(model_i)$coefficients
  
  sig_int <- coef_i |> 
    data.frame() |> 
    filter(Pr...z..<0.10) |> 
    rownames()
  sig_int <- sig_int[str_detect(sig_int, ":")]
  sig_int <- str_replace(sig_int, ":ls_pa1", "")
  candi_list_pa <- sig_int
}

prot_plus <- paste0(unlist(candi_list_pa), collapse = "+")
formula_pa <- paste0("model_i <- coxph(Surv(dem_tol, dem_status) ~ (",
                     prot_plus,
                     ")*ls_pa + age_rec + sex + tdi + eth_white + edu_college, data = data_train)"
)

model_final_pa <- eval(parse(text = formula_pa))
coef_final_pa <- summary(model_final_pa)$coefficients
coefs_pa <- coef_final_pa[paste0(candi_list_pa, ":ls_pa1"),"coef"]

pros_pa <- as.matrix(data_train[,candi_list_pa]) %*% coefs_pa
data_train$ls_pa <- factor(data_train$ls_pa)
data_train$pros_pa <- (cut_number(pros_pa, 2, labels = FALSE) - 1) |> factor()
model_ls <- coxph(Surv(dem_tol, dem_status) ~ ls_pa + age_rec + sex + tdi + eth_white + edu_college, data = data_train)
sg_train_hr_pa <- subgroupAnalysis(model_ls, data=data_train, treatment = "ls_pa",
                             subgroups = "pros_pa")

pros_pa <- as.matrix(data_test[,candi_list_pa]) %*% coefs_pa
data_test$ls_pa <- factor(data_test$ls_pa)
data_test$pros_pa <- (cut_number(pros_pa, 2, labels = FALSE) - 1) |> factor()
model_ls <- coxph(Surv(dem_tol, dem_status) ~ ls_pa + age_rec + sex + tdi + eth_white + edu_college, data = data_test)
sg_test_hr_pa <- subgroupAnalysis(model_ls, data=data_test, treatment = "ls_pa",
                                   subgroups = "pros_pa")
data_analysis <- rbind(data_train, data_test)
sg_hr_pa <- subgroupAnalysis(model_ls, data=data_analysis, treatment = "ls_pa",
                               subgroups = "pros_pa")
print(sg_hr_pa)


## Healthy diet
int_diet <- int_cmp_wide |> 
  filter(`P-value for interaction with Healthy diet` < 0.10) |> 
  arrange(`P-value for interaction with Healthy diet`)

candi_list_diet <- NULL
for (prot in int_diet$Protein){
  cat(".")
  candi_list_diet <- c(candi_list_diet, tolower(prot))
  prot_plus <- paste0(unlist(candi_list_diet), collapse = "+")
  formula <- paste0("model_i <- coxph(Surv(dem_tol, dem_status) ~ (",
                    prot_plus,
                    ")*ls_diet + age_rec + sex + tdi + eth_white + edu_college, data = data_train)"
  )
  model_i <- eval(parse(text = formula))
  coef_i <- summary(model_i)$coefficients
  
  sig_int <- coef_i |> 
    data.frame() |> 
    filter(Pr...z..<0.10) |> 
    rownames()
  sig_int <- sig_int[str_detect(sig_int, ":")]
  sig_int <- str_replace(sig_int, ":ls_diet1", "")
  candi_list_diet <- sig_int
}

prot_plus <- paste0(unlist(candi_list_diet), collapse = "+")
formula_diet <- paste0("model_i <- coxph(Surv(dem_tol, dem_status) ~ (",
                       prot_plus,
                       ")*ls_diet + age_rec + sex + tdi + eth_white + edu_college, data = data_train)"
)

model_final_diet <- eval(parse(text = formula_diet))
coef_final_diet <- summary(model_final_diet)$coefficients
coefs_diet <- coef_final_diet[paste0(candi_list_diet, ":ls_diet1"),"coef"]

pros_diet <- as.matrix(data_train[,candi_list_diet]) %*% coefs_diet
data_train$ls_diet <- factor(data_train$ls_diet)
data_train$pros_diet <- (cut_number(pros_diet, 2, labels = FALSE) - 1) |> factor()
model_ls <- coxph(Surv(dem_tol, dem_status) ~ ls_diet + age_rec + sex + tdi + eth_white + edu_college, data = data_train)
sg_train_hr_diet <- subgroupAnalysis(model_ls, data=data_train, treatment = "ls_diet",
                               subgroups = "pros_diet")

pros_diet <- as.matrix(data_test[,candi_list_diet]) %*% coefs_diet
data_test$ls_diet <- factor(data_test$ls_diet)
data_test$pros_diet <- (cut_number(pros_diet, 2, labels = FALSE) - 1) |> factor()
model_ls <- coxph(Surv(dem_tol, dem_status) ~ ls_diet + age_rec + sex + tdi + eth_white + edu_college, data = data_test)
sg_test_hr_diet <- subgroupAnalysis(model_ls, data=data_test, treatment = "ls_diet",
                                     subgroups = "pros_diet")
data_analysis <- rbind(data_train, data_test)
sg_hr_diet <- subgroupAnalysis(model_ls, data=data_analysis, treatment = "ls_diet",
                               subgroups = "pros_diet")
print(sg_hr_diet)


## Moderate alcohol consumption
int_alco <- int_cmp_wide |> 
  filter(`P-value for interaction with Moderate alcohol consumption` < 0.10) |> 
  arrange(`P-value for interaction with Moderate alcohol consumption`)

candi_list_alco <- NULL
for (prot in int_alco$Protein){
  cat(".")
  candi_list_alco <- c(candi_list_alco, tolower(prot))
  prot_plus <- paste0(unlist(candi_list_alco), collapse = "+")
  formula <- paste0("model_i <- coxph(Surv(dem_tol, dem_status) ~ (",
                    prot_plus,
                    ")*ls_alco + age_rec + sex + tdi + eth_white + edu_college, data = data_train)"
  )
  model_i <- eval(parse(text = formula))
  coef_i <- summary(model_i)$coefficients
  
  sig_int <- coef_i |> 
    data.frame() |> 
    filter(Pr...z..<0.10) |> 
    rownames()
  sig_int <- sig_int[str_detect(sig_int, ":")]
  sig_int <- str_replace(sig_int, ":ls_alco1", "")
  candi_list_alco <- sig_int
}

prot_plus <- paste0(unlist(candi_list_alco), collapse = "+")
formula_alco <- paste0("model_i <- coxph(Surv(dem_tol, dem_status) ~ (",
                       prot_plus,
                       ")*ls_alco + age_rec + sex + tdi + eth_white + edu_college, data = data_train)"
)

model_final_alco <- eval(parse(text = formula_alco))
coef_final_alco <- summary(model_final_alco)$coefficients
coefs_alco <- coef_final_alco[paste0(candi_list_alco, ":ls_alco1"),"coef"]

pros_alco <- as.matrix(data_train[,candi_list_alco]) %*% coefs_alco
data_train$ls_alco <- factor(data_train$ls_alco)
data_train$pros_alco <- (cut_number(pros_alco, 2, labels = FALSE) - 1) |> factor()
model_ls <- coxph(Surv(dem_tol, dem_status) ~ ls_alco + age_rec + sex + tdi + eth_white + edu_college, data = data_train)
sg_train_hr_alco <- subgroupAnalysis(model_ls, data=data_train, treatment = "ls_alco",
                               subgroups = "pros_alco")
pros_alco <- as.matrix(data_test[,candi_list_alco]) %*% coefs_alco
data_test$ls_alco <- factor(data_test$ls_alco)
data_test$pros_alco <- (cut_number(pros_alco, 2, labels = FALSE) - 1) |> factor()
model_ls <- coxph(Surv(dem_tol, dem_status) ~ ls_alco + age_rec + sex + tdi + eth_white + edu_college, data = data_test)
sg_test_hr_alco <- subgroupAnalysis(model_ls, data=data_test, treatment = "ls_alco",
                                     subgroups = "pros_alco")
data_analysis <- rbind(data_train, data_test)
sg_hr_alco <- subgroupAnalysis(model_ls, data=data_analysis, treatment = "ls_alco",
                                subgroups = "pros_alco")
print(sg_hr_alco)


## Healthy sleeping duration
int_sleep <- int_cmp_wide |> 
  filter(`P-value for interaction with Healthy sleeping duration` < 0.10) |> 
  arrange(`P-value for interaction with Healthy sleeping duration`)

candi_list_sleep <- NULL
for (prot in int_sleep$Protein){
  cat(".")
  candi_list_sleep <- c(candi_list_sleep, tolower(prot))
  prot_plus <- paste0(unlist(candi_list_sleep), collapse = "+")
  formula <- paste0("model_i <- coxph(Surv(dem_tol, dem_status) ~ (",
                    prot_plus,
                    ")*ls_sleep + age_rec + sex + tdi + eth_white + edu_college, data = data_train)"
  )
  model_i <- eval(parse(text = formula))
  coef_i <- summary(model_i)$coefficients
  
  sig_int <- coef_i |> 
    data.frame() |> 
    filter(Pr...z..<0.10) |> 
    rownames()
  sig_int <- sig_int[str_detect(sig_int, ":")]
  sig_int <- str_replace(sig_int, ":ls_sleep1", "")
  candi_list_sleep <- sig_int
}

prot_plus <- paste0(unlist(candi_list_sleep), collapse = "+")
formula_sleep <- paste0("model_i <- coxph(Surv(dem_tol, dem_status) ~ (",
                        prot_plus,
                        ")*ls_sleep + age_rec + sex + tdi + eth_white + edu_college, data = data_train)"
)

model_final_sleep <- eval(parse(text = formula_sleep))
coef_final_sleep <- summary(model_final_sleep)$coefficients
coefs_sleep <- coef_final_sleep[paste0(candi_list_sleep, ":ls_sleep1"),"coef"]

pros_sleep <- as.matrix(data_train[,candi_list_sleep]) %*% coefs_sleep
data_train$ls_sleep <- factor(data_train$ls_sleep)
data_train$pros_sleep <- (cut_number(pros_sleep, 2, labels = FALSE) - 1) |> factor()
model_ls <- coxph(Surv(dem_tol, dem_status) ~ ls_sleep + age_rec + sex + tdi + eth_white + edu_college, data = data_train)
sg_train_hr_sleep <- subgroupAnalysis(model_ls, data=data_train, treatment = "ls_sleep",
                                subgroups = "pros_sleep")
pros_sleep <- as.matrix(data_test[,candi_list_sleep]) %*% coefs_sleep
data_test$ls_sleep <- factor(data_test$ls_sleep)
data_test$pros_sleep <- (cut_number(pros_sleep, 2, labels = FALSE) - 1) |> factor()
model_ls <- coxph(Surv(dem_tol, dem_status) ~ ls_sleep + age_rec + sex + tdi + eth_white + edu_college, data = data_test)
sg_test_hr_sleep <- subgroupAnalysis(model_ls, data=data_test, treatment = "ls_sleep",
                                subgroups = "pros_sleep")
data_analysis <- rbind(data_train, data_test)
sg_hr_sleep <- subgroupAnalysis(model_ls, data=data_analysis, treatment = "ls_sleep",
                             subgroups = "pros_sleep")
print(sg_hr_sleep)


## Low sedentary behavior
int_tv <- int_cmp_wide |> 
  filter(`P-value for interaction with Low sedentary behavior` < 0.10) |> 
  arrange(`P-value for interaction with Low sedentary behavior`)

candi_list_tv <- NULL
for (prot in int_tv$Protein){
  cat(".")
  candi_list_tv <- c(candi_list_tv, tolower(prot))
  prot_plus <- paste0(unlist(candi_list_tv), collapse = "+")
  formula <- paste0("model_i <- coxph(Surv(dem_tol, dem_status) ~ (",
                    prot_plus,
                    ")*ls_tv + age_rec + sex + tdi + eth_white + edu_college, data = data_train)"
  )
  model_i <- eval(parse(text = formula))
  coef_i <- summary(model_i)$coefficients
  
  sig_int <- coef_i |> 
    data.frame() |> 
    filter(Pr...z..<0.10) |> 
    rownames()
  sig_int <- sig_int[str_detect(sig_int, ":")]
  sig_int <- str_replace(sig_int, ":ls_tv1", "")
  candi_list_tv <- sig_int
}

prot_plus <- paste0(unlist(candi_list_tv), collapse = "+")
formula_tv <- paste0("model_i <- coxph(Surv(dem_tol, dem_status) ~ (",
                     prot_plus,
                     ")*ls_tv + age_rec + sex + tdi + eth_white + edu_college, data = data_train)"
)

model_final_tv <- eval(parse(text = formula_tv))
coef_final_tv <- summary(model_final_tv)$coefficients
coefs_tv <- coef_final_tv[paste0(candi_list_tv, ":ls_tv1"),"coef"]

pros_tv <- as.matrix(data_train[,candi_list_tv]) %*% coefs_tv
data_train$ls_tv <- factor(data_train$ls_tv)
data_train$pros_tv <- (cut_number(pros_tv, 2, labels = FALSE) - 1) |> factor()
model_ls <- coxph(Surv(dem_tol, dem_status) ~ ls_tv + age_rec + sex + tdi + eth_white + edu_college, data = data_train)
sg_train_hr_tv <- subgroupAnalysis(model_ls, data=data_train, treatment = "ls_tv",
                             subgroups = "pros_tv")
pros_tv <- as.matrix(data_test[,candi_list_tv]) %*% coefs_tv
data_test$ls_tv <- factor(data_test$ls_tv)
data_test$pros_tv <- (cut_number(pros_tv, 2, labels = FALSE) - 1) |> factor()
model_ls <- coxph(Surv(dem_tol, dem_status) ~ ls_tv + age_rec + sex + tdi + eth_white + edu_college, data = data_test)
sg_test_hr_tv <- subgroupAnalysis(model_ls, data=data_test, treatment = "ls_tv",
                             subgroups = "pros_tv")
data_analysis <- rbind(data_train, data_test)
sg_hr_tv <- subgroupAnalysis(model_ls, data=data_analysis, treatment = "ls_tv",
                                 subgroups = "pros_tv")
print(sg_hr_tv)


## Adequate social activities
int_socact <- int_cmp_wide |> 
  filter(`P-value for interaction with Adequate social activities` < 0.10) |> 
  arrange(`P-value for interaction with Adequate social activities`)

candi_list_socact <- NULL
for (prot in int_socact$Protein){
  cat(".")
  candi_list_socact <- c(candi_list_socact, tolower(prot))
  prot_plus <- paste0(unlist(candi_list_socact), collapse = "+")
  formula <- paste0("model_i <- coxph(Surv(dem_tol, dem_status) ~ (",
                    prot_plus,
                    ")*ls_socact + age_rec + sex + tdi + eth_white + edu_college, data = data_train)"
  )
  model_i <- eval(parse(text = formula))
  coef_i <- summary(model_i)$coefficients
  
  sig_int <- coef_i |> 
    data.frame() |> 
    filter(Pr...z..<0.10) |> 
    rownames()
  sig_int <- sig_int[str_detect(sig_int, ":")]
  sig_int <- str_replace(sig_int, ":ls_socact1", "")
  candi_list_socact <- sig_int
}

prot_plus <- paste0(unlist(candi_list_socact), collapse = "+")
formula_socact <- paste0("model_i <- coxph(Surv(dem_tol, dem_status) ~ (",
                         prot_plus,
                         ")*ls_socact + age_rec + sex + tdi + eth_white + edu_college, data = data_train)"
)

model_final_socact <- eval(parse(text = formula_socact))
coef_final_socact <- summary(model_final_socact)$coefficients
coefs_socact <- coef_final_socact[paste0(candi_list_socact, ":ls_socact1"),"coef"]

pros_socact <- as.matrix(data_train[,candi_list_socact]) %*% coefs_socact
data_train$ls_socact <- factor(data_train$ls_socact)
data_train$pros_socact <- (cut_number(pros_socact, 2, labels = FALSE) - 1) |> factor()
model_ls <- coxph(Surv(dem_tol, dem_status) ~ ls_socact + age_rec + sex + tdi + eth_white + edu_college, data = data_train)
sg_train_hr_socact <- subgroupAnalysis(model_ls, data=data_train, treatment = "ls_socact",
                                 subgroups = "pros_socact")
pros_socact <- as.matrix(data_test[,candi_list_socact]) %*% coefs_socact
data_test$ls_socact <- factor(data_test$ls_socact)
data_test$pros_socact <- (cut_number(pros_socact, 2, labels = FALSE) - 1) |> factor()
model_ls <- coxph(Surv(dem_tol, dem_status) ~ ls_socact + age_rec + sex + tdi + eth_white + edu_college, data = data_test)
sg_test_hr_socact <- subgroupAnalysis(model_ls, data=data_test, treatment = "ls_socact",
                                 subgroups = "pros_socact")
data_analysis <- rbind(data_train, data_test)
sg_hr_socact <- subgroupAnalysis(model_ls, data=data_analysis, treatment = "ls_socact",
                                 subgroups = "pros_socact")
print(sg_hr_socact)


# main analysis in overall population
hr_all <- coxphSeries(Surv(dem_tol, dem_status) ~ age_rec + sex + tdi + eth_white + edu_college, 
                      data = data_analysis,
                      vars = c("ls_7_bi", "ls_smo", "ls_diet", 
                               "ls_pa", "ls_alco", "ls_sleep",
                               "ls_tv", "ls_socact"))
test_hr_all <- coxphSeries(Surv(dem_tol, dem_status) ~ age_rec + sex + tdi + eth_white + edu_college, 
                      data = data_test,
                      vars = c("ls_7_bi", "ls_smo", "ls_diet", 
                               "ls_pa", "ls_alco", "ls_sleep",
                               "ls_tv", "ls_socact"))

## export coefs for mr
save(candi_list, coefs, 
     candi_list_smo, coefs_smo, 
     candi_list_pa, coefs_pa, 
     candi_list_diet, coefs_diet, 
     candi_list_alco, coefs_alco, 
     candi_list_sleep, coefs_sleep,
     candi_list_tv, coefs_tv, 
     candi_list_socact, coefs_socact,
     file = "lpss_coef_stepwise.RData")


# Analysis 2. Plots for ProStratScore -----
## Subgroup across LPSSs =====
prot_all <- c(candi_list,
              candi_list_smo,
              candi_list_diet,
              candi_list_pa,
              candi_list_alco,
              candi_list_sleep,
              candi_list_tv,
              candi_list_socact) |> 
  unique() 

sg_hr_all <- bind_rows(sg_hr |> data.frame(), sg_hr_smo |> data.frame(), 
                       sg_hr_diet |> data.frame(), sg_hr_pa |> data.frame(), 
                       sg_hr_alco |> data.frame(), sg_hr_sleep |> data.frame(),
                       sg_hr_tv |> data.frame(), sg_hr_socact |> data.frame())

sg_train_hr_all <- bind_rows(sg_train_hr |> data.frame(), sg_train_hr_smo |> data.frame(), 
                       sg_train_hr_diet |> data.frame(), sg_train_hr_pa |> data.frame(), 
                       sg_train_hr_alco |> data.frame(), sg_train_hr_sleep |> data.frame(),
                       sg_train_hr_tv |> data.frame(), sg_train_hr_socact |> data.frame())

sg_test_hr_all <- bind_rows(sg_test_hr |> data.frame(), sg_test_hr_smo |> data.frame(), 
                             sg_test_hr_diet |> data.frame(), sg_test_hr_pa |> data.frame(), 
                             sg_test_hr_alco |> data.frame(), sg_test_hr_sleep |> data.frame(),
                             sg_test_hr_tv |> data.frame(), sg_test_hr_socact |> data.frame())

## Combined set: training+testing
opt_hr_all <- sg_hr_all |> 
  group_by(subgroups) |> 
  filter(HazardRatio == min(HazardRatio)) |> 
  mutate(Lifetyle = case_match(subgroups,
                               "pros" ~ "Overall (High v. Low)",
                               "pros_smo" ~ "No current smoking",
                               "pros_pa" ~ "Regular physical activity",
                               "pros_diet" ~ "Healthy diet",
                               "pros_alco" ~ "Moderate alcohol consumption",
                               "pros_sleep" ~ "Healthy sleeping duration",
                               "pros_tv" ~ "Low sedentary behavior",
                               "pros_socact" ~ "Adequate social activities",
  ),
  label = paste0(str_sub(HazardRatio, 1, 4), " (",
                 str_sub(Lower, 1, 4), ", ",
                 str_sub(Upper, 1, 4), ")"
  ),
  Population = "Targeted population"
  ) |> 
  ungroup() |> 
  dplyr::select(Population, Lifetyle, HazardRatio, Lower, Upper, pinteraction, label)

nonopt_hr_all <- hr_all |> 
  filter(Units == 1) |> 
  mutate(Lifetyle = c("Overall (High v. Low)",
                      "No current smoking",
                      "Healthy diet",
                      "Regular physical activity",
                      "Moderate alcohol consumption",
                      "Healthy sleeping duration",
                      "Low sedentary behavior",
                      "Adequate social activities"
  ),
  pinteraction = NA,
  label = paste0(str_sub(HazardRatio, 1, 4), " (",
                 str_sub(Lower, 1, 4), ", ",
                 str_sub(Upper, 1, 4), ")"
  ),
  Population = "Overall population"
  ) |> 
  dplyr::select(Population, Lifetyle, HazardRatio, Lower, Upper, pinteraction, label)

## Testing set only
opt_test_hr_all <- sg_test_hr_all |> 
  group_by(subgroups) |> 
  filter(HazardRatio == min(HazardRatio)) |> 
  mutate(Lifetyle = case_match(subgroups,
                               "pros" ~ "Overall (High v. Low)",
                               "pros_smo" ~ "No current smoking",
                               "pros_pa" ~ "Regular physical activity",
                               "pros_diet" ~ "Healthy diet",
                               "pros_alco" ~ "Moderate alcohol consumption",
                               "pros_sleep" ~ "Healthy sleeping duration",
                               "pros_tv" ~ "Low sedentary behavior",
                               "pros_socact" ~ "Adequate social activities",
  ),
  label = paste0(str_sub(HazardRatio, 1, 4), " (",
                 str_sub(Lower, 1, 4), ", ",
                 str_sub(Upper, 1, 4), ")"
  ),
  Population = "Targeted population"
  ) |> 
  ungroup() |> 
  dplyr::select(Population, Lifetyle, HazardRatio, Lower, Upper, pinteraction, label)

nonopt_test_hr_all <- test_hr_all |> 
  filter(Units == 1) |> 
  mutate(Lifetyle = c("Overall (High v. Low)",
                      "No current smoking",
                      "Healthy diet",
                      "Regular physical activity",
                      "Moderate alcohol consumption",
                      "Healthy sleeping duration",
                      "Low sedentary behavior",
                      "Adequate social activities"
  ),
  pinteraction = NA,
  label = paste0(str_sub(HazardRatio, 1, 4), " (",
                 str_sub(Lower, 1, 4), ", ",
                 str_sub(Upper, 1, 4), ")"
  ),
  Population = "Overall population"
  ) |> 
  dplyr::select(Population, Lifetyle, HazardRatio, Lower, Upper, pinteraction, label)


## km curves across LPSSs =====
km_hls_overall <- ggsurvplot(fit = survfit(Surv(dem_tol, dem_status) ~ ls_7_bi, data = data_analysis),
                             xlim = c(0,365.25*15), ylim = c(0,0.08), xscale = "d_y",
                             xlab = "Time since baseline (year)",
                             ylab = "", 
                             title = "Overall population",
                             fun = "cumhaz", censor = FALSE, 
                             break.x.by = 365.25*5,
                             pval = TRUE,
                             risk.table = FALSE,  palette = pal_nejm("default", alpha = 0.6)(8), ggtheme = theme_bw())
hls_densified <- data_analysis |> filter(pros == 0)
km_hls_densified <- ggsurvplot(fit = survfit(Surv(dem_tol, dem_status) ~ ls_7_bi, data = hls_densified),
                               xlim = c(0,365.25*15), ylim = c(0,0.08), xscale = "d_y",
                               xlab = "Time since baseline (year)",
                               title = "Targeted population",
                               fun = "cumhaz", censor = FALSE, 
                               break.x.by = 365.25*5,
                               pval = TRUE,
                               risk.table = FALSE,  palette = pal_nejm("default", alpha = 0.6)(8), ggtheme = theme_bw())
smo_densified <- data_analysis |> filter(pros_smo == 0)
km_smo_densified <- ggsurvplot(fit = survfit(Surv(dem_tol, dem_status) ~ ls_smo, data = smo_densified),
                               xlim = c(0,365.25*15), ylim = c(0,0.08), xscale = "d_y",
                               xlab = "Time since baseline (year)",
                               title = "No current smoking",
                               fun = "cumhaz", censor = FALSE, 
                               break.x.by = 365.25*5,
                               pval = TRUE,
                               risk.table = FALSE,  palette = pal_nejm("default", alpha = 0.6)(8), ggtheme = theme_bw())
diet_densified <- data_analysis |> filter(pros_diet == 0)
km_diet_densified <- ggsurvplot(fit = survfit(Surv(dem_tol, dem_status) ~ ls_diet, data = diet_densified),
                                xlim = c(0,365.25*15), ylim = c(0,0.08), xscale = "d_y",
                                xlab = "Time since baseline (year)",
                                fun = "cumhaz", censor = FALSE, 
                                title = "Healthy diet",
                                break.x.by = 365.25*5,
                                pval = TRUE,
                                risk.table = FALSE,  palette = pal_nejm("default", alpha = 0.6)(8), ggtheme = theme_bw())
pa_densified <- data_analysis |> filter(pros_pa == 0)
km_pa_densified <- ggsurvplot(fit = survfit(Surv(dem_tol, dem_status) ~ ls_pa, data = pa_densified),
                              xlim = c(0,365.25*15), ylim = c(0,0.08), xscale = "d_y",
                              xlab = "Time since baseline (year)",
                              title = "Regular physical activity",
                              fun = "cumhaz", censor = FALSE, 
                              break.x.by = 365.25*5,
                              pval = TRUE,
                              risk.table = FALSE,  palette = pal_nejm("default", alpha = 0.6)(8), ggtheme = theme_bw())
alco_densified <- data_analysis |> filter(pros_alco == 0)
km_alco_densified <- ggsurvplot(fit = survfit(Surv(dem_tol, dem_status) ~ ls_alco, data = alco_densified),
                                xlim = c(0,365.25*15), ylim = c(0,0.08), xscale = "d_y",
                                xlab = "Time since baseline (year)",
                                title = "Moderate alcohol consumption",
                                fun = "cumhaz", censor = FALSE, 
                                break.x.by = 365.25*5,
                                pval = TRUE,
                                risk.table = FALSE,  palette = pal_nejm("default", alpha = 0.6)(8), ggtheme = theme_bw())
sleep_densified <- data_analysis |> filter(pros_sleep == 0)
km_sleep_densified <- ggsurvplot(fit = survfit(Surv(dem_tol, dem_status) ~ ls_sleep, data = sleep_densified),
                                 xlim = c(0,365.25*15), ylim = c(0,0.08), xscale = "d_y",
                                 xlab = "Time since baseline (year)",
                                 title = "Healthy sleeping duration",
                                 fun = "cumhaz", censor = FALSE, 
                                 break.x.by = 365.25*5,
                                 pval = TRUE,
                                 risk.table = FALSE,  palette = pal_nejm("default", alpha = 0.6)(8), ggtheme = theme_bw())
tv_densified <- data_analysis |> filter(pros_tv == 0)
km_tv_densified <- ggsurvplot(fit = survfit(Surv(dem_tol, dem_status) ~ ls_tv, data = tv_densified),
                              xlim = c(0,365.25*15), ylim = c(0,0.08), xscale = "d_y",
                              xlab = "Time since baseline (year)",
                              title = "Low sedentary behavior",
                              fun = "cumhaz", censor = FALSE, 
                              break.x.by = 365.25*5,
                              pval = TRUE,
                              risk.table = FALSE,  palette = pal_nejm("default", alpha = 0.6)(8), ggtheme = theme_bw())
socact_densified <- data_analysis |> filter(pros_socact == 0)
km_socact_densified <- ggsurvplot(fit = survfit(Surv(dem_tol, dem_status) ~ ls_socact, data = socact_densified),
                                  xlim = c(0,365.25*15), ylim = c(0,0.08), xscale = "d_y",
                                  xlab = "Time since baseline (year)",
                                  title = "Adequate social activities",
                                  fun = "cumhaz", censor = FALSE, 
                                  break.x.by = 365.25*5,
                                  pval = TRUE,
                                  risk.table = FALSE,  palette = pal_nejm("default", alpha = 0.6)(8), ggtheme = theme_bw())

## LPSSs derive =====
coefs_combined <- c(coefs,
                    coefs_smo,
                    coefs_pa,
                    coefs_diet,
                    coefs_alco,
                    coefs_sleep,
                    coefs_socact,
                    coefs_tv) |> 
  data.frame()
coefs_combined$name <- rownames(coefs_combined)
coefs_combined[,3:4] <- str_split(coefs_combined$name, ":", simplify = TRUE)
coefs_combined <- coefs_combined |> 
  mutate(
    Protein = toupper(V3),
    Lifestyle = case_match(V4,
                           "ls_7_bi1" ~ " Overall (High v. Low)",
                           "ls_smo1" ~ "No current smoking",
                           "ls_pa1" ~ "Regular physical activity",
                           "ls_diet1" ~ "Healthy diet",
                           "ls_alco1" ~ "Moderate alcohol consumption",
                           "ls_sleep1" ~ "Healthy sleeping duration",
                           "ls_tv1" ~ "Low sedentary behavior",
                           "ls_socact1" ~ "Adequate social activities",
    )
  )
coefs_combined$Coefficient <- coefs_combined[,1]
coefs_combined <- coefs_combined |> 
  dplyr::select(Protein, Lifestyle, Coefficient)
coefs_combined$Weight <- -coefs_combined$Coefficient
write_csv(coefs_combined, "ProtStratScore_Coef_stepwise.csv")


## A. Healthy lifestyle score (Figure 4E-G) ====
coefs_combined1 <- filter(coefs_combined, Lifestyle == " Overall (High v. Low)")
hr_hls_combined <- bind_rows(opt_hr_all[1,], nonopt_hr_all[1,]) |>
  bind_rows(opt_test_hr_all[1,], nonopt_test_hr_all[1,]) |>
  mutate(Dataset = c("Combined dataset", "Combined dataset", "Test dataset", "Test dataset")) |> 
  mutate(Population = ifelse(Population == "All population", "Overall population", Population),
         Population = factor(Population, levels = c("Targeted population", "Overall population"))) 
forest_hr_hls_combined <- ggplot(hr_hls_combined, aes(x = HazardRatio, y = Population, colour = Population)) +
  geom_point(size = 2.5, position = position_dodge(width = 0.5)) + 
  scale_color_manual(values = rev(pal_jama("default", alpha = 1)(2))) +
  geom_errorbar(aes(xmin = Lower, xmax = Upper), 
                width=0.125, linewidth = 1, 
                #position = position_dodge(width = 0.5), 
                lineend = "round") + 
  facet_grid(. ~ Dataset, scales = "free", space = "free") +
  geom_text(aes(label = label), vjust = -1.2, hjust = 0.3, size = 4.2) + 
  geom_vline(xintercept = 1) +
  scale_x_continuous(limits = c(0.25, 1.1), breaks = c(0.3, 0.5, 0.7, 0.9, 1.1)) +
  theme_bw() + labs(x = "Harzard Ratio") + 
  theme(axis.title.y = element_blank(),
        strip.text = element_text(size = 11.5)) 

coefs_combined1 <- arrange(coefs_combined1, Weight)
coefs_combined1 <- coefs_combined1 |> 
  mutate(Protein = factor(Protein, levels = Protein)) |>
  mutate(xid = 1:n()) |>
  mutate(angle = 90 - 360 * (xid - 0.5) / n()) |>
  mutate(hjust = ifelse(angle < -90, 1.5, -0.5)) |>
  mutate(angle = ifelse(angle < -90, angle+180, angle)) 
heat_pss_hls <- ggplot(coefs_combined1, aes(x = Protein, y = Lifestyle, fill = Weight)) + 
  geom_tile(aes(width = 0.9, height = 0.75), linewidth = 0.5) + 
  theme_minimal() +
  scale_fill_gradient2(low = "#2A6EBB", 
                       mid = "white",
                       high = "#CD202C",
                       midpoint = 0) + 
  theme(legend.position = "bottom",
        axis.text = element_blank(),
        axis.title = element_blank(),
        panel.grid = element_blank(),
        aspect.ratio = 1
        #plot.margin = unit(rep(1,4), "cm") 
  ) +
  # geom_circle(aes(x0 = 0, y0 = 0, r = 2), color = NA, fill = NA, linewidth = 0) + 
  labs(y = NULL, x = NULL) +
  coord_polar() + 
  geom_text(aes(x=xid, y=Lifestyle, label=Protein, hjust=hjust), 
            color="black", alpha=1, size=4, 
            angle= coefs_combined1$angle, inherit.aes = FALSE, nudge_y = 0.3) 

area <- "EEAA
         EEBC"
Plots_ProStratS_hls <- 
  forest_hr_hls_combined + 
  km_hls_overall$plot + km_hls_densified$plot + 
  heat_pss_hls + 
  plot_annotation(tag_levels = "A") + 
  plot_layout(design = area) & 
  theme(legend.position = "none")

ggsave(plot = Plots_ProStratS_hls, filename="Plots_ProStratS_stepwise_hls.pdf", 
       width = 11, height = 5)


## B. Lifestyle components (Figure 5) ====
specified_order <- c("No current smoking", "Regular physical activity", "Healthy diet",
                     "Moderate alcohol consumption", "Healthy sleeping duration", "Low sedentary behavior",
                     "Adequate social activities")
hr_comp_combined <- bind_rows(opt_hr_all[-1,], nonopt_hr_all[-1,]) |>
  mutate(Dataset = "Combined dataset") |>
  bind_rows(opt_test_hr_all[-1,], nonopt_test_hr_all[-1,]) |>
  mutate(Dataset = ifelse(is.na(Dataset), "Test dataset", Dataset)) |> 
  mutate(Population = ifelse(Population == "All population", "Overall population", Population),
         Population = factor(Population, levels = c("Targeted population", "Overall population")))
forest_hr_comp_combined <- ggplot(hr_comp_combined, aes(x = HazardRatio, y = factor(Lifetyle, levels = rev(specified_order)),
             color = Population)) +
  geom_point(size = 2.5, position = position_dodge(width = 0.5)) + 
  geom_errorbar(aes(xmin = Lower, xmax = Upper), 
                width=0.2,linewidth = 1, 
                position = position_dodge(width = 0.5)) + 
  geom_text(aes(label = label), vjust = -1.2, size = 4) + 
  geom_vline(xintercept = 1) +
  scale_x_log10(limits = c(0.25, 1.52), breaks = c(0.5, 0.75, 1, 1.25, 1.5))+
  scale_color_manual(values = rev(pal_jama("default", alpha = 1)(2))) +
  facet_grid(. ~ Dataset, scales = "free", space = "free") +
  theme_bw()  +
  theme(strip.text = element_text(size = 13),
        axis.text.x = element_text(size = 10), 
        axis.text.y = element_text(size = 12, colour = "black"),
        axis.title.x = element_text(size = 12),
        axis.title.y = element_blank(),
        legend.position = "bottom",
        plot.title=element_text(size=13),
        plot.margin = unit(c(1, 0, 1, 0), "cm")) 
hr_comp_combined

coefs_combined2 <- filter(coefs_combined, Lifestyle != " Overall (High v. Low)")
specified_order <- c("No current smoking", "Regular physical activity", "Healthy diet",
                     "Moderate alcohol consumption", "Healthy sleeping duration", "Low sedentary behavior",
                     "Adequate social activities")
protein_list <- unique(coefs_combined2$Protein)
theme1 <- theme_pubclean() + 
  theme(strip.background = element_blank(),
        strip.text = element_blank(),
        axis.text.x = element_text(size = 8, angle=90, hjust = 1, colour = "black"),
        axis.text.y = element_text(size = 11, colour = "black"),
        legend.position = "bottom",
        plot.margin = unit(c(0, 0, 1, 0), "cm"))
heat_pss2A <- coefs_combined2 |>
  filter(Protein %in% protein_list[1:94]) |>
  ggplot(aes(x = Protein, y = factor(Lifestyle, levels = rev(specified_order)),
             fill = Weight)) + 
  geom_tile(color = "grey") + 
  scale_fill_gradient2(low = "#2A6EBB", mid = "white", high = "#CD202C", midpoint = 0) + 
  scale_y_discrete(limits = rev(specified_order)) +
  theme1  + 
  labs(x = NULL, y = NULL)
heat_pss2B <- coefs_combined2 |>
  filter(Protein %in% protein_list[95:188]) |>
  ggplot(aes(x = Protein, y = factor(Lifestyle, levels = rev(specified_order)),
             fill = Weight)) + 
  geom_tile(color = "grey") + 
  scale_fill_gradient2(low = "#2A6EBB", mid = "white", high = "#CD202C", midpoint = 0) + 
  scale_y_discrete(limits = rev(specified_order)) +
  theme1 + 
  labs(x = NULL, y = NULL)

area <- "AAABC
         AAADE
         AAAFG
         AAAHI
         JJJJJ
         KKKKK"
Plots_ProStratS_comp <- 
  forest_hr_comp_combined + 
  km_smo_densified$plot + km_pa_densified$plot + 
  km_diet_densified$plot + km_alco_densified$plot + 
  km_sleep_densified$plot + km_tv_densified$plot + 
  km_socact_densified$plot + 
  plot_paf +
  heat_pss2A + heat_pss2B + 
  plot_annotation(tag_levels = "A") + 
  plot_layout(design = area) & 
  theme(legend.position = "none")

ggsave(plot = Plots_ProStratS_comp, filename="Plots_ProStratS_stepwise_components.pdf", 
       width = 13.5, height = 15)



## Post hoc diagnostic for the response to reviewers, not part of the analysis plan: starting from the
## specification of the submitted version (full cohort, Model 3, modal assignment, median imputation with
## missing indicators), change one element at a time towards the revised specification and record the class
## hazard ratios. The last step, multiple imputation, is the primary analysis (revision/output/rev03_models.csv).
## Needs the frame of the submitted version, data/derived/analysis_frame.rds (stages cohort, lca and core of
## code/run_pipeline.sh), and the revised frame and measurement model in data/derived_v2/.
##   Rscript code/revision/rev_13_decomposition.R
## Output: revision/output/rev13_decomposition.csv
source("code/revision/rev_functions.R"); options(survey.lonely.psu = "adjust")
F0 <- readRDS("data/derived/analysis_frame.rds")            # the submitted version's frame (70,190 rows)
C3old <- "age+sex+race4+educ+married+pir_i+pir_m+bmi_i+bmi_m+smoke+pa3+htn+dm+cvd+ydx_i+ydx_m+multi_primary+catype"
des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt, nest = TRUE, data = F0)
m0 <- svycoxph(as.formula(paste("Surv(time,event) ~ lca +", C3old)), design = subset(des, inAnalysis == 1))
b <- coef(m0); V <- vcov(m0)
cat("old specification, full cohort, normal-based:\n"); print(round(exp(cbind(b, b - 1.96*sqrt(diag(V)), b + 1.96*sqrt(diag(V))))[1:3, ], 3))
cat("t109:\n"); print(tab_t(b, V, "^lca")[, c("term","HR","lo","hi","p")], digits = 3)

## new pieces
N <- read.csv("data/derived_v2/nhanes_cancer_design_frame.csv.gz")
ms <- readRDS("data/derived_v2/rev_measurement.rds")
newcls <- data.frame(SEQN = ms$SEQN, cls_new = factor(ms$LEVS[ms$W], ms$LEVS))
F1 <- merge(F0, newcls, by = "SEQN", all.x = TRUE)
F1 <- merge(F1, data.frame(SEQN = N$SEQN, pa_new = N$pa_active, pac = N$pa_collected, ca_new = N$ca_type, ydx_new = N$yrs_dx), by = "SEQN", all.x = TRUE)
F1$pa3_new <- factor(ifelse(F1$pac %in% 0, "Unknown", ifelse(is.na(F1$pa_new), "Unknown", ifelse(F1$pa_new == 1, "Active", "Inactive"))), levels = c("Active","Inactive","Unknown"))
F1$catype_new <- relevel(factor(ifelse(is.na(F1$ca_new) | F1$ca_new == "", "Unknown", F1$ca_new)), ref = "Breast")
mi <- function(x) ifelse(is.na(x), median(x[F1$inAnalysis == 1], na.rm = TRUE), x)
F1$ydxn_i <- mi(F1$ydx_new); F1$ydxn_m <- as.numeric(is.na(F1$ydx_new))
lcaold <- factor(as.character(F1$lca), levels = c("Low symptom burden","Insomnia-fatigue","Hypersomnia-somatic","High symptom burden"))
## the frame of the submitted version carries the code labels of its classes: Insomnia-fatigue is the class
## published as sleep-fatigue and Hypersomnia-somatic the one published as somatic-depressive
levels(lcaold) <- c("Low", "SleepFatigue", "SomaticDepressive", "High")
F1$lca_old <- lcaold
d1 <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt, nest = TRUE, data = F1)
run <- function(label, expo, rhs) {
  m <- svycoxph(as.formula(paste("Surv(time,event) ~", expo, "+", rhs)), design = subset(d1, inAnalysis == 1))
  x <- tab_t(coef(m), vcov(m), paste0("^", expo)); x$step <- label; x[, c("step","term","HR","lo","hi")]
}
S <- rbind(
  run("0 old specification", "lca_old", C3old),
  run("1 + physical activity corrected", "lca_old", sub("pa3", "pa3_new", C3old)),
  run("2 + cancer type and years since diagnosis recoded", "lca_old", sub("ydx_i\\+ydx_m", "ydxn_i+ydxn_m", sub("catype", "catype_new", sub("pa3", "pa3_new", C3old)))),
  run("3 + weighted, harmonised classes (median imputation kept)", "cls_new", sub("ydx_i\\+ydx_m", "ydxn_i+ydxn_m", sub("catype", "catype_new", sub("pa3", "pa3_new", C3old)))),
  run("2b old classes, cancer type recoded only", "lca_old", sub("catype", "catype_new", C3old)))
print(S, row.names = FALSE, digits = 3)
P <- read.csv("revision/output/rev03_models.csv"); P <- P[P$model == "Model 3", ]
S <- rbind(S, data.frame(step = "4 + multiple imputation (the primary analysis)", term = paste0("cls", P$term), HR = P$HR, lo = P$lo, hi = P$hi))
write.csv(S, "revision/output/rev13_decomposition.csv", row.names = FALSE)
cat("done\n")

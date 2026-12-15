## Table 1 of the revision: survey-weighted baseline characteristics by modally assigned symptom class, full cohort
## (observed values; missing values excluded variable by variable). Also the counts quoted in the text.
##   Rscript code/revision/rev_09_table1.R   -> revision/output/rev09_table1.csv, rev09_counts.csv
source("code/revision/rev_functions.R"); options(survey.lonely.psu = "adjust")
DER <- "data/derived_v2"; OUT <- "revision/output"
G <- read.csv(file.path(DER, "nhanes_cancer_design_frame.csv.gz")); ms <- readRDS(file.path(DER, "rev_measurement.rds"))
M4 <- read.csv("data/derived/nhanes_model4_covariates.csv")
LAB <- c(Low = "Low symptom burden", SleepDisturbance = "Sleep-disturbance", MixedSymptom = "Mixed-symptom", High = "High symptom burden")
G$cls <- factor(LAB[ms$LEVS[ms$W]][match(G$SEQN, ms$SEQN)], LAB)
G <- merge(G, M4[, c("SEQN", "antidep")], by = "SEQN", all.x = TRUE)
E <- function(x) ifelse(is.na(x) | x == "", NA, x)
G$race4 <- factor(ifelse(G$race == "NH White", "Non-Hispanic White", ifelse(G$race == "NH Black", "Non-Hispanic Black",
                  ifelse(G$race %in% c("Mexican American", "Other Hispanic"), "Hispanic", ifelse(is.na(E(G$race)), NA, "Other")))),
                  levels = c("Non-Hispanic White", "Non-Hispanic Black", "Hispanic", "Other"))
G$educ3 <- factor(E(G$educ), levels = c("<High school", "High school", ">High school"), labels = c("Less than high school", "High school", "More than high school"))
G$married2 <- as.numeric(E(G$married) == "Married/partnered"); G$smoke3 <- factor(E(G$smoke), levels = c("Never", "Former", "Current"))
G$active <- ifelse(G$pa_collected == 1, G$pa_active, NA)
G$ctype <- factor(ifelse(is.na(E(G$ca_type)), "Unknown", G$ca_type),
                  levels = c("Breast", "Prostate", "Colorectal", "Melanoma", "Skin, non-melanoma or unknown type", "Gynecologic", "Hematologic", "Lung", "Other", "Unknown"))
G$slqt <- as.numeric(G$slq050b == 1)
des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt, nest = TRUE, data = G); S <- subset(des, inAnalysis == 1)
lv <- levels(G$cls); cols <- c("Overall", lv)
mean_se <- function(v, d = 1) { o <- svymean(as.formula(paste0("~", v)), S, na.rm = TRUE)
  b <- svyby(as.formula(paste0("~", v)), ~cls, S, svymean, na.rm = TRUE)
  c(sprintf(paste0("%.", d, "f (%.", d, "f)"), coef(o), SE(o)), sprintf(paste0("%.", d, "f (%.", d, "f)"), coef(b), SE(b))) }
pct <- function(v) { f <- as.formula(paste0("~", v)); o <- svymean(f, S, na.rm = TRUE); b <- svyby(f, ~cls, S, svymean, na.rm = TRUE)
  c(sprintf("%.1f", 100 * coef(o)), sprintf("%.1f", 100 * coef(b))) }
pcts <- function(v) { f <- as.formula(paste0("~", v)); o <- svymean(f, S, na.rm = TRUE); b <- svyby(f, ~cls, S, svymean, na.rm = TRUE)
  levs <- levels(G[[v]]); m <- rbind(100 * coef(o), as.matrix(100 * coef(b, complete = FALSE) |> matrix(nrow = length(lv), byrow = FALSE)))
  bb <- as.matrix(b[, paste0(v, levs)]) * 100
  out <- t(rbind(100 * coef(o)[paste0(v, levs)], bb)); rownames(out) <- levs; apply(out, c(1, 2), function(x) sprintf("%.1f", x)) }
A <- G[G$inAnalysis == 1, ]
row <- function(label, vals) setNames(data.frame(label, t(vals), check.names = FALSE), c("Characteristic", cols))
n <- c(nrow(A), table(A$cls)); sh <- svymean(~cls, S)
T1 <- rbind(
  row("Participants, n", format(n, big.mark = ",")),
  row("Weighted share, %", c("100.0", sprintf("%.1f", 100 * coef(sh)))),
  row("Age, years, mean (SE)", mean_se("age")),
  row("Female, %", pct("female")))
for (k in c("race4", "educ3", "smoke3")) { p <- pcts(k); hdr <- c(race4 = "Race and ethnicity, %", educ3 = "Education, %", smoke3 = "Smoking status, %")[k]
  T1 <- rbind(T1, row(hdr, rep("", 5)), do.call(rbind, lapply(rownames(p), function(r) row(paste0("  ", r), p[r, ])))) }
T1 <- rbind(T1,
  row("Married or living with a partner, %", pct("married2")),
  row("Income-to-poverty ratio, mean (SE)", mean_se("INDFMPIR", 2)),
  row("Body mass index, kg/m², mean (SE)", mean_se("BMXBMI")),
  row("Physically active (≥ 600 MET-min/week), % (2007–2018)", pct("active")),
  row("Hypertension, %", pct("htn")), row("Diabetes, %", pct("dm")), row("Prior cardiovascular disease, %", pct("cvd")),
  row("Antidepressant use, %", pct("antidep")),
  row("Years since first cancer diagnosis, mean (SE)", mean_se("yrs_dx")),
  row("More than one primary cancer, %", pct("multi_primary")))
p <- pcts("ctype"); T1 <- rbind(T1, row("First-diagnosed cancer type, %", rep("", 5)), do.call(rbind, lapply(rownames(p), function(r) row(paste0("  ", r), p[r, ]))))
T1 <- rbind(T1,
  row("PHQ-9 total score, mean (SE)", mean_se("phq9_score")),
  row("Sleep duration, hours, mean (SE)", mean_se("sleep_h")),
  row("Previously reported sleep trouble, %", pct("slqt")))
py <- c(sum(A$time), tapply(A$time, A$cls, sum)); dth <- c(sum(A$event), tapply(A$event, A$cls, sum))
T1 <- rbind(T1, row("Deaths, n", format(dth, big.mark = ",")), row("Person-years", format(round(py), big.mark = ",")),
            row("Deaths per 1,000 person-years (unweighted)", sprintf("%.1f", 1000 * dth / py)))
print(T1, row.names = FALSE); write.csv(T1, file.path(OUT, "rev09_table1.csv"), row.names = FALSE)
cnt <- data.frame(item = c("participants", "deaths", "person_years", "median_followup", "q1_followup", "q3_followup", "cancer_deaths",
                           "heart_deaths", "other_deaths", "top_coded_age_n", "top_coded_age_pct", "top_coded_deaths", "aged80plus_n",
                           "restricted_n", "restricted_deaths"),
  value = c(nrow(A), sum(A$event), sum(A$time), median(A$time), quantile(A$time, .25), quantile(A$time, .75), sum(A$ev_ca), sum(A$ev_heart),
            sum(A$ev_other), sum(A$age_top), 100 * mean(A$age_top), sum(A$event[A$age_top == 1]), sum(A$age >= 80),
            sum(!(A$only_nms %in% c("True", TRUE))), sum(A$event[!(A$only_nms %in% c("True", TRUE))])))
print(cnt); write.csv(cnt, file.path(OUT, "rev09_counts.csv"), row.names = FALSE)
## survey-weighted Kaplan-Meier curves by modal class (Figure 3) and weighted modal shares with intervals
km <- svykm(Surv(time, event) ~ cls, design = S, se = FALSE)
kmd <- do.call(rbind, lapply(names(km), function(l) data.frame(class = l, time = km[[l]]$time, surv = km[[l]]$surv)))
write.csv(kmd, file.path(OUT, "rev09_km_curves.csv"), row.names = FALSE)
sh <- svymean(~cls, S); ci <- confint(sh, df = DESIGN_DF)
write.csv(data.frame(class = levels(G$cls), pct = 100 * coef(sh), lo = 100 * ci[, 1], hi = 100 * ci[, 2], n = as.numeric(table(A$cls))),
          file.path(OUT, "rev09_modal_shares.csv"), row.names = FALSE)
cat("done\n")

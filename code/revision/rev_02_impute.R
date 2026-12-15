## Multiple imputation of missing covariates (plan section 3)
##   Rscript code/revision/rev_02_impute.R
## Inputs : data/derived_v2/nhanes_cancer_design_frame.csv.gz, data/derived_v2/rev_measurement.rds,
##          data/derived/nhanes_model4_covariates.csv (Model 4 covariates from the raw NHANES modules)
## Outputs: data/derived_v2/rev_imputed.rds (20 completed data sets of the 3,268), revision/output/rev02_*
suppressPackageStartupMessages({library(mice); library(survival)})
DER <- "data/derived_v2"; OUT <- "revision/output"
G <- read.csv(file.path(DER, "nhanes_cancer_design_frame.csv.gz"))
ms <- readRDS(file.path(DER, "rev_measurement.rds"))
A <- G[G$inAnalysis == 1, ]; A <- A[order(A$SEQN), ]; stopifnot(identical(A$SEQN, ms$SEQN))
M4 <- read.csv("data/derived/nhanes_model4_covariates.csv")
cond <- c("hf", "stroke", "emphysema", "bronchitis", "liver", "arthritis", "ckd")
M4$comorb_n <- ifelse(rowSums(!is.na(M4[, cond])) == 0, NA, rowSums(M4[, cond], na.rm = TRUE))
A <- merge(A, M4[, c("SEQN", "comorb_n", "LBXHGB", "LBXSAL", "egfr", "func_lim", "n_rx", "antidep")], by = "SEQN", all.x = TRUE)
A <- A[order(A$SEQN), ]

X <- data.frame(
  SEQN = A$SEQN, age = A$age, female = A$female,
  race4 = factor(ifelse(A$race == "NH White", "NH White", ifelse(A$race == "NH Black", "NH Black",
                 ifelse(A$race %in% c("Mexican American", "Other Hispanic"), "Hispanic", "Other"))),
                 levels = c("NH White", "NH Black", "Hispanic", "Other")),
  educ = factor(A$educ, levels = c(">High school", "High school", "<High school")),
  married = factor(A$married, levels = c("Married/partnered", "Not partnered")),
  smoke = factor(A$smoke, levels = c("Never", "Former", "Current")),
  pir = A$INDFMPIR, bmi = A$BMXBMI, ydx = A$yrs_dx,
  htn = factor(A$htn, levels = 0:1), dm = factor(A$dm, levels = 0:1), cvd = factor(A$cvd, levels = 0:1),
  pa_active = factor(A$pa_active, levels = 0:1), pa_collected = A$pa_collected,
  multi_primary = A$multi_primary,
  catype = factor(ifelse(is.na(A$ca_type) | A$ca_type == "", "Unknown", A$ca_type)),   # read.csv keeps empty strings
  comorb_n = A$comorb_n, hgb = A$LBXHGB, alb = A$LBXSAL, egfr = A$egfr,
  func_lim = factor(A$func_lim, levels = 0:1), n_rx = A$n_rx, antidep = factor(A$antidep, levels = 0:1),
  cls = factor(ms$LEVS[ms$W], levels = ms$LEVS), event = A$event,
  cumhaz = NA, cycle = factor(A$cycle), logw = log(A$wt))
na <- survfit(Surv(A$time, A$event) ~ 1)                 # Nelson-Aalen at each participant's own time
X$cumhaz <- approx(na$time, cumsum(na$n.event / na$n.risk), xout = A$time, method = "constant", rule = 2, f = 0)$yout

miss <- sapply(X, function(v) sum(is.na(v)))
miss["pa_active"] <- sum(is.na(X$pa_active) & X$pa_collected == 1)     # 2005-2006 is not missing but not collected
miss_tab <- data.frame(variable = names(miss), missing = miss, pct = round(100 * miss / nrow(X), 1), row.names = NULL)
miss_tab <- miss_tab[miss_tab$missing > 0, ]
cat("missing values in the cohort of 3,268:\n"); print(miss_tab, row.names = FALSE)
miss3 <- !complete.cases(X[, c("educ", "married", "smoke", "pir", "bmi", "ydx", "htn", "dm", "cvd")]) |
  (X$pa_collected == 1 & is.na(X$pa_active))
miss4 <- miss3 | !complete.cases(X[, c("comorb_n", "hgb", "alb", "egfr", "func_lim", "n_rx", "antidep")])
cat(sprintf("participants with at least one missing Model 3 covariate: %d (%.1f%%); Model 3 or Model 4 covariate: %d (%.1f%%)\n",
            sum(miss3), 100 * mean(miss3), sum(miss4), 100 * mean(miss4)))
write.csv(miss_tab, file.path(OUT, "rev02_missingness.csv"), row.names = FALSE)

meth <- make.method(X)
meth[] <- ""
meth[c("pir", "bmi", "ydx", "comorb_n", "hgb", "alb", "egfr", "n_rx")] <- "pmm"
meth[c("married", "htn", "dm", "cvd", "pa_active", "func_lim", "antidep")] <- "logreg"
meth[c("educ", "smoke")] <- "polyreg"
meth[names(miss)[miss == 0]] <- ""
pred <- make.predictorMatrix(X)
pred[, c("SEQN", "pa_collected")] <- 0
## 2005-2006: physical activity not collected and not imputed (plan 1.1). It is held at 0 there so that it can
## serve as a predictor; the cycle indicators, which are predictors too, absorb the difference.
X$pa_active[X$pa_collected == 0] <- "0"
imp <- mice(X, m = 20, maxit = 20, method = meth, predictorMatrix = pred, seed = 20261212, printFlag = FALSE)
png(file.path(OUT, "rev02_trace.png"), width = 1400, height = 1000, res = 110)
print(plot(imp, c("pir", "bmi", "ydx", "hgb", "alb", "egfr")))
dev.off()
cat("logged events:", if (is.null(imp$loggedEvents)) 0 else nrow(imp$loggedEvents), "\n")
if (!is.null(imp$loggedEvents)) print(table(imp$loggedEvents$out))
done <- lapply(seq_len(imp$m), function(i) { d <- complete(imp, i)
  d$pa3 <- factor(ifelse(d$pa_collected == 0, "Not collected (2005-2006)", ifelse(d$pa_active == 1, "Active", "Inactive")),
                  levels = c("Active", "Inactive", "Not collected (2005-2006)"))
  d })
stopifnot(all(sapply(done, function(d) !anyNA(d[, c("pir", "bmi", "ydx", "educ", "smoke", "married", "htn", "dm",
                                                    "pa3", "comorb_n", "hgb", "alb", "egfr", "func_lim", "n_rx", "antidep")]))))
saveRDS(list(imp = imp, data = done), file.path(DER, "rev_imputed.rds"))
## observed versus imputed values
cmp <- do.call(rbind, lapply(c("pir", "bmi", "ydx", "hgb", "alb", "egfr", "n_rx", "comorb_n"), function(v) {
  im <- unlist(imp$imp[[v]]); data.frame(variable = v, observed_mean = mean(X[[v]], na.rm = TRUE),
                                          imputed_mean = if (length(im)) mean(im) else NA, n_missing = sum(is.na(X[[v]]))) }))
print(cmp, row.names = FALSE); write.csv(cmp, file.path(OUT, "rev02_observed_vs_imputed.csv"), row.names = FALSE)
cat("done\n")

## Symptom configuration versus severity (plan section 6): joint tests of class given the PHQ-9 score (modal
## assignment), discrimination (Harrell's C) with and without class, and the sample size for a future study.
##   OPENBLAS_NUM_THREADS=1 NCORES=2 Rscript code/revision/rev_04_configuration.R
## Outputs: revision/output/rev04_*.csv
source("code/revision/rev_functions.R")
suppressPackageStartupMessages({library(parallel); library(splines)}); options(survey.lonely.psu = "adjust")
DER <- "data/derived_v2"; OUT <- "revision/output"; NCORES <- as.integer(Sys.getenv("NCORES", 2))
G <- read.csv(file.path(DER, "nhanes_cancer_design_frame.csv.gz"))
G <- G[, c("SEQN", "SDMVPSU", "SDMVSTRA", "wt", "inAnalysis", "time", "event", "phq9_score")]
ms <- readRDS(file.path(DER, "rev_measurement.rds")); MI <- readRDS(file.path(DER, "rev_imputed.rds"))$data
A0 <- G[G$inAnalysis == 1, ]; kn <- round(quantile(A0$phq9_score, c(.05, .35, .65, .95)), 6)
cat("PHQ-9 knots:", kn, "\n")
C3 <- "age + female + race4 + educ + married + pir + bmi + smoke + pa3 + htn + dm + cvd + ydx + multi_primary + catype"
C4 <- paste(C3, "+ comorb_n + hgb + alb + egfr + func_lim + n_rx + antidep")
SPL <- sprintf("ns(phq9_score, knots = c(%s), Boundary.knots = c(%s))", paste(kn[2:3], collapse = ", "), paste(kn[c(1, 4)], collapse = ", "))
## note: a natural cubic spline with boundary knots at the 5th and 95th percentiles and interior knots at the
## 35th and 65th is the restricted cubic spline with four knots used before (same function space)
DES <- lapply(MI, function(d) { GG <- merge(G, d[, setdiff(names(d), c("event", "cycle"))], by = "SEQN", all.x = TRUE)
  GG$catype <- relevel(GG$catype, ref = "Breast"); svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt, nest = TRUE, data = GG) })
fitall <- function(rhs) lapply(DES, function(des) svycoxph(as.formula(paste("Surv(time, event) ~", rhs)), design = subset(des, inAnalysis == 1)))

## ---- 6.1 joint tests (modal assignment)
jt <- list(); sc <- list()
for (m in c("C3", "C4")) for (s in c("linear", "spline")) {
  sev <- if (s == "linear") "I(phq9_score / 5)" else SPL
  f <- fitall(paste("cls +", sev, "+", get(m)))
  jt[[length(jt) + 1]] <- cbind(model = sub("C", "Model ", m), severity = s, mi_D1(f, "^cls"))
  if (s == "linear") sc[[length(sc) + 1]] <- cbind(model = sub("C", "Model ", m), mi_combine(f, "^cls|phq9"))
}
jt <- do.call(rbind, jt); sc <- do.call(rbind, sc)
cat("\njoint test of class given the PHQ-9 score (modal assignment):\n"); print(jt, row.names = FALSE, digits = 4)
cat("\nestimates with the linear score:\n"); print(sc[, c("model", "term", "HR", "lo", "hi", "p")], row.names = FALSE, digits = 3)
write.csv(jt, file.path(OUT, "rev04_joint_tests.csv"), row.names = FALSE); write.csv(sc, file.path(OUT, "rev04_with_score.csv"), row.names = FALSE)
## PHQ-9 score alone (per 5 points) under Model 3, for context
s3 <- mi_combine(fitall(paste("I(phq9_score / 5) +", C3)), "phq9")
cat("\nPHQ-9 per 5 points, Model 3 without class:\n"); print(s3, row.names = FALSE, digits = 3)
write.csv(s3, file.path(OUT, "rev04_score_alone.csv"), row.names = FALSE)

## ---- 6.2 discrimination: weighted Harrell's C, class assignment held fixed
il <- which(G$inAnalysis == 1); il <- il[order(G$SEQN[il])]; stopifnot(identical(G$SEQN[il], ms$SEQN))
DAT <- lapply(MI, function(d) { x <- merge(G[il, ], d[, setdiff(names(d), c("event", "cycle"))], by = "SEQN"); x <- x[order(x$SEQN), ]
  x$catype <- relevel(x$catype, ref = "Breast"); x })
cidx <- function(d, w, rhs) {                         # replicate weights of 0 drop out (coxph needs w > 0)
  d <- d[w > 0, ]; w <- w[w > 0]
  f <- coxph(as.formula(paste("Surv(time, event) ~", rhs)), data = d, weights = w, ties = "efron")
  concordance(Surv(d$time, d$event) ~ predict(f, type = "lp"), weights = w, reverse = TRUE)$concordance
}
RHS <- c(base0 = C3, base = paste(SPL, "+", C3), full = paste("cls +", SPL, "+", C3))
cstat <- function(w) sapply(DAT, function(d) sapply(RHS, function(r) cidx(d, w, r)))   # 3 x 20
w0 <- G$wt[il] / mean(G$wt[il]); C0 <- cstat(w0)
est <- c(C_model3 = mean(C0["base0", ]), C_model3_score = mean(C0["base", ]), C_model3_score_class = mean(C0["full", ]),
         dC_class = mean(C0["full", ] - C0["base", ]), dC_score = mean(C0["base", ] - C0["base0", ]))
print(round(est, 4))
des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt, nest = TRUE, data = G)
set.seed(20261217); rd <- as.svrepdesign(des, type = "subbootstrap", replicates = 500)
RW <- weights(rd, "analysis")[il, , drop = FALSE]
t0 <- Sys.time()
bt <- do.call(rbind, mclapply(seq_len(ncol(RW)), function(r) { wr <- RW[, r] / mean(RW[, r]); Cr <- cstat(wr)
  c(dC_class = mean(Cr["full", ] - Cr["base", ]), dC_score = mean(Cr["base", ] - Cr["base0", ])) },
  mc.cores = NCORES, mc.preschedule = FALSE))
cat("bootstrap:", round(as.numeric(Sys.time() - t0, units = "mins"), 1), "min\n")
dc <- data.frame(quantity = c("Adding class to Model 3 + PHQ-9 score", "Adding the PHQ-9 score to Model 3"),
                 C_without = c(est["C_model3_score"], est["C_model3"]), C_with = c(est["C_model3_score_class"], est["C_model3_score"]),
                 dC = c(est["dC_class"], est["dC_score"]),
                 lo = c(quantile(bt[, "dC_class"], .025), quantile(bt[, "dC_score"], .025)),
                 hi = c(quantile(bt[, "dC_class"], .975), quantile(bt[, "dC_score"], .975)), replicates = nrow(bt), row.names = NULL)
print(dc, digits = 4); write.csv(dc, file.path(OUT, "rev04_discrimination.csv"), row.names = FALSE)
rule <- with(dc[1, ], if (hi < 0.010) "did not materially improve discrimination" else
             if (lo > 0 && dC >= 0.010) "improved discrimination" else "small and uncertain change")
cat("wording rule (plan 6.3):", rule, "\n")

## ---- 6.4 sample size for a future study
d1 <- DAT[[1]]; isM <- as.numeric(d1$cls == "MixedSymptom")
p <- weighted.mean(isM, w0)
f_des <- svycoxph(as.formula(paste("Surv(time, event) ~ cls +", C3)), design = subset(DES[[1]], inAnalysis == 1))
f_srs <- coxph(as.formula(paste("Surv(time, event) ~ cls +", C3)), data = d1)
deff <- vcov(f_des)["clsMixedSymptom", "clsMixedSymptom"] / vcov(f_srs)["clsMixedSymptom", "clsMixedSymptom"]
r2 <- summary(lm(as.formula(paste("isM ~", SPL)), data = cbind(d1, isM = isM), weights = w0))$r.squared
ss <- do.call(rbind, lapply(c(1.3, 1.5), function(hr) {
  D0 <- (qnorm(0.975) + qnorm(0.8))^2 / (p * (1 - p) * log(hr)^2)
  data.frame(HR = hr, prevalence = p, design_effect = deff, R2_with_score = r2, VIF = 1 / (1 - r2),
             deaths_needed = ceiling(D0 * deff / (1 - r2)), deaths_available = sum(d1$event),
             multiple = D0 * deff / (1 - r2) / sum(d1$event)) }))
print(ss, digits = 3); write.csv(ss, file.path(OUT, "rev04_sample_size.csv"), row.names = FALSE)
cat("done\n")

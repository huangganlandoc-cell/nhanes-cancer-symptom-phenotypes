## Primary analysis (plan section 4): full cohort, modal assignment, Models 1-4, 20 imputations,
## t-based intervals with design degrees of freedom, Holm adjustment within the primary family (Model 3).
##   Rscript code/revision/rev_03_primary.R
## Outputs: revision/output/rev03_models.csv, rev03_primary_family.csv, rev03_restricted.csv
source("code/revision/rev_functions.R")
options(survey.lonely.psu = "adjust")
DER <- "data/derived_v2"; OUT <- "revision/output"
G <- read.csv(file.path(DER, "nhanes_cancer_design_frame.csv.gz"))
G <- G[, c("SEQN", "SDMVPSU", "SDMVSTRA", "wt", "cycle", "inAnalysis", "time", "event", "ev_ca", "ev_heart",
           "ev_other", "ev_hcv0514", "only_nms", "phq9_score", "age_top")]
G$restricted <- as.integer(G$inAnalysis == 1 & !(G$only_nms %in% c("True", TRUE)))
ms <- readRDS(file.path(DER, "rev_measurement.rds")); MI <- readRDS(file.path(DER, "rev_imputed.rds"))$data

C1 <- "cls"
C2 <- paste(C1, "+ age + female + race4 + educ + married + pir")
C3 <- paste(C2, "+ bmi + smoke + pa3 + htn + dm + cvd + ydx + multi_primary + catype")
C4 <- paste(C3, "+ comorb_n + hgb + alb + egfr + func_lim + n_rx + antidep")

design_i <- function(d) {
  GG <- merge(G, d[, setdiff(names(d), c("event", "cycle"))], by = "SEQN", all.x = TRUE)
  GG$catype <- relevel(GG$catype, ref = "Breast")
  svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt, nest = TRUE, data = GG)
}
DES <- lapply(MI, design_i)
fit_mi <- function(rhs, outcome = "event", domain = "inAnalysis == 1") {
  fits <- lapply(DES, function(des) svycoxph(as.formula(sprintf("Surv(time, %s) ~ %s", outcome, rhs)),
                                             design = subset(des, eval(parse(text = domain)))))
  list(tab = mi_combine(fits, "^cls"), fits = fits)
}

res <- list(); keep <- list()
for (m in c("C1", "C2", "C3", "C4")) {
  r <- fit_mi(get(m)); keep[[m]] <- r$fits
  res[[m]] <- cbind(model = sub("C", "Model ", m), r$tab)
}
tab <- do.call(rbind, res); tab$term <- sub("^cls", "", tab$term)
print(tab[, c("model", "term", "HR", "lo", "hi", "p", "df", "fmi")], row.names = FALSE, digits = 3)
write.csv(tab, file.path(OUT, "rev03_models.csv"), row.names = FALSE)

## primary family: Model 3, three contrasts against low burden, Holm
pf <- tab[tab$model == "Model 3", ]; pf$p_holm <- p.adjust(pf$p, "holm")
cat("\nPrimary family (Model 3, Holm):\n"); print(pf[, c("term", "HR", "lo", "hi", "p", "p_holm")], row.names = FALSE, digits = 3)
write.csv(pf, file.path(OUT, "rev03_primary_family.csv"), row.names = FALSE)

## joint test of the class block in Model 3 and Model 4 (D1, Reiter df)
jt <- rbind(cbind(model = "Model 3", mi_D1(keep$C3, "^cls")), cbind(model = "Model 4", mi_D1(keep$C4, "^cls")))
print(jt, row.names = FALSE); write.csv(jt, file.path(OUT, "rev03_joint_class.csv"), row.names = FALSE)

## the restriction of the submitted version as a sensitivity analysis (plan 4)
rs <- rbind(cbind(model = "Model 3", fit_mi(C3, domain = "restricted == 1")$tab),
            cbind(model = "Model 4", fit_mi(C4, domain = "restricted == 1")$tab))
rs$term <- sub("^cls", "", rs$term)
cat("\nRestricted cohort (2,569):\n"); print(rs[, c("model", "term", "HR", "lo", "hi")], row.names = FALSE, digits = 3)
write.csv(rs, file.path(OUT, "rev03_restricted.csv"), row.names = FALSE)

## numbers for the text
A <- G[G$inAnalysis == 1, ]
cat("\nfull cohort:", nrow(A), "| deaths:", sum(A$event), "| median follow-up (years):", round(median(A$time), 1),
    "| deaths by modal class:", tapply(A$event[order(A$SEQN)], factor(ms$LEVS[ms$W], ms$LEVS), sum), "\n")
cat("done\n")

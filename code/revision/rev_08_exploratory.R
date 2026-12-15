## Other exploratory analyses (plan section 9). Model 3, modal assignment, 20 imputations unless stated.
##   OPENBLAS_NUM_THREADS=1 Rscript code/revision/rev_08_exploratory.R
## Outputs: revision/output/rev08_*.csv
source("code/revision/rev_functions.R")
suppressPackageStartupMessages(library(splines)); options(survey.lonely.psu = "adjust")
DER <- "data/derived_v2"; OUT <- "revision/output"; NIMP <- as.integer(Sys.getenv("NIMP", 20))
G <- read.csv(file.path(DER, "nhanes_cancer_design_frame.csv.gz"))
## keep only design, outcome and subgroup columns: covariates come from the imputed data sets
G <- G[, c("SEQN", "SDMVPSU", "SDMVSTRA", "wt", "cycle", "inAnalysis", "time", "event", "ev_ca", "ev_heart", "ev_other",
           "ev_hcv0514", "only_nms", "phq9_score", "age_top", "slq050b", grep("^has_", names(G), value = TRUE))]
ms <- readRDS(file.path(DER, "rev_measurement.rds")); LEVS <- ms$LEVS
MI <- readRDS(file.path(DER, "rev_imputed.rds"))$data[seq_len(NIMP)]
C2 <- "age + female + race4 + educ + married + pir"
C3 <- "age + female + race4 + educ + married + pir + bmi + smoke + pa3 + htn + dm + cvd + ydx + multi_primary + catype"
G$early <- as.integer(G$cycle %in% c("2005-2006", "2007-2008", "2009-2010", "2011-2012", "2013-2014"))
G$has_skin_any <- G$has_Melanoma %in% c("True", TRUE) | G$has_Skin_other %in% c("True", TRUE)
mkGG <- function(d) { GG <- merge(G, d[, setdiff(names(d), c("event", "cycle"))], by = "SEQN", all.x = TRUE)
  GG$catype <- relevel(GG$catype, ref = "Breast"); GG }
DES <- lapply(MI, function(d) svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt, nest = TRUE, data = mkGG(d)))
## within a domain, drop factor levels that have no members there (an empty level gives an all-zero column and a
## singular information matrix); if the reference level is empty, the most common level becomes the reference
fixdom <- function(des, domain) {
  v <- des$variables; k <- eval(parse(text = domain), v); k[is.na(k)] <- FALSE
  for (x in names(v)) if (is.factor(v[[x]])) {
    y <- as.character(v[[x]]); tb <- table(y[k]); lv <- levels(v[[x]])[levels(v[[x]]) %in% names(tb)[tb > 0]]
    if (!length(lv)) next
    if (lv[1] != levels(v[[x]])[1]) { top <- names(which.max(tb)); lv <- c(top, setdiff(lv, top)) }
    y[!k] <- lv[1]; v[[x]] <- factor(y, levels = lv) }
  des$variables <- v; des }
mfit <- function(rhs, outcome = "event", domain = "inAnalysis == 1", time = "time", des_list = DES)
  lapply(des_list, function(des) svycoxph(as.formula(sprintf("Surv(%s, %s) ~ %s", time, outcome, rhs)),
                                          design = subset(fixdom(des, domain), eval(parse(text = domain)))))
lab <- function(x, ...) { x$term <- sub("^cls", "", x$term); cbind(..., x) }

## ---- 1. cause-specific hazards (Model 3; Model 4 not fitted: plan 9)
cs <- rbind(lab(mi_combine(mfit(paste("cls +", C3), "ev_ca"), "^cls"), outcome = "Cancer"),
            lab(mi_combine(mfit(paste("cls +", C3), "ev_heart"), "^cls"), outcome = "Heart disease"),
            lab(mi_combine(mfit(paste("cls +", C3), "ev_other"), "^cls"), outcome = "All other causes"),
            lab(mi_combine(mfit(paste("cls +", C3), "ev_hcv0514", "inAnalysis == 1 & early == 1"), "^cls"),
                outcome = "Heart disease or cerebrovascular, 2005-2014"))
A <- G[G$inAnalysis == 1, ]; A <- A[order(A$SEQN), ]; A$cls <- factor(LEVS[ms$W], LEVS)
ev_n <- sapply(c("ev_ca", "ev_heart", "ev_other"), function(v) tapply(A[[v]], A$cls, sum))
cs$events_in_class <- NA
print(cs[, c("outcome", "term", "HR", "lo", "hi")], digits = 3, row.names = FALSE); print(ev_n)
write.csv(cs, file.path(OUT, "rev08_cause_specific.csv"), row.names = FALSE)
write.csv(ev_n, file.path(OUT, "rev08_cause_events_by_class.csv"))

## ---- 2. cumulative incidence by class (weighted Aalen-Johansen), JKn intervals
A$status <- factor(ifelse(A$event == 0, "censored", ifelse(A$ev_ca == 1, "cancer", ifelse(A$ev_heart == 1, "heart", "other"))),
                   levels = c("censored", "cancer", "heart", "other"))
aj <- function(wt) { k <- wt > 0; sf <- survfit(Surv(A$time[k], A$status[k]) ~ A$cls[k], weights = wt[k])
  out <- NULL
  for (h in c(5, 10)) { s <- summary(sf, times = h, extend = TRUE)
    ps <- s$pstate; colnames(ps) <- s$states
    out <- rbind(out, data.frame(years = h, class = sub(".*=", "", s$strata), ps[, c("cancer", "heart", "other")])) }
  out }
cif <- aj(A$wt)
desF <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt, nest = TRUE, data = G)
JK <- as.svrepdesign(desF, type = "JKn"); il <- match(A$SEQN, G$SEQN); RW <- weights(JK, "analysis")[il, ]
reps <- lapply(seq_len(ncol(RW)), function(r) aj(RW[, r]))
for (v in c("cancer", "heart", "other")) {
  th <- sapply(reps, function(x) x[[v]]); se <- sqrt(rowSums(sweep((th - cif[[v]])^2, 2, JK$rscales, `*`)) * JK$scale)
  cif[[paste0(v, "_lo")]] <- pmax(cif[[v]] - qt(.975, DESIGN_DF) * se, 0); cif[[paste0(v, "_hi")]] <- cif[[v]] + qt(.975, DESIGN_DF) * se }
print(cif, digits = 3, row.names = FALSE); write.csv(cif, file.path(OUT, "rev08_cumulative_incidence.csv"), row.names = FALSE)
sf <- survfit(Surv(A$time, A$status) ~ A$cls, weights = A$wt)
curves <- do.call(rbind, lapply(seq_along(sf$strata), function(k) { s <- sf[k, ]
  data.frame(class = sub(".*=", "", names(sf$strata)[k]), time = s$time, s$pstate[, match(c("cancer", "heart", "other"), s$states)]) }))
names(curves)[3:5] <- c("cancer", "heart", "other"); write.csv(curves, file.path(OUT, "rev08_cif_curves.csv"), row.names = FALSE)

## ---- 3. selection: inverse probability of inclusion among the 3,779 eligible survivors
E <- read.csv(file.path(DER, "eligible_survivors.csv.gz"))
cat("\nproxy status of the excluded:", table(factor(E$MIAPROXY[E$included == 0], c(1, 2)), useNA = "always"), "(1 proxy, 2 not, NA not recorded)\n")
E$race4 <- factor(c("Hispanic", "Hispanic", "NH White", "NH Black", "Other")[E$RIDRETH1])
E$educ3 <- factor(ifelse(E$DMDEDUC2 %in% 1:2, "lt_hs", ifelse(E$DMDEDUC2 == 3, "hs", ifelse(E$DMDEDUC2 %in% 4:5, "gt_hs", "missing"))))
E$pir_m <- as.integer(is.na(E$INDFMPIR)); E$pir_i <- ifelse(is.na(E$INDFMPIR), median(E$INDFMPIR, na.rm = TRUE), E$INDFMPIR)
E$bmi_m <- as.integer(is.na(E$BMXBMI)); E$bmi_i <- ifelse(is.na(E$BMXBMI), median(E$BMXBMI, na.rm = TRUE), E$BMXBMI)
E$htn3 <- factor(ifelse(E$BPQ020 == 1, "yes", ifelse(E$BPQ020 == 2, "no", "missing")))
E$dm3 <- factor(ifelse(E$DIQ010 == 1, "yes", ifelse(E$DIQ010 %in% 2:3, "no", "missing")))
E$ctype <- factor(ifelse(is.na(E$ca_type) | E$ca_type == "", "Unknown", E$ca_type)); E$female <- as.integer(E$RIAGENDR == 2)
E$cyc <- factor(E$cycle); E$logt <- log(E$time)
GE <- merge(G[, c("SEQN", "SDMVPSU", "SDMVSTRA", "wt")], E[, c("SEQN", "included", "RIDAGEYR", "female", "race4", "educ3", "pir_i", "pir_m",
            "bmi_i", "bmi_m", "htn3", "dm3", "cvd", "ctype", "cyc", "event", "logt")], by = "SEQN", all.x = TRUE)
GE$elig <- !is.na(GE$included)
dE <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt, nest = TRUE, data = GE)
sel <- svyglm(included ~ RIDAGEYR + female + race4 + educ3 + pir_i + pir_m + bmi_i + bmi_m + htn3 + dm3 + cvd + ctype + cyc + event + logt,
              design = subset(dE, elig), family = quasibinomial())
E$p_incl <- as.numeric(predict(sel, newdata = E, type = "response", se.fit = FALSE))
cat("estimated inclusion probability among the included: range", round(range(E$p_incl[E$included == 1]), 3), "\n")
ipw <- E$p_incl[match(G$SEQN, E$SEQN)]
DESw <- lapply(MI, function(d) { GG <- mkGG(d); GG$wt_ipw <- ifelse(is.na(ipw), GG$wt, GG$wt / ipw)
  svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_ipw, nest = TRUE, data = GG) })
ip <- lab(mi_combine(mfit(paste("cls +", C3), des_list = DESw), "^cls"), analysis = "Inverse probability of inclusion weighting")

## ---- 4. age: natural spline (4 df) and top-code indicator
C3age <- sub("^age \\+", "ns(age, df = 4) + age_top +", C3)
ag <- lab(mi_combine(mfit(paste("cls +", C3age)), "^cls"), analysis = "Age as natural spline with top-code indicator")
## ---- 5. survey cycle: physical activity active vs not (2005-2006 as not active) with cycle indicators
DESc <- lapply(MI, function(d) { GG <- mkGG(d); GG$pa_bin <- as.integer(GG$pa3 %in% "Active"); GG$cyc <- factor(GG$cycle)
  svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt, nest = TRUE, data = GG) })
cyf <- mfit(paste("cls +", sub("pa3", "pa_bin", C3), "+ cyc"), des_list = DESc)
cy <- lab(mi_combine(cyf, "^cls"), analysis = "Cycle indicators, physical activity active vs not")
cyc_hr <- mi_combine(cyf, "^cyc"); print(cyc_hr[, c("term", "HR", "lo", "hi")], digits = 3)
write.csv(cyc_hr, file.path(OUT, "rev08_cycle_coefficients.csv"), row.names = FALSE)
## ---- 6. period: class x period interaction
pf <- mfit(paste("cls * early +", C3))
per_test <- mi_D1(pf, "^cls.*:early"); cat("\nclass x period interaction:\n"); print(per_test)
pe <- rbind(lab(mi_combine(mfit(paste("cls +", C3), domain = "inAnalysis == 1 & early == 1"), "^cls"), analysis = "Cycles 2005-2014 only"),
            lab(mi_combine(mfit(paste("cls +", C3), domain = "inAnalysis == 1 & early == 0"), "^cls"), analysis = "Cycles 2015-2018 only"))
## ---- 7. stepped landmark exclusion
lm <- do.call(rbind, lapply(c(1, 2, 3, 5), function(L) lab(mi_combine(mfit(paste("cls +", C3), domain = sprintf("inAnalysis == 1 & time > %d", L)), "^cls"),
                                                       analysis = sprintf("Landmark: follow-up > %d years", L))))
sens <- rbind(ip, ag, cy, pe, lm)
print(sens[, c("analysis", "term", "HR", "lo", "hi")], digits = 3, row.names = FALSE)
write.csv(sens, file.path(OUT, "rev08_sensitivity.csv"), row.names = FALSE)
write.csv(cbind(test = "class x period (2005-2014 vs 2015-2018)", per_test), file.path(OUT, "rev08_period_test.csv"), row.names = FALSE)

## ---- 8. prespecified subgroups (Model 2, as specified originally; sex omitted where it is constant)
SG <- list(`Breast cancer` = "has_Breast %in% c('True', TRUE)", `Prostate cancer` = "has_Prostate %in% c('True', TRUE)",
           `Colorectal cancer` = "has_Colorectal %in% c('True', TRUE)", Melanoma = "has_Melanoma %in% c('True', TRUE)",
           `Gynecologic cancer` = "has_Gynecologic %in% c('True', TRUE)", Female = "female == 1", Male = "female == 0",
           `Age < 65 years` = "age < 65", `Age >= 65 years` = "age >= 65", `< 5 years since diagnosis` = "ydx < 5",
           `>= 5 years since diagnosis` = "ydx >= 5")
sexfree <- c("Prostate cancer", "Gynecologic cancer", "Female", "Male")
sg <- do.call(rbind, lapply(names(SG), function(nm) {
  dom <- paste("inAnalysis == 1 &", SG[[nm]]); cv <- if (nm %in% sexfree) sub("female \\+ ", "", C2) else C2
  fits <- mfit(paste("cls +", cv), domain = dom)
  k <- with(DES[[1]]$variables, eval(parse(text = dom))); k[is.na(k)] <- FALSE
  lab(mi_combine(fits, "^cls"), subgroup = nm, covariates = if (nm %in% sexfree) "Model 2, sex omitted" else "Model 2",
      n = sum(k), deaths = sum(DES[[1]]$variables$event[k])) }))
print(sg[, c("subgroup", "n", "deaths", "term", "HR", "lo", "hi")], digits = 3, row.names = FALSE)
write.csv(sg, file.path(OUT, "rev08_subgroups.csv"), row.names = FALSE)

## ---- 9. proportional hazards: class x follow-up period (< 5, >= 5 years), split data
## one indicator per non-reference class for the later period; cls:late would add a column for the reference class
## whose sum with the others is constant within every risk set and so not estimable
LV <- paste0("late_", LEVS[-1])
phf <- lapply(MI, function(d) { GG <- mkGG(d); an <- GG[GG$inAnalysis == 1, ]
  sp <- survSplit(Surv(time, event) ~ ., data = an, cut = 5, episode = "per", start = "tstart")
  for (k in LEVS[-1]) sp[[paste0("late_", k)]] <- as.integer(sp$cls == k & sp$per == 2)
  rest <- GG[GG$inAnalysis != 1, ]; rest$tstart <- NA; rest$per <- NA; for (v in LV) rest[[v]] <- NA
  GG2 <- rbind(rest, sp[, names(rest)])
  des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt, nest = TRUE, data = GG2)
  svycoxph(as.formula(paste("Surv(tstart, time, event) ~ cls +", paste(LV, collapse = " + "), "+", C3)),
           design = subset(des, inAnalysis == 1)) })
ph <- mi_D1(phf, "^late_"); cat("\nproportional hazards, class x period after 5 years:\n"); print(ph)
write.csv(ph, file.path(OUT, "rev08_ph_test.csv"), row.names = FALSE)
write.csv(mi_combine(phf, "^cls|^late_"), file.path(OUT, "rev08_ph_coefficients.csv"), row.names = FALSE)

## ---- 10. E-values for the primary estimates (common-outcome approximation)
pf3 <- read.csv(file.path(OUT, "rev03_primary_family.csv"))
ev <- function(hr) { rr <- (1 - 0.5^sqrt(hr)) / (1 - 0.5^sqrt(1 / hr)); rr <- ifelse(rr < 1, 1 / rr, rr); rr + sqrt(rr * (rr - 1)) }
pf3$E_point <- ev(pf3$HR); pf3$E_ci <- ifelse(pf3$lo <= 1 & pf3$hi >= 1, 1, ev(ifelse(pf3$HR > 1, pf3$lo, pf3$hi)))
print(pf3[, c("term", "HR", "lo", "hi", "E_point", "E_ci")], digits = 3); write.csv(pf3, file.path(OUT, "rev08_evalues.csv"), row.names = FALSE)

## ---- 11. the cross-classification of this survey published by Lan and colleagues (ref. 26 of the submitted version):
## PHQ-9 category x SLQ050
DESx <- lapply(MI, function(d) { GG <- mkGG(d)
  GG$x26 <- interaction(cut(GG$phq9_score, c(-1, 4, 9, 27), labels = c("0-4", "5-9", "10+")), ifelse(GG$slq050b == 1, "trouble", "none"), drop = TRUE)
  GG$x26 <- relevel(GG$x26, ref = "0-4.none"); svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt, nest = TRUE, data = GG) })
xf <- mfit(paste("x26 +", C3), des_list = DESx); xb <- mfit(paste("x26 + cls +", C3), des_list = DESx)
x26 <- rbind(cbind(block = "cross-classification alone", mi_D1(xf, "^x26")), cbind(block = "cross-classification given class", mi_D1(xb, "^x26")),
             cbind(block = "class given cross-classification", mi_D1(xb, "^cls")))
print(x26); write.csv(x26, file.path(OUT, "rev08_vs_ref26.csv"), row.names = FALSE)
write.csv(mi_combine(xf, "^x26"), file.path(OUT, "rev08_ref26_cells.csv"), row.names = FALSE)
cat("done\n")

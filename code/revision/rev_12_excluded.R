## Survivors excluded for incomplete symptom data (511) against those included (3,268), among the 3,779 eligible.
## Survey-weighted means and percentages (domain estimation on the full design), unweighted counts, deaths and rates,
## and the proxy status of the examination interview counted over all 511 (recorded proxy, recorded no proxy, not
## recorded). Raw survey variables are used for both groups so that the definitions are identical.
##   Rscript code/revision/rev_12_excluded.R
## Output: revision/output/rev12_excluded_vs_included.csv
source("code/revision/rev_functions.R"); options(survey.lonely.psu = "adjust")
DER <- "data/derived_v2"; OUT <- "revision/output"
G <- read.csv(file.path(DER, "nhanes_cancer_design_frame.csv.gz"))[, c("SEQN", "SDMVPSU", "SDMVSTRA", "wt")]
E <- read.csv(file.path(DER, "eligible_survivors.csv.gz"))
E <- E[, setdiff(names(E), c("SDMVPSU", "SDMVSTRA", "wt"))]
E$grp <- ifelse(E$included == 1, "Included", "Excluded")
E$age <- E$RIDAGEYR; E$female <- 100 * (E$RIAGENDR == 2); E$nhw <- 100 * (E$RIDRETH1 == 3)
E$lths <- ifelse(E$DMDEDUC2 %in% 1:5, 100 * (E$DMDEDUC2 %in% 1:2), NA)
E$htn <- ifelse(E$BPQ020 %in% 1:2, 100 * (E$BPQ020 == 1), NA); E$dm <- ifelse(E$DIQ010 %in% 1:3, 100 * (E$DIQ010 == 1), NA)
E$cvd100 <- 100 * E$cvd; E$ydx <- ifelse(is.na(E$age_dx), NA, pmax(E$RIDAGEYR - E$age_dx, 0))
E$skin_only <- 100 * (E$only_nms %in% c("True", TRUE)); E$died <- 100 * E$event
GG <- merge(G, E, by = "SEQN", all.x = TRUE); GG$elig <- !is.na(GG$grp)
des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt, nest = TRUE, data = GG)
V <- c(`Age, years, mean (SE)` = "age", `Female, %` = "female", `Non-Hispanic White, %` = "nhw",
       `Less than high school education, %` = "lths", `Income-to-poverty ratio, mean (SE)` = "INDFMPIR",
       `Body mass index, kg/m², mean (SE)` = "BMXBMI", `Self-reported hypertension, %` = "htn",
       `Self-reported diabetes, %` = "dm", `Prior cardiovascular disease, %` = "cvd100",
       `Years since first cancer diagnosis, mean (SE)` = "ydx",
       `Non-melanoma or unspecified skin cancer only, %` = "skin_only", `Died during follow-up, weighted %` = "died")
fmt <- function(m, se, pct, d = 1) if (pct) sprintf("%.1f", m) else sprintf(paste0("%.", d, "f (%.", d, "f)"), m, se)
rows <- lapply(names(V), function(lbl) {
  v <- V[[lbl]]; r <- svyby(as.formula(paste0("~", v)), ~grp, subset(des, elig), svymean, na.rm = TRUE)
  pct <- grepl("%$", lbl)
  d <- if (v == "INDFMPIR") 2 else 1
  data.frame(Characteristic = lbl, Included = fmt(r[r$grp == "Included", v], SE(r)[r$grp == "Included"], pct, d),
             Excluded = fmt(r[r$grp == "Excluded", v], SE(r)[r$grp == "Excluded"], pct, d)) })
cnt <- function(k) sum(k, na.rm = TRUE)
inc <- E$included == 1; exc <- !inc
rate <- function(k) sprintf("%.1f", 1000 * sum(E$event[k]) / sum(E$time[k]))
px <- function(code) { n <- if (is.na(code)) cnt(exc & is.na(E$MIAPROXY)) else cnt(exc & E$MIAPROXY %in% code)
  sprintf("%d (%.1f%%)", n, 100 * n / sum(exc)) }
tab <- rbind(
  data.frame(Characteristic = "Participants, n", Included = format(sum(inc), big.mark = ","), Excluded = format(sum(exc), big.mark = ",")),
  do.call(rbind, rows),
  data.frame(Characteristic = c("Deaths, n", "Deaths per 1,000 person-years (unweighted)",
                                "Examination interview: proxy recorded, n (%)", "Examination interview: no proxy recorded, n (%)",
                                "Examination interview: proxy status not recorded, n (%)",
                                "Reason for exclusion: all nine PHQ-9 items missing", "Reason for exclusion: one to eight PHQ-9 items missing",
                                "Reason for exclusion: PHQ-9 complete, sleep duration or previously reported sleep trouble missing"),
             Included = c(format(sum(E$event[inc])), rate(inc), "", "", "", "", "", ""),
             Excluded = c(format(sum(E$event[exc])), rate(exc), px(1), px(2), px(NA),
                          cnt(exc & E$n_phq_missing == 9), cnt(exc & E$n_phq_missing %in% 1:8),
                          cnt(exc & E$n_phq_missing == 0))))
print(tab, row.names = FALSE)
write.csv(tab, file.path(OUT, "rev12_excluded_vs_included.csv"), row.names = FALSE)
cat("done\n")

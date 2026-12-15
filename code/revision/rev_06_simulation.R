## Simulation study of the corrected estimator (plan section 7; ADEMP, Morris, White and Crowther 2019)
##   OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NCORES=15 Rscript code/revision/rev_06_simulation.R run
##   Rscript code/revision/rev_06_simulation.R summarise
## Each data set is saved as data/derived_v2/rev06/<scenario>_<nnnn>.rds, so an interrupted run resumes.
source("code/revision/rev_functions.R")
suppressPackageStartupMessages(library(parallel)); options(survey.lonely.psu = "adjust")
DER <- "data/derived_v2"; OUT <- "revision/output"; SDIR <- file.path(DER, "rev06"); dir.create(SDIR, showWarnings = FALSE)
stage <- commandArgs(TRUE)[1]; NCORES <- as.integer(Sys.getenv("NCORES", 15))
NSIM <- 500; NVAR <- as.integer(Sys.getenv("NVAR", 200)); NBOOT <- 200
SEEDS <- c(S1 = 20261214, S2 = 20261215, S3 = 20261216)
TRUTH <- list(S1 = c(SleepDisturbance = 1.0, MixedSymptom = 2.0, High = 1.6), S2 = c(SleepDisturbance = 1, MixedSymptom = 1, High = 1),
              S3 = c(SleepDisturbance = 1.0, MixedSymptom = 2.0, High = 1.6))
KSHAPE <- 1.2

ms <- readRDS(file.path(DER, "rev_measurement.rds")); LEVS <- ms$LEVS
MI <- readRDS(file.path(DER, "rev_imputed.rds"))$data; fit3 <- readRDS(file.path(DER, "rev05", "fits.rds"))$M3[[1]]
G <- read.csv(file.path(DER, "nhanes_cancer_design_frame.csv.gz"))
il <- which(G$inAnalysis == 1); il <- il[order(G$SEQN[il])]; stopifnot(identical(G$SEQN[il], ms$SEQN))
d0 <- merge(G[il, c("SEQN", "time", "event", "wt", "cycle")], MI[[1]][, setdiff(names(MI[[1]]), c("event", "cycle"))], by = "SEQN")
d0 <- membership_frame(d0[order(d0$SEQN), ]); d0$W <- ms$W; n <- nrow(d0)
C3 <- "age + female + race4 + educ + married + pir + bmi + smoke + pa3 + htn + dm + cvd + ydx + multi_primary + catype"
M3 <- "age_z + female + race4_m + educ_m + married_m + pir_z + bmi_z + smoke_m + pa3_m + htn + dm + cvd + ydx_z + multi_primary + catype_m"
sw <- d0$wt / mean(d0$wt)

## ---- truth: membership model, item-response probabilities, covariate effects
ex <- d0[rep(seq_len(n), each = 4), ]; ex$cls <- factor(rep(LEVS, n), LEVS)
mn_true <- nnet::multinom(as.formula(paste("cls ~", M3)), data = ex, weights = as.vector(t(fit3$post)) * rep(sw, each = 4),
                          Wts = fit3$wts, maxit = 0, trace = FALSE, decay = 0.01)
PZ <- predict(mn_true, newdata = d0, type = "probs")[, LEVS]
lp_class <- function(b) sapply(LEVS, function(l) { dd <- d0; dd$cls <- factor(l, LEVS)
  MM <- model.matrix(as.formula(paste("~ cls +", C3)), dd)[, -1, drop = FALSE]; drop(MM[, names(b)] %*% b) })
cmed <- tapply(d0$time[d0$event == 0], d0$cycle[d0$event == 0], median)
CENS <- ifelse(d0$event == 0, d0$time, cmed[as.character(d0$cycle)])
scen_par <- lapply(names(TRUTH), function(s) {
  b <- fit3$beta; b[paste0("cls", names(TRUTH[[s]]))] <- log(TRUTH[[s]]); ETA <- lp_class(b)
  ed <- function(ll) sum(PZ * (1 - exp(-exp(ll) * CENS^KSHAPE * exp(ETA)))) - sum(d0$event)
  list(beta = b, ETA = ETA, lam = exp(uniroot(ed, c(-30, 5))$root)) })
names(scen_par) <- names(TRUTH)
dif <- (d0$cvd == "1" | d0$dm == "1")
cat("DIF group (prior CVD or diabetes):", sum(dif), "| lambdas:", sapply(scen_par, `[[`, "lam"), "\n")

## ---- design and replicate weights (fixed across data sets)
GG <- merge(G[, c("SEQN", "SDMVPSU", "SDMVSTRA", "wt", "inAnalysis")], d0[, c("SEQN", all.vars(as.formula(paste("~", C3))))], by = "SEQN", all.x = TRUE)
GG <- GG[order(GG$SEQN), ]; ia <- match(d0$SEQN, GG$SEQN)
DES <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt, nest = TRUE, data = GG)
JK <- as.svrepdesign(DES, type = "JKn"); set.seed(20261218); BT <- as.svrepdesign(DES, type = "subbootstrap", replicates = NBOOT)
RWJ <- weights(JK, "analysis")[ia, ]; RWB <- weights(BT, "analysis")[ia, ]

## ---- one data set
gen <- function(s, r) {
  set.seed(SEEDS[[s]] + r); p <- scen_par[[s]]
  X <- vapply(seq_len(n), function(i) sample.int(4, 1, prob = PZ[i, ]), 1L)
  Y <- sapply(seq_along(ms$fit$probs), function(j) { pr <- ms$fit$probs[[j]][X, , drop = FALSE]
    if (s == "S3" && names(ms$fit$probs)[j] %in% c("phq4", "phq5")) { py <- pr[, 2]; py[dif] <- 2 * py[dif] / (1 + py[dif]); pr <- cbind(1 - py, py) }
    1L + rowSums(runif(n) > t(apply(pr, 1, cumsum))) })
  Y <- pmin(Y, matrix(ms$R, n, length(ms$R), byrow = TRUE)); colnames(Y) <- names(ms$fit$probs)
  eta <- p$ETA[cbind(seq_len(n), X)]
  Tt <- (-log(runif(n)) / (p$lam * exp(eta)))^(1 / KSHAPE)
  list(X = X, Y = Y, time = pmin(Tt, CENS), event = as.integer(Tt <= CENS))
}
fit_lca <- function(Y, w, start) { f <- wlca_em(Y, w, start$probs, start$P); mc <- match_classes(ms$fit$probs, f$probs); permute_fit(f, mc$perm) }
one <- function(s, r, with_var) {
  fn <- file.path(SDIR, sprintf("%s_%04d.rds", s, r)); if (file.exists(fn)) return(invisible(NULL))
  t0 <- Sys.time(); g <- gen(s, r)
  f <- fit_lca(g$Y, sw, ms$fit); W <- apply(f$post, 1, which.max); D <- error_matrix_w(f$post, W, sw)
  dd <- d0; dd$time <- g$time; dd$event <- g$event; dd$W <- W
  ## modal assignment, design-based (Taylor), t109 interval
  des <- DES; des$variables$time <- NA; des$variables$event <- NA; des$variables$cls <- NA
  des$variables$time[ia] <- g$time; des$variables$event[ia] <- g$event; des$variables$cls <- factor(LEVS[W], LEVS)[match(seq_len(nrow(GG)), ia)]
  mm <- svycoxph(as.formula(paste("Surv(time, event) ~ cls +", C3)), design = subset(des, inAnalysis == 1))
  modal <- tab_t(coef(mm), vcov(mm), "^cls")
  e <- ml3step2(dd, C3, M3, D, sw, LEVS)
  res <- list(s = s, r = r, modal = modal, corr = e$coef, conv = e$converged, iter = e$iter, max_mn = e$max_abs_mn,
              lca_maxdiff = max(sapply(names(f$probs), function(j) max(abs(f$probs[[j]] - ms$fit$probs[[j]])))),
              agree = mean(W == g$X), events = sum(g$event))
  if (with_var) {
    rep_fit <- function(wr) { wn <- wr / mean(wr); fr <- fit_lca(g$Y, wn, f); Wr <- apply(fr$post, 1, which.max)
      dr <- dd; dr$W <- Wr
      er <- tryCatch(ml3step2(dr, C3, M3, error_matrix_w(fr$post, Wr, wn), wn, LEVS, start = list(beta = e$beta, wts = e$wts), init_post = e$post),
                     error = function(err) NULL)
      if (is.null(er)) rep(NA, 3) else er$coef }
    res$jk <- t(apply(RWJ, 2, rep_fit)); res$bt <- t(apply(RWB, 2, rep_fit))
  }
  res$secs <- as.numeric(Sys.time() - t0, units = "secs")
  saveRDS(res, fn); invisible(NULL)
}

if (stage == "run") {
  tasks <- rbind(expand.grid(r = seq_len(NVAR), s = c("S1", "S2"), with_var = TRUE, stringsAsFactors = FALSE),
                 expand.grid(r = (NVAR + 1):NSIM, s = c("S1", "S2"), with_var = FALSE, stringsAsFactors = FALSE),
                 expand.grid(r = seq_len(NSIM), s = "S3", with_var = FALSE, stringsAsFactors = FALSE))
  tasks <- tasks[order(!tasks$with_var, tasks$r), ]           # heavy data sets first
  cat(nrow(tasks), "data sets;", sum(tasks$with_var), "with replicate variances\n")
  t0 <- Sys.time()
  out <- mclapply(seq_len(nrow(tasks)), function(k) tryCatch(one(tasks$s[k], tasks$r[k], tasks$with_var[k]),
                  error = function(e) { cat("ERROR", tasks$s[k], tasks$r[k], conditionMessage(e), "\n"); NULL }),
                  mc.cores = NCORES, mc.preschedule = FALSE)
  cat("finished in", round(as.numeric(Sys.time() - t0, units = "hours"), 2), "hours\n")
}

if (stage == "summarise") {
  jks <- JK$scale; jkr <- JK$rscales; bts <- BT$scale
  files <- list.files(SDIR, full.names = TRUE); L <- lapply(files, readRDS)
  rows <- list()
  for (x in L) for (k in 1:3) {
    th <- log(TRUTH[[x$s]][k]); nm <- paste0("cls", LEVS[k + 1])
    r <- data.frame(s = x$s, r = x$r, term = LEVS[k + 1], truth = th, modal = x$modal$logHR[k], modal_se = x$modal$se[k],
                    corr = x$corr[nm], conv = x$conv, max_mn = x$max_mn, agree = x$agree, row.names = NULL)
    if (!is.null(x$jk)) {
      jj <- x$jk[, k]; ok <- !is.na(jj); bb <- x$bt[, k]; okb <- !is.na(bb)
      r$se_jk <- sqrt(jks * sum(jkr[ok] * (jj[ok] - x$corr[nm])^2))
      r$se_bt <- sqrt(bts * sum((bb[okb] - x$corr[nm])^2))
      r$pct_lo <- quantile(bb[okb], .025); r$pct_hi <- quantile(bb[okb], .975)
      r$rep_failed <- sum(!ok) + sum(!okb)
    }
    rows[[length(rows) + 1]] <- r
  }
  Rr <- do.call(rbind, lapply(rows, function(r) { for (v in c("se_jk", "se_bt", "pct_lo", "pct_hi", "rep_failed")) if (is.null(r[[v]])) r[[v]] <- NA; r }))
  saveRDS(Rr, file.path(SDIR, "..", "rev06_all.rds"))
  q <- qt(0.975, DESIGN_DF)
  perf <- function(est, se, lo, hi, th) { ok <- !is.na(est); est <- est[ok]; nsim <- length(est)
    es <- sd(est); cov <- if (!is.null(lo)) mean(lo[ok] <= th[ok] & th[ok] <= hi[ok]) else NA
    data.frame(n = nsim, bias = mean(est - th[ok]), bias_mcse = es / sqrt(nsim), empSE = es, empSE_mcse = es / sqrt(2 * (nsim - 1)),
               modSE = if (is.null(se)) NA else sqrt(mean(se[ok]^2)),
               relerr_pct = if (is.null(se)) NA else 100 * (sqrt(mean(se[ok]^2)) / es - 1),
               coverage = cov, coverage_mcse = if (is.na(cov)) NA else sqrt(cov * (1 - cov) / nsim)) }
  P <- list()
  for (s in unique(Rr$s)) for (k in LEVS[-1]) {
    d <- Rr[Rr$s == s & Rr$term == k, ]; v <- d[!is.na(d$se_jk), ]
    P[[length(P) + 1]] <- rbind(
      cbind(s, term = k, method = "modal, Taylor-t", perf(d$modal, d$modal_se, d$modal - q * d$modal_se, d$modal + q * d$modal_se, d$truth)),
      cbind(s, term = k, method = "corrected, point (all data sets)", perf(d$corr, NULL, NULL, NULL, d$truth)),
      if (nrow(v)) rbind(
        cbind(s, term = k, method = "corrected, JKn-t", perf(v$corr, v$se_jk, v$corr - q * v$se_jk, v$corr + q * v$se_jk, v$truth)),
        cbind(s, term = k, method = "corrected, bootstrap-t", perf(v$corr, v$se_bt, v$corr - q * v$se_bt, v$corr + q * v$se_bt, v$truth)),
        cbind(s, term = k, method = "corrected, bootstrap percentile", perf(v$corr, NULL, v$pct_lo, v$pct_hi, v$truth)))) }
  P <- do.call(rbind, P); print(P, digits = 3, row.names = FALSE)
  write.csv(P, file.path(OUT, "rev06_performance.csv"), row.names = FALSE)
  diag <- aggregate(cbind(conv, max_mn, agree) ~ s, data = Rr[Rr$term == "MixedSymptom", ], FUN = mean)
  print(diag); write.csv(diag, file.path(OUT, "rev06_diagnostics.csv"), row.names = FALSE)
  ## decision rule (plan 7), mixed-symptom estimand
  m <- P[P$term == "MixedSymptom" & P$s %in% c("S1", "S2") & grepl("JKn|bootstrap", P$method), c("s", "method", "coverage")]
  w <- reshape(m, idvar = "method", timevar = "s", direction = "wide"); w$dist <- abs(w$coverage.S1 - .95) + abs(w$coverage.S2 - .95)
  print(w); jk_ok <- with(w[w$method == "corrected, JKn-t", ], coverage.S1 >= .93 & coverage.S1 <= .97 & coverage.S2 >= .93 & coverage.S2 <= .97)
  choice <- if (isTRUE(jk_ok)) "corrected, JKn-t" else w$method[which.min(w$dist)]
  none90 <- all(w$coverage.S1 < .90 | w$coverage.S2 < .90)
  cat("interval method chosen:", choice, if (none90) "(no method reached 90%: corrected intervals not validated)" else "", "\n")
  writeLines(c(choice, if (none90) "not validated" else "validated"), file.path(OUT, "rev06_choice.txt"))
}

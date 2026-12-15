## Sensitivity grid (plan section 8): cohort (3) x measurement (6) x covariates (2) x assignment (2) = 72 cells,
## first 5 imputations. Stage "point": measurement variants, modal cells (Taylor) and corrected point estimates.
## Stage "var": replicate variances of the corrected cells with the method chosen by the simulation (plan 7).
##   OPENBLAS_NUM_THREADS=1 NCORES=15 Rscript code/revision/rev_07_grid.R point|var|table
source("code/revision/rev_functions.R")
suppressPackageStartupMessages(library(parallel)); options(survey.lonely.psu = "adjust")
DER <- "data/derived_v2"; OUT <- "revision/output"; GD <- file.path(DER, "rev07"); dir.create(GD, showWarnings = FALSE)
stage <- commandArgs(TRUE)[1]; NCORES <- as.integer(Sys.getenv("NCORES", 15)); NIMP <- 5
ms <- readRDS(file.path(DER, "rev_measurement.rds")); LEVS <- ms$LEVS
MI <- readRDS(file.path(DER, "rev_imputed.rds"))$data[seq_len(NIMP)]
G <- read.csv(file.path(DER, "nhanes_cancer_design_frame.csv.gz"))
il <- which(G$inAnalysis == 1); il <- il[order(G$SEQN[il])]; stopifnot(identical(G$SEQN[il], ms$SEQN))
A <- G[il, ]; w <- A$wt / mean(A$wt)
COH <- list(full = rep(TRUE, nrow(A)), restricted = !(A$only_nms %in% c("True", TRUE)),
            cycles_2005_2014 = A$cycle %in% c("2005-2006", "2007-2008", "2009-2010", "2011-2012", "2013-2014"))
ITEMS <- c(paste0("phq", 1:9), "sleep", "slq050")
mkY <- function(thr = "phqi", sleep = "sleepcat_h", drop = NULL) {
  Y <- cbind(as.matrix(A[, paste0(thr, 1:9)]), A[[sleep]], A$slq050b); colnames(Y) <- ITEMS; Y[, setdiff(ITEMS, drop), drop = FALSE] }
MEAS <- list(primary = list(Y = mkY(), w = w), unweighted = list(Y = mkY(), w = rep(1, nrow(A))),
             original_sleep = list(Y = mkY(sleep = "sleepcat"), w = w), no_sleep_duration = list(Y = mkY(drop = "sleep"), w = w),
             no_slq050 = list(Y = mkY(drop = "slq050"), w = w), threshold_1 = list(Y = mkY(thr = "phqlo"), w = w))
C3 <- "age + female + race4 + educ + married + pir + bmi + smoke + pa3 + htn + dm + cvd + ydx + multi_primary + catype"
C4 <- paste(C3, "+ comorb_n + hgb + alb + egfr + func_lim + n_rx + antidep")
M3 <- "age_z + female + race4_m + educ_m + married_m + pir_z + bmi_z + smoke_m + pa3_m + htn + dm + cvd + ydx_z + multi_primary + catype_m"
M4 <- paste(M3, "+ comorb_n_z + hgb_z + alb_z + egfr_z + func_lim + n_rx_z + antidep")
COV <- list(M3 = c(C3, M3), M4 = c(C4, M4))
DAT <- lapply(MI, function(m) { d <- merge(A[, c("SEQN", "time", "event", "wt")], m[, setdiff(names(m), "event")], by = "SEQN")
  d <- membership_frame(d[order(d$SEQN), ]); for (v in c("comorb_n", "hgb", "alb", "egfr", "n_rx")) d[[paste0(v, "_z")]] <- as.numeric(scale(d[[v]])); d })

if (stage == "point") {
  ## measurement variants, matched to the primary classes on the shared indicators
  MF <- lapply(names(MEAS), function(k) {
    Y <- MEAS[[k]]$Y; R <- apply(Y, 2, max); its <- colnames(Y)
    st <- list(probs = ms$fit$probs[its], P = ms$fit$P)
    f <- if (k == "primary") ms$fit else wlca_fit(Y, MEAS[[k]]$w, 4, R, starts = list(st), nrandom = 50)
    mc <- match_classes(ms$fit$probs[its], f$probs[its]); f <- permute_fit(f, mc$perm)
    W <- apply(f$post, 1, which.max)
    list(fit = f, W = W, overlap = mean(W == ms$W), n = table(factor(W, 1:4)), R = R) })
  names(MF) <- names(MEAS)
  print(sapply(MF, function(x) c(overlap_with_primary = round(x$overlap, 3), x$n)))
  saveRDS(MF, file.path(GD, "measurement_variants.rds"))
  des0 <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt, nest = TRUE, data = G)
  cells <- expand.grid(meas = names(MEAS), cohort = names(COH), cov = names(COV), stringsAsFactors = FALSE)
  res <- mclapply(seq_len(nrow(cells)), function(k) {
    cl <- cells[k, ]; mf <- MF[[cl$meas]]; keep <- COH[[cl$cohort]]
    ## modal, Taylor, imputations combined
    fits <- lapply(DAT, function(d) { GG <- merge(G[, c("SEQN", "SDMVPSU", "SDMVSTRA", "wt", "inAnalysis", "time", "event")],
                                                  d[, setdiff(names(d), c("time", "event", "wt"))], by = "SEQN", all.x = TRUE)
      GG$cls <- factor(LEVS[mf$W], LEVS)[match(GG$SEQN, A$SEQN)]; GG$keep <- GG$SEQN %in% A$SEQN[keep]
      des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt, nest = TRUE, data = GG)
      svycoxph(as.formula(paste("Surv(time, event) ~ cls +", COV[[cl$cov]][1])), design = subset(des, keep)) })
    modal <- cbind(cl, assignment = "modal", mi_combine(fits, "^cls"))
    ## corrected point estimates in each imputation
    sw <- w[keep] / mean(w[keep]); D <- error_matrix_w(mf$fit$post[keep, ], mf$W[keep], sw)
    ce <- lapply(DAT, function(d) { dd <- d[keep, ]; dd$W <- mf$W[keep]
      e <- ml3step2(dd, COV[[cl$cov]][1], COV[[cl$cov]][2], D, sw, LEVS)
      e[c("beta", "coef", "wts", "post", "converged", "max_abs_mn")] })
    list(cell = cl, modal = modal, corr = ce, D = D)
  }, mc.cores = NCORES, mc.preschedule = FALSE)
  saveRDS(res, file.path(GD, "point.rds"))
  mo <- do.call(rbind, lapply(res, `[[`, "modal")); mo$term <- sub("^cls", "", mo$term)
  print(mo[mo$term == "MixedSymptom", c("meas", "cohort", "cov", "HR", "lo", "hi")], digits = 3, row.names = FALSE)
}

if (stage == "var") {
  ## interval method of the corrected cells, chosen by the simulation (plan 7)
  choice <- readLines(file.path(OUT, "rev06_choice.txt"))[1]
  use_jk <- grepl("JKn", choice); cat("corrected cells use:", choice, "\n")
  MF <- readRDS(file.path(GD, "measurement_variants.rds")); PT <- readRDS(file.path(GD, "point.rds"))
  des0 <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt, nest = TRUE, data = G)
  rd <- if (use_jk) as.svrepdesign(des0, type = "JKn") else { set.seed(20261219); as.svrepdesign(des0, type = "subbootstrap", replicates = 100) }
  RW <- weights(rd, "analysis")[il, , drop = FALSE]
  one <- function(r) {
    out <- list()
    for (k in names(MEAS)) {
      mf <- MF[[k]]; Y <- MEAS[[k]]$Y
      wr <- if (k == "unweighted") RW[, r] / A$wt else RW[, r]          # unweighted model: replicate factors as frequency weights
      wn <- wr / mean(wr)
      f <- wlca_em(Y, wn, mf$fit$probs, mf$fit$P); mc <- match_classes(mf$fit$probs, f$probs); f <- permute_fit(f, mc$perm)
      Wr <- apply(f$post, 1, which.max)
      for (j in which(sapply(PT, function(p) p$cell$meas) == k)) {
        cl <- PT[[j]]$cell; keep <- COH[[cl$cohort]]
        swr <- RW[keep, r] / mean(RW[keep, r])
        Dr <- error_matrix_w(f$post[keep, ], Wr[keep], swr)                # survey weights in every variant, as in the point stage
        for (i in seq_along(DAT)) {
          st <- PT[[j]]$corr[[i]]; dd <- DAT[[i]][keep, ]; dd$W <- Wr[keep]
          e <- tryCatch(ml3step2(dd, COV[[cl$cov]][1], COV[[cl$cov]][2], Dr, swr, LEVS,
                                 start = list(beta = st$beta, wts = st$wts), init_post = st$post), error = function(err) NULL)
          b <- if (is.null(e)) setNames(rep(NA_real_, 3), paste0("cls", LEVS[-1])) else e$coef
          out[[length(out) + 1]] <- data.frame(rep = r, cell = j, imp = i, t(b),
                                               conv = if (is.null(e)) NA else e$converged, max_mn = if (is.null(e)) NA else e$max_abs_mn)
        }
      }
    }
    do.call(rbind, out)
  }
  t0 <- Sys.time()
  rl <- mclapply(seq_len(ncol(RW)), function(r) tryCatch(one(r), error = function(err) { cat("ERROR replicate", r, conditionMessage(err), "\n"); NULL }),
                 mc.cores = NCORES, mc.preschedule = FALSE)
  bad <- which(!vapply(rl, is.data.frame, logical(1))); if (length(bad)) cat("replicates without results:", bad, "\n")
  res <- do.call(rbind, rl[vapply(rl, is.data.frame, logical(1))])
  cat("fits failed:", sum(is.na(res[[paste0("cls", LEVS[2])]])), "| not converged:", sum(res$conv %in% FALSE), "of", nrow(res),
      "| largest membership coefficient:", round(max(res$max_mn, na.rm = TRUE), 2), "\n")
  cat("replicates done in", round(as.numeric(Sys.time() - t0, units = "hours"), 2), "hours\n")
  saveRDS(list(res = res, scale = rd$scale, rscales = rd$rscales, use_jk = use_jk, choice = choice), file.path(GD, "var.rds"))
}

if (stage == "table") {
  PT <- readRDS(file.path(GD, "point.rds")); V <- if (file.exists(file.path(GD, "var.rds"))) readRDS(file.path(GD, "var.rds")) else NULL
  rows <- list()
  for (j in seq_along(PT)) {
    p <- PT[[j]]; mo <- p$modal; mo$term <- sub("^cls", "", mo$term)
    rows[[length(rows) + 1]] <- data.frame(mo[, c("meas", "cohort", "cov", "assignment", "term", "HR", "lo", "hi")])
    B <- t(sapply(p$corr, `[[`, "coef")); colnames(B) <- LEVS[-1]
    x <- data.frame(p$cell, assignment = "ML three-step", term = LEVS[-1], HR = exp(colMeans(B)), lo = NA, hi = NA, row.names = NULL)
    if (!is.null(V)) {
      rr <- V$res[V$res$cell == j, ]
      Vw <- t(sapply(seq_len(nrow(B)), function(i) { ri <- rr[rr$imp == i, ]; ri <- ri[order(ri$rep), ]
        th <- as.matrix(ri[, paste0("cls", LEVS[-1])]); ok <- complete.cases(th)
        diag(as.matrix(svrVar(th[ok, , drop = FALSE], V$scale, V$rscales[ri$rep[ok]], mse = TRUE, coef = B[i, ]))) }))
      cmb <- MIcombine(lapply(seq_len(nrow(B)), function(i) B[i, ]), lapply(seq_len(nrow(B)), function(i) diag(Vw[i, ], 3)), df.complete = DESIGN_DF)
      b <- coef(cmb); se <- sqrt(diag(vcov(cmb))); q <- qt(0.975, cmb$df)
      if (grepl("percentile", V$choice)) { th <- as.matrix(rr[, paste0("cls", LEVS[-1])]); x$lo <- exp(apply(th, 2, quantile, .025, na.rm = TRUE)); x$hi <- exp(apply(th, 2, quantile, .975, na.rm = TRUE)) }
      else { x$lo <- exp(b - q * se); x$hi <- exp(b + q * se) }
    }
    rows[[length(rows) + 1]] <- x
  }
  tab <- do.call(rbind, rows); print(tab[tab$term == "MixedSymptom", ], digits = 3, row.names = FALSE)
  MF <- readRDS(file.path(GD, "measurement_variants.rds"))     # share of survivors whose modal class matches the primary one
  tab$agreement <- vapply(tab$meas, function(k) MF[[k]]$overlap, numeric(1))
  write.csv(tab, file.path(OUT, "rev07_grid.csv"), row.names = FALSE)
  for (k in LEVS[-1]) { s <- tab[tab$term == k, ]
    cat(sprintf("%s: %d cells, HR range %.2f-%.2f, HR > 1 in %d, interval excluding 1 in %d of %d with intervals\n", k, nrow(s),
                min(s$HR), max(s$HR), sum(s$HR > 1), sum(s$lo > 1 | s$hi < 1, na.rm = TRUE), sum(!is.na(s$lo)))) }
}
cat("done\n")

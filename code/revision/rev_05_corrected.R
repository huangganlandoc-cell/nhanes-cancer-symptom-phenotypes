## Corrected estimates (plan section 5): ML three-step with the simplified, penalised membership model, in each
## of the 20 imputations, Models 3 and 4; JKn (214) and Rao-Wu bootstrap (500) replicates that repeat all three
## steps (weighted measurement model refitted with the replicate weights, modal assignment and error matrix
## recomputed, then step 3).
##   OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NCORES=15 Rscript code/revision/rev_05_corrected.R fit|jk|boot|combine
source("code/revision/rev_functions.R")
suppressPackageStartupMessages(library(parallel)); options(survey.lonely.psu = "adjust")
DER <- "data/derived_v2"; OUT <- "revision/output"; RDIR <- file.path(DER, "rev05"); dir.create(RDIR, showWarnings = FALSE)
stage <- commandArgs(TRUE)[1]; NCORES <- as.integer(Sys.getenv("NCORES", 15))
ms <- readRDS(file.path(DER, "rev_measurement.rds")); MI <- readRDS(file.path(DER, "rev_imputed.rds"))$data
G <- read.csv(file.path(DER, "nhanes_cancer_design_frame.csv.gz"))
il <- which(G$inAnalysis == 1); il <- il[order(G$SEQN[il])]; stopifnot(identical(G$SEQN[il], ms$SEQN))
A <- G[il, c("SEQN", "time", "event", "wt")]
DAT <- lapply(MI, function(m) { d <- merge(A, m[, setdiff(names(m), "event")], by = "SEQN"); d <- d[order(d$SEQN), ]
  d$W <- ms$W; membership_frame(d) })
LEVS <- ms$LEVS
COX <- list(M3 = "age + female + race4 + educ + married + pir + bmi + smoke + pa3 + htn + dm + cvd + ydx + multi_primary + catype")
COX$M4 <- paste(COX$M3, "+ comorb_n + hgb + alb + egfr + func_lim + n_rx + antidep")
MEM <- list(M3 = "age_z + female + race4_m + educ_m + married_m + pir_z + bmi_z + smoke_m + pa3_m + htn + dm + cvd + ydx_z + multi_primary + catype_m")
for (v in c("comorb_n", "hgb", "alb", "egfr", "n_rx")) for (i in seq_along(DAT)) DAT[[i]][[paste0(v, "_z")]] <- as.numeric(scale(DAT[[i]][[v]]))
MEM$M4 <- paste(MEM$M3, "+ comorb_n_z + hgb_z + alb_z + egfr_z + func_lim + n_rx_z + antidep")
sw0 <- A$wt / mean(A$wt)

if (stage == "fit") {
  fits <- list()
  for (m in names(COX)) for (i in seq_along(DAT)) {
    t0 <- Sys.time()
    e <- ml3step2(DAT[[i]], COX[[m]], MEM[[m]], ms$D, sw0, LEVS)
    fits[[m]][[i]] <- e[c("beta", "coef", "loglik", "iter", "converged", "converged_by", "wts", "max_abs_mn", "post")]
    cat(sprintf("%s imputation %2d: %s | iter %d (%s) | max|mn| %.2f | %.0f s\n", m, i,
                paste(sprintf("%.3f", exp(e$coef)), collapse = " "), e$iter, e$converged_by, e$max_abs_mn,
                as.numeric(Sys.time() - t0, units = "secs")))
  }
  ## local-maximum check (imputation 1): five perturbed starts
  set.seed(20261212)
  lm <- do.call(rbind, lapply(names(COX), function(m) do.call(rbind, lapply(1:5, function(r) {
    mix <- runif(1, 0.2, 0.8); pp <- ms$post; pp <- mix * pp + (1 - mix) * matrix(rgamma(length(pp), 1), nrow(pp))
    e <- ml3step2(DAT[[1]], COX[[m]], MEM[[m]], ms$D, sw0, LEVS, init_post = pp)
    data.frame(model = m, start = r, loglik = e$loglik, t(exp(e$coef)), main_loglik = fits[[m]][[1]]$loglik) }))))
  print(lm, digits = 6); write.csv(lm, file.path(OUT, "rev05_local_maxima.csv"), row.names = FALSE)
  ## with an identity error matrix (no misclassification) the estimator must return the modal estimates (Breslow ties)
  e0 <- ml3step2(DAT[[1]], COX$M3, MEM$M3, diag(4), sw0, LEVS)
  dm <- DAT[[1]]; dm$cls <- factor(LEVS[dm$W], LEVS)
  bm <- coef(coxph(as.formula(paste("Surv(time, event) ~ cls +", COX$M3)), data = dm, weights = sw0, ties = "breslow"))
  cat("identity error matrix: largest difference from the modal class log hazard ratios",
      signif(max(abs(e0$coef - bm[names(e0$coef)])), 2), "\n")
  saveRDS(fits, file.path(RDIR, "fits.rds"))
}

if (stage %in% c("jk", "boot")) {
  fits <- readRDS(file.path(RDIR, "fits.rds"))
  des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt, nest = TRUE, data = G)
  if (stage == "jk") rd <- as.svrepdesign(des, type = "JKn") else {
    set.seed(20261213); rd <- as.svrepdesign(des, type = "subbootstrap", replicates = 500) }
  RW <- weights(rd, "analysis")[il, , drop = FALSE]
  saveRDS(list(scale = rd$scale, rscales = rd$rscales, type = rd$type), file.path(RDIR, paste0(stage, "_design.rds")))
  Y <- ms$Y; R <- ms$R
  one <- function(r) {
    wr <- RW[, r]; wn <- wr / mean(wr)
    f <- wlca_em(Y, wn, ms$fit$probs, ms$fit$P)                             # from the full-sample solution
    mc <- match_classes(setNames(ms$fit$probs, names(ms$fit$probs)), f$probs); f <- permute_fit(f, mc$perm)
    W <- apply(f$post, 1, which.max); Dr <- error_matrix_w(f$post, W, wn)
    diffp <- max(sapply(names(f$probs), function(j) max(abs(f$probs[[j]] - ms$fit$probs[[j]]))))
    out <- list()
    for (m in names(COX)) for (i in seq_along(DAT)) {
      d <- DAT[[i]]; d$W <- W
      st <- fits[[m]][[i]]
      e <- tryCatch(ml3step2(d, COX[[m]], MEM[[m]], Dr, wn, LEVS, start = list(beta = st$beta, wts = st$wts), init_post = st$post),
                    error = function(err) NULL)
      out[[length(out) + 1]] <- data.frame(rep = r, model = m, imp = i,
        t(if (is.null(e)) rep(NA, 3) else e$coef), conv = if (is.null(e)) NA else e$converged,
        iter = if (is.null(e)) NA else e$iter, max_mn = if (is.null(e)) NA else e$max_abs_mn,
        lca_iter = f$iter, lca_maxdiff = diffp, reassigned = sum(W != ms$W))
    }
    do.call(rbind, out)
  }
  t0 <- Sys.time()
  res <- mclapply(seq_len(ncol(RW)), function(r) tryCatch(one(r), error = function(e) data.frame(rep = r, error = conditionMessage(e))),
                  mc.cores = NCORES, mc.preschedule = FALSE)
  res <- do.call(rbind, lapply(res, function(x) { if (!"model" %in% names(x)) { print(x); NULL } else x }))
  cat(stage, ": ", ncol(RW), " replicates in ", round(as.numeric(Sys.time() - t0, units = "mins"), 1), " min\n", sep = "")
  saveRDS(res, file.path(RDIR, paste0(stage, "_replicates.rds")))
}

if (stage == "combine") {
  fits <- readRDS(file.path(RDIR, "fits.rds")); out <- list()
  for (st in c("jk", "boot")) {
    rr <- readRDS(file.path(RDIR, paste0(st, "_replicates.rds"))); dd <- readRDS(file.path(RDIR, paste0(st, "_design.rds")))
    for (m in names(COX)) {
      B <- t(sapply(fits[[m]], `[[`, "coef")); V <- matrix(NA, nrow(B), ncol(B)); colnames(B) <- colnames(V) <- paste0("cls", LEVS[-1])
      pooled <- NULL
      for (i in seq_len(nrow(B))) {
        th <- as.matrix(rr[rr$model == m & rr$imp == i, paste0("cls", LEVS[-1])]); th <- th[order(rr$rep[rr$model == m & rr$imp == i]), ]
        ok <- complete.cases(th)
        V[i, ] <- diag(as.matrix(svrVar(th[ok, , drop = FALSE], dd$scale, dd$rscales[ok], mse = TRUE, coef = B[i, ])))
        pooled <- rbind(pooled, th[ok, , drop = FALSE])
      }
      cmb <- MIcombine(lapply(seq_len(nrow(B)), function(i) B[i, ]), lapply(seq_len(nrow(B)), function(i) diag(V[i, ], 3)), df.complete = DESIGN_DF)
      b <- coef(cmb); se <- sqrt(diag(vcov(cmb))); dfk <- cmb$df; q <- qt(0.975, dfk)
      x <- data.frame(variance = st, model = m, term = LEVS[-1], HR = exp(b), lo_t = exp(b - q * se), hi_t = exp(b + q * se),
                      se = se, df = dfk, p = 2 * pt(-abs(b / se), dfk), within_se = sqrt(colMeans(V)),
                      between_sd = apply(B, 2, sd), row.names = NULL)
      x$lo_pct <- NA; x$hi_pct <- NA
      if (st == "boot") { x$lo_pct <- exp(apply(pooled, 2, quantile, 0.025)); x$hi_pct <- exp(apply(pooled, 2, quantile, 0.975)) }
      rs <- rr[rr$model == m, ]
      x$replicates <- length(unique(rr$rep)); x$not_converged <- sum(!rs$conv, na.rm = TRUE); x$failed <- sum(is.na(rs$conv))
      x$max_membership_coef <- max(rs$max_mn, na.rm = TRUE); x$lca_maxdiff_median <- median(rs$lca_maxdiff)
      x$reassigned_median <- median(rs$reassigned)
      out[[length(out) + 1]] <- x
    }
  }
  tab <- do.call(rbind, out); print(tab, digits = 3, row.names = FALSE)
  for (st in c("jk", "boot")) for (m in names(COX)) { x <- readRDS(file.path(RDIR, paste0(st, "_replicates.rds"))); x <- x[x$model == m, ]
    cat(sprintf("%s, %s: %d of %d replicates with a membership coefficient above 15\n", st, m, length(unique(x$rep[x$max_mn > 15])),
                length(unique(x$rep)))) }
  write.csv(tab, file.path(OUT, "rev05_corrected.csv"), row.names = FALSE)

  ## bootstrap replicates with a Model 3 high-burden log hazard ratio below -10 (note to Additional file 1: Table S7):
  ## who was assigned to the class there, and the standard error without them
  rr <- readRDS(file.path(RDIR, "boot_replicates.rds")); dd <- readRDS(file.path(RDIR, "boot_design.rds"))
  x <- rr[rr$model == "M3", ]; far <- unique(x$rep[x$clsHigh < -10])
  se_high <- function(y) { B <- sapply(fits$M3, function(f) f$coef["clsHigh"])
    V <- sapply(seq_along(B), function(i) { z <- y[y$imp == i, ]; z <- z[order(z$rep), ]
      drop(svrVar(as.matrix(z$clsHigh), dd$scale, dd$rscales[z$rep], mse = TRUE, coef = B[i])) })
    sqrt(drop(vcov(MIcombine(as.list(B), as.list(V), df.complete = DESIGN_DF)))) }
  des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt, nest = TRUE, data = G)
  set.seed(20261213); RW <- weights(as.svrepdesign(des, type = "subbootstrap", replicates = 500), "analysis")[il, , drop = FALSE]
  note <- do.call(rbind, lapply(far, function(r) { wn <- RW[, r] / mean(RW[, r])
    f <- wlca_em(ms$Y, wn, ms$fit$probs, ms$fit$P); f <- permute_fit(f, match_classes(ms$fit$probs, f$probs)$perm)
    hi <- apply(f$post, 1, which.max) == 4 & wn > 0
    data.frame(replicate = r, in_high_class = sum(hi), deaths = sum(A$event[hi]), logHR_min = min(x$clsHigh[x$rep == r]),
               logHR_max = max(x$clsHigh[x$rep == r])) }))
  if (!is.null(note)) { note$se_all <- se_high(x); note$se_without <- se_high(x[!x$rep %in% far, ])
    print(note, digits = 3, row.names = FALSE); write.csv(note, file.path(OUT, "rev05_outlying_replicates.csv"), row.names = FALSE) }
}
cat("done\n")

## Measurement model of the revision (plan section 2): weighted pseudo-ML latent class model with harmonised
## sleep duration, fitted in the full cohort of 3,268.
##   Rscript code/revision/rev_01_measurement.R
## Inputs : data/derived_v2/nhanes_cancer_design_frame.csv.gz; from the pipeline of the submitted version
##          data/derived/lca_fits_cancer.rds (the published fit) and data/derived/analysis_frame.rds
## Outputs: data/derived_v2/rev_measurement.rds, rev_modal_class.csv; revision/output/rev01_*.csv
source("code/revision/rev_functions.R")
DER <- "data/derived_v2"; OUT <- "revision/output"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
ITEMS <- c(paste0("phq", 1:9), "sleep", "slq050")
pub <- readRDS("data/derived/lca_fits_cancer.rds")[[4]]
pub_probs <- setNames(pub$probs, ITEMS); pub_P <- pub$P
R <- sapply(pub_probs, ncol)

## ---------------------------------------------------------------- implementation check (plan 2.3)
Y0 <- as.matrix(pub$y); colnames(Y0) <- ITEMS
c1 <- wlca_em(Y0, rep(1, nrow(Y0)), pub_probs, pub_P)
c2 <- wlca_fit(Y0, rep(1, nrow(Y0)), 4, R, starts = list(), nrandom = 50)
m2 <- match_classes(pub_probs, c2$probs); c2 <- permute_fit(c2, m2$perm)
c3 <- wlca_em(Y0, rep(1, nrow(Y0)), c2$probs, c2$P, tol = 1e-14, maxit = 200000)   # same start, run to the end
d1 <- max(sapply(ITEMS, function(j) max(abs(c1$probs[[j]] - pub_probs[[j]]))))
d2 <- max(sapply(ITEMS, function(j) max(abs(c2$probs[[j]] - pub_probs[[j]]))))
d3 <- max(sapply(ITEMS, function(j) max(abs(c3$probs[[j]] - pub_probs[[j]]))))
chk <- data.frame(check = c("EM from the published solution, unit weights (the check of plan 2.3)",
                            "best of 50 random starts, unit weights, stopping rule 1e-10",
                            "the same solution iterated further, stopping rule 1e-14"),
                  loglik = c(c1$loglik, c2$loglik, c3$loglik), published_loglik = pub$llik,
                  max_abs_diff_item_prob = c(d1, d2, d3), iterations = c(c1$iter, c2$iter, c3$iter),
                  starts_reaching_best = c(NA, c2$n_at_best, NA))
print(chk, row.names = FALSE)
write.csv(chk, file.path(OUT, "rev01_implementation_check.csv"), row.names = FALSE)
if (d1 >= 1e-4) stop("implementation check FAILED: the EM does not reproduce the published solution")
cat("implementation check PASSED (difference", signif(d1, 3), "< 1e-4)\n\n")

## ---------------------------------------------------------------- data of the revision
G <- read.csv(file.path(DER, "nhanes_cancer_design_frame.csv.gz"))
A <- G[G$inAnalysis == 1, ]; A <- A[order(A$SEQN), ]
stopifnot(nrow(A) == 3268)
w <- A$wt / mean(A$wt)
mk <- function(sleepvar, thr = "phqi") {
  Y <- cbind(as.matrix(A[, paste0(thr, 1:9)]), A[[sleepvar]], A$slq050b); colnames(Y) <- ITEMS; Y }
Y <- mk("sleepcat_h")

## ---------------------------------------------------------------- primary fit (plan 2.3-2.6)
fit <- wlca_fit(Y, w, 4, R, starts = list(list(probs = pub_probs, P = pub_P)), nrandom = 50)
mm <- match_classes(pub_probs, fit$probs); fit <- permute_fit(fit, mm$perm)   # classes in the published order
lab <- label_classes(fit$probs)
cat("weighted fit: pseudo-loglik", fit$loglik, "| starts reaching the best:", fit$n_at_best, "of", fit$n_starts,
    "| iterations", fit$iter, "\n")
cat("published order (High, Low, SleepFatigue, SomaticDepressive) -> labels:", lab$labels, "\n")
cat("rule: intermediate class with two top indicators both sleep indicators:", lab$rule_top2, "\n")
LEVS <- c("Low", "SleepDisturbance", "MixedSymptom", "High")
ord <- match(LEVS, lab$labels); stopifnot(!anyNA(ord))
fit <- permute_fit(fit, ord)
post <- fit$post; colnames(post) <- LEVS
W <- apply(post, 1, which.max)
D <- error_matrix_w(post, W, w); dimnames(D) <- list(true = LEVS, assigned = LEVS)
cat("\nclass shares (weighted model):", round(fit$P, 3), "\nmodal counts:", table(factor(LEVS[W], LEVS)), "\n")
cat("weighted classification-error matrix:\n"); print(round(D, 3))
ent <- 1 - sum(w * rowSums(-post * log(pmax(post, 1e-300)))) / (sum(w) * log(4))
cat("relative entropy (weighted):", round(ent, 3), "\n")
write.csv(data.frame(true_class = LEVS, D, row.names = NULL), file.path(OUT, "rev01_error_matrix.csv"), row.names = FALSE)
write.csv(data.frame(SEQN = A$SEQN, cls = LEVS[W]), file.path(DER, "rev_modal_class.csv"), row.names = FALSE)

## agreement with the published (unweighted, original sleep coding) assignment
old <- data.frame(SEQN = readRDS("data/derived/analysis_frame.rds")$SEQN[readRDS("data/derived/analysis_frame.rds")$inAnalysis == 1],
                  old = c("High", "Low", "SleepFatigue", "SomaticDepressive")[apply(pub$posterior, 1, which.max)])
cmp <- merge(data.frame(SEQN = A$SEQN, new = LEVS[W]), old, by = "SEQN")
xt <- table(new = cmp$new, old = cmp$old); print(xt)
write.csv(as.data.frame.matrix(xt), file.path(OUT, "rev01_crosstab_new_vs_published.csv"))

## item-response probabilities (new supplementary table)
E <- endorse_table(fit$probs); colnames(E) <- LEVS
nice <- c(phq1 = "Anhedonia", phq2 = "Depressed mood", phq3 = "Sleep disturbance (PHQ-9)", phq4 = "Fatigue",
          phq5 = "Appetite change", phq6 = "Worthlessness", phq7 = "Concentration", phq8 = "Psychomotor change",
          phq9 = "Thoughts of death or self-harm", `Short sleep` = "Short sleep", `Long sleep` = "Long sleep",
          slq050 = "Previously reported sleep trouble")
irp <- data.frame(indicator = nice[rownames(E)], round(100 * E, 1), check.names = FALSE, row.names = NULL)
irp <- rbind(irp, setNames(data.frame("Class share (weighted model), %", t(round(100 * fit$P, 1))), names(irp)))
print(irp, row.names = FALSE)
write.csv(irp, file.path(OUT, "rev01_item_response_probabilities.csv"), row.names = FALSE)

## ---------------------------------------------------------------- fit for 1 to 5 classes (descriptive)
fs <- do.call(rbind, lapply(1:5, function(k) {
  f <- if (k == 4) fit else wlca_fit(Y, w, k, R, nrandom = if (k == 1) 1 else 50, seed = 20261212 + k)
  np <- (k - 1) + k * sum(R - 1)
  pe <- f$post; en <- if (k == 1) NA else 1 - sum(w * rowSums(-pe * log(pmax(pe, 1e-300)))) / (sum(w) * log(k))
  data.frame(classes = k, pseudo_loglik = f$loglik, parameters = np, BIC = -2 * f$loglik + np * log(nrow(Y)),
             relative_entropy = en, smallest_class = min(f$P))
}))
print(fs, row.names = FALSE)
write.csv(fs, file.path(OUT, "rev01_fit_1to5.csv"), row.names = FALSE)

## ---------------------------------------------------------------- local independence (plan 2.7)
bv <- bvr_w(Y, w, fit$probs, fit$P); bv <- bv[order(-bv$BVR), ]
cat("\nbivariate residuals > 3.84:", sum(bv$BVR > 3.84), "of", nrow(bv), "\n"); print(head(bv, 8), row.names = FALSE)
write.csv(bv, file.path(OUT, "rev01_bvr.csv"), row.names = FALSE)

saveRDS(list(fit = fit, Y = Y, w = w, SEQN = A$SEQN, post = post, W = W, LEVS = LEVS, D = D, R = R,
             entropy = ent, pub_probs = pub_probs, labels_rule = lab), file.path(DER, "rev_measurement.rds"))
cat("done\n")

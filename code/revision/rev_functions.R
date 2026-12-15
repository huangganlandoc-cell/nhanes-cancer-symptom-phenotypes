## Functions for the revised analysis (analysis_plans/revision_plan_2026-12-12.md)
##   - latent class model fitted by weighted pseudo-maximum likelihood (plan 2.3)
##   - class matching and labelling (plan 2.5), weighted classification-error matrix (plan 2.6)
##   - survey Cox helpers with design degrees of freedom and multiple-imputation combination (plan 1.5)
suppressPackageStartupMessages({library(survey); library(survival); library(mitools)})

DESIGN_DF <- 109                           # 214 pseudo-PSUs - 105 pseudo-strata in the pooled design

## ------------------------------------------------------------------ latent class model
## Y: n x J matrix of categories 1..R_j; w: case weights; probs: list of K x R_j matrices; P: class shares
lca_indicators <- function(Y, R) lapply(seq_len(ncol(Y)), function(j) outer(Y[, j], seq_len(R[j]), `==`) * 1)

lca_loglik_matrix <- function(Ind, probs, P) {
  L <- matrix(log(P), nrow(Ind[[1]]), length(P), byrow = TRUE)
  for (j in seq_along(Ind)) L <- L + Ind[[j]] %*% t(log(pmax(probs[[j]], 1e-300)))
  L
}

wlca_em <- function(Y, w, probs, P, tol = 1e-10, maxit = 20000, R = sapply(probs, ncol)) {
  Ind <- lca_indicators(Y, R); ll_old <- -Inf; sw <- sum(w)
  for (it in seq_len(maxit)) {
    L <- lca_loglik_matrix(Ind, probs, P)
    m <- apply(L, 1, max); lse <- m + log(rowSums(exp(L - m)))
    ll <- sum(w * lse); post <- exp(L - lse)
    if (is.finite(ll_old) && abs(ll - ll_old) < tol * abs(ll_old)) break
    ll_old <- ll
    wp <- post * w
    P <- colSums(wp) / sw
    for (j in seq_along(Ind)) { num <- crossprod(wp, Ind[[j]]); probs[[j]] <- num / rowSums(num) }
  }
  list(probs = probs, P = P, post = post, loglik = ll, iter = it, converged = it < maxit)
}

random_start <- function(R, K) list(probs = lapply(R, function(r) { m <- matrix(runif(K * r), K, r); m / rowSums(m) }),
                                    P = rep(1 / K, K))

## multi-start fit; `starts` is a list of list(probs, P) tried in addition to nrandom random starts
wlca_fit <- function(Y, w, K, R, starts = list(), nrandom = 50, seed = 20261212, tol = 1e-10, maxit = 20000) {
  set.seed(seed)
  st <- c(starts, lapply(seq_len(nrandom), function(i) random_start(R, K)))
  fits <- lapply(st, function(s) wlca_em(Y, w, s$probs, s$P, tol = tol, maxit = maxit, R = R))
  ll <- sapply(fits, `[[`, "loglik")
  best <- fits[[which.max(ll)]]
  best$all_loglik <- ll; best$n_starts <- length(st)
  ## how many starts reached the best solution (within 1e-6 relative)
  best$n_at_best <- sum(abs(ll - max(ll)) < 1e-6 * abs(max(ll)))
  best
}

## posterior class probabilities for given parameters
wlca_post <- function(Y, probs, P, R = sapply(probs, ncol)) {
  L <- lca_loglik_matrix(lca_indicators(Y, R), probs, P)
  m <- apply(L, 1, max); exp(L - (m + log(rowSums(exp(L - m)))))
}

## permutation of the classes of `new` that best matches `ref` (smallest summed absolute difference in
## item-response probabilities over the items in `items`, which must exist in both)
all_perms <- function(K) {
  if (K == 1) return(matrix(1L, 1, 1))
  p <- all_perms(K - 1)
  do.call(rbind, lapply(seq_len(K), function(i) cbind(i, p + (p >= i))))
}
match_classes <- function(ref_probs, new_probs, items = intersect(names(ref_probs), names(new_probs))) {
  K <- nrow(ref_probs[[1]]); pm <- all_perms(K)
  d <- apply(pm, 1, function(p) sum(sapply(items, function(j) sum(abs(new_probs[[j]][p, , drop = FALSE] - ref_probs[[j]])))))
  list(perm = pm[which.min(d), ], dist = min(d))
}
permute_fit <- function(fit, perm) {
  fit$probs <- lapply(fit$probs, function(m) m[perm, , drop = FALSE])
  fit$P <- fit$P[perm]; fit$post <- fit$post[, perm, drop = FALSE]; fit
}

## labels (plan 2.5): lowest and highest mean endorsement = low / high burden; of the two intermediate
## classes, the one whose two highest-probability indicators are both sleep indicators is "sleep-disturbance"
endorse_table <- function(probs) {
  K <- nrow(probs[[1]]); items <- names(probs)
  rows <- list()
  for (j in items) {
    pr <- probs[[j]]
    if (j == "sleep") { rows[["Short sleep"]] <- pr[, 1]; rows[["Long sleep"]] <- pr[, 3] }
    else rows[[j]] <- pr[, if (ncol(pr) == 2 && j == "slq050") 1 else 2]
  }
  do.call(rbind, rows)                           # indicators x classes, probability of endorsement
}
label_classes <- function(probs, sleep_items = c("phq3", "slq050", "Short sleep", "Long sleep")) {
  E <- endorse_table(probs); mu <- colMeans(E)
  lo <- which.min(mu); hi <- which.max(mu); mid <- setdiff(seq_along(mu), c(lo, hi))
  top2 <- sapply(mid, function(k) all(rownames(E)[order(-E[, k])[1:2]] %in% sleep_items))
  if (sum(top2) == 1) sl <- mid[top2] else
    sl <- mid[which.max(colMeans(E[c("Short sleep", "slq050", "phq3"), mid, drop = FALSE]))]
  lab <- character(length(mu)); lab[lo] <- "Low"; lab[hi] <- "High"
  lab[sl] <- "SleepDisturbance"; lab[setdiff(mid, sl)] <- "MixedSymptom"
  list(labels = lab, rule_top2 = top2, endorse = E)
}

## weighted classification-error matrix D[t, s] = P(W = s | X = t)
error_matrix_w <- function(post, W = apply(post, 1, which.max), w = rep(1, nrow(post))) {
  K <- ncol(post)
  D <- sapply(seq_len(K), function(s) colSums(w[W == s] * post[W == s, , drop = FALSE]))
  D / rowSums(D)
}

## bivariate residuals (weighted observed vs model-implied two-way tables, Pearson X2 / df)
bvr_w <- function(Y, w, probs, P) {
  J <- ncol(Y); N <- sum(w); out <- list()
  for (j in 1:(J - 1)) for (k in (j + 1):J) {
    Rj <- ncol(probs[[j]]); Rk <- ncol(probs[[k]])
    O <- matrix(0, Rj, Rk)
    for (a in seq_len(Rj)) for (b in seq_len(Rk)) O[a, b] <- sum(w[Y[, j] == a & Y[, k] == b])
    E <- N * Reduce(`+`, lapply(seq_along(P), function(t) P[t] * outer(probs[[j]][t, ], probs[[k]][t, ])))
    X2 <- sum((O - E)^2 / E); df <- (Rj - 1) * (Rk - 1)
    out[[length(out) + 1]] <- data.frame(item1 = colnames(Y)[j], item2 = colnames(Y)[k], X2 = X2, df = df, BVR = X2 / df)
  }
  do.call(rbind, out)
}

## ------------------------------------------------------------------ Cox helpers
## t-based interval and P for the coefficients matching `pat`, from estimates b and variance V
tab_t <- function(b, V, pat, df = DESIGN_DF) {
  k <- grep(pat, names(b)); se <- sqrt(diag(V)[k]); q <- qt(0.975, df)
  data.frame(term = names(b)[k], logHR = b[k], se = se, HR = exp(b[k]), lo = exp(b[k] - q * se),
             hi = exp(b[k] + q * se), p = 2 * pt(-abs(b[k] / se), df), df = df, row.names = NULL)
}
## Rubin's rules over imputations with Barnard-Rubin degrees of freedom (complete-data df = DESIGN_DF)
mi_combine <- function(fits, pat) {
  cmb <- MIcombine(lapply(fits, coef), lapply(fits, vcov), df.complete = DESIGN_DF)
  b <- coef(cmb); V <- vcov(cmb); k <- grep(pat, names(b)); se <- sqrt(diag(V)[k]); dfk <- cmb$df[k]
  data.frame(term = names(b)[k], logHR = b[k], se = se, HR = exp(b[k]), lo = exp(b[k] - qt(0.975, dfk) * se),
             hi = exp(b[k] + qt(0.975, dfk) * se), p = 2 * pt(-abs(b[k] / se), dfk), df = dfk,
             fmi = cmb$missinfo[k], row.names = NULL)
}
## adjusted Wald F for a block of coefficients, one analysis (Korn and Graubard)
wald_adjF <- function(b, V, pat, d = DESIGN_DF) {
  k <- grep(pat, names(b)); q <- length(k)
  W <- drop(t(b[k]) %*% solve(V[k, k]) %*% b[k]); Fs <- (d - q + 1) * W / (d * q)
  data.frame(k = q, F = Fs, df1 = q, df2 = d - q + 1, p = pf(Fs, q, d - q + 1, lower.tail = FALSE))
}
## D1 test over imputations, Reiter (2007) degrees of freedom with complete-data df = DESIGN_DF
mi_D1 <- function(fits, pat) {
  nm <- names(coef(fits[[1]])); k <- grep(pat, nm)
  qhat <- matrix(sapply(fits, function(f) coef(f)[k]), nrow = length(k))          # parameters x imputations
  uhat <- array(simplify2array(lapply(fits, function(f) vcov(f)[k, k, drop = FALSE])), c(length(k), length(k), length(fits)))
  nk <- gsub("[^A-Za-z0-9_]", "_", nm[k])                                           # constraints are parsed as R code
  rownames(qhat) <- nk; dimnames(uhat) <- list(nk, nk, NULL)
  tt <- mitml::testConstraints(qhat = qhat, uhat = uhat, constraints = nk, method = "D1", df.com = DESIGN_DF)
  st <- tt$test
  data.frame(k = length(k), F = st[1, "F.value"], df1 = st[1, "df1"], df2 = st[1, "df2"], p = st[1, "P(>F)"])
}

## ------------------------------------------------------------------ ML three-step, revision version (plan 5)
## As ml3step() in code/three_step_functions.R, with (i) separate covariates for the Cox part (covs) and the
## membership part (mcovs), (ii) the ridge penalty in every fit, and (iii) the same stopping rules.
suppressPackageStartupMessages(library(nnet))
breslow_jumps <- function(time, event, eta, w) {
  o <- order(time); t <- time[o]; d <- event[o] * w[o]; r <- w[o] * exp(eta[o])
  ut <- unique(t[d > 0]); dN <- as.numeric(tapply(d[d > 0], t[d > 0], sum)[as.character(ut)])
  cr <- rev(cumsum(rev(r)))                              # risk-set sums at each ordered time
  risk <- cr[match(ut, t)]
  list(times = ut, jump = dN / risk)
}
ml3step2 <- function(dat, covs, mcovs, D, sw, levs, decay = 0.01, start = NULL, maxit = 3000, tol = 1e-9,
                     ctol = 1e-6, cpat = 20, init_post = NULL) {
  K <- length(levs); n <- nrow(dat)
  ex <- dat[rep(seq_len(n), each = K), , drop = FALSE]
  ex$cls <- factor(rep(levs, times = n), levels = levs)
  fcox <- as.formula(paste("Surv(time, event) ~ cls +", covs)); fmn <- as.formula(paste("cls ~", mcovs))
  MM <- model.matrix(as.formula(paste("~ cls +", covs)), ex)[, -1, drop = FALSE]
  logD <- log(pmax(D[, dat$W, drop = FALSE], 1e-300))
  w_it <- matrix(0, n, K); w_it[cbind(seq_len(n), dat$W)] <- 1
  if (!is.null(init_post)) w_it <- init_post / rowSums(init_post)
  beta <- if (!is.null(start)) start$beta else NULL; mn_wts <- if (!is.null(start)) start$wts else NULL
  ll_old <- -Inf; cprev <- NULL; stable <- 0; how <- "maxit"
  ev <- dat$event == 1; pos <- sw > 0
  for (it in seq_len(maxit)) {
    a <- as.vector(t(w_it)) * rep(sw, each = K); keep <- a > 1e-10
    cf <- if (is.null(beta)) coxph(fcox, data = ex[keep, ], weights = a[keep], ties = "breslow")
          else coxph(fcox, data = ex[keep, ], weights = a[keep], ties = "breslow", init = beta)
    beta <- coef(cf); beta[is.na(beta)] <- 0
    mn <- if (is.null(mn_wts)) multinom(fmn, data = ex[keep, ], weights = a[keep], trace = FALSE, maxit = 2000, decay = decay)
          else multinom(fmn, data = ex[keep, ], weights = a[keep], trace = FALSE, maxit = 2000, decay = decay, Wts = mn_wts)
    mn_wts <- mn$wts
    pi_it <- predict(mn, newdata = dat, type = "probs"); pi_it <- pi_it[, levs, drop = FALSE]
    lpx <- as.vector(MM[, names(beta), drop = FALSE] %*% beta)
    eta <- matrix(lpx, nrow = n, ncol = K, byrow = TRUE)
    bh <- breslow_jumps(ex$time[keep], ex$event[keep], lpx[keep], a[keep])
    H0 <- c(0, cumsum(bh$jump))[findInterval(dat$time, bh$times) + 1]
    dH <- numeric(n); dH[ev] <- bh$jump[match(dat$time[ev], bh$times)]
    lp <- log(pmax(pi_it, 1e-300)) + t(logD) + dat$event * eta - H0 * exp(eta)
    m <- apply(lp, 1, max); lse <- m + log(rowSums(exp(lp - m)))
    ll <- sum((sw * (lse + ifelse(ev, log(pmax(dH, 1e-300)), 0)))[pos])
    w_it <- exp(lp - lse)
    cc <- beta[grep("^cls", names(beta))]
    if (!is.null(cprev)) stable <- if (max(abs(cc - cprev)) < ctol) stable + 1 else 0
    cprev <- cc
    if (is.finite(ll_old) && abs(ll - ll_old) < tol * abs(ll_old)) { how <- "loglik"; break }
    if (stable >= cpat) { how <- "coefficients"; break }
    ll_old <- ll
  }
  list(beta = beta, coef = beta[grep("^cls", names(beta))], loglik = ll, iter = it, converged = how != "maxit",
       converged_by = how, post = w_it, wts = mn_wts, max_abs_mn = max(abs(coef(mn))))
}

## membership covariates (plan 5): continuous standardised, categories with < 50 participants merged
membership_frame <- function(d, cont = c("age", "pir", "bmi", "ydx"), minn = 50) {
  for (v in cont) d[[paste0(v, "_z")]] <- (d[[v]] - mean(d[[v]])) / sd(d[[v]])
  cat_merge <- function(f, into) { f <- droplevels(f); small <- names(which(table(f) < minn))
    if (length(small)) { lv <- levels(f); lv[lv %in% small] <- into(lv, small); levels(f) <- lv }; droplevels(f) }
  d$catype_m <- cat_merge(d$catype, function(lv, s) rep("Other", length(s)))
  adj <- function(lv, s) sapply(s, function(x) { i <- match(x, lv); lv[if (i > 1) i - 1 else i + 1] })
  for (v in c("race4", "educ", "married", "smoke", "pa3")) d[[paste0(v, "_m")]] <- cat_merge(d[[v]], adj)
  d
}

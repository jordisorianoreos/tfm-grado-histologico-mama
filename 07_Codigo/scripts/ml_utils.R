# ml_utils.R
# Funciones para los modelos

suppressPackageStartupMessages({ library(glmnet); library(ranger); library(pROC) })

# Pesos de clase
class_weights <- function(y) { tab <- table(y); w <- length(y) / (length(tab) * tab[as.character(y)]); as.numeric(w) }

# Genes con más varianza
prefilter_var <- function(X, n) { v <- matrixStats::rowVars(X); rownames(X)[order(v, decreasing = TRUE)[seq_len(min(n, nrow(X)))]] }

# LASSO / elastic net
# x: muestras x genes; y: G1/G3
fit_glmnet_sel <- function(x, y, alpha = 1, pmax = 50, nfolds = 5, seed = 1, penalty.factor = NULL, rule = c("1se", "min")) {
  rule <- match.arg(rule)
  set.seed(seed)
  w <- class_weights(y)
  if (is.null(penalty.factor)) penalty.factor <- rep(1, ncol(x))
  cvm <- suppressWarnings(cv.glmnet(x, y, family = "binomial", alpha = alpha, weights = w, nfolds = nfolds,
                   type.measure = "deviance", pmax = pmax, standardize = FALSE, penalty.factor = penalty.factor))
  lam <- if (rule == "1se") cvm$lambda.1se else cvm$lambda.min
  cf <- as.matrix(coef(cvm, s = lam))
  sel <- rownames(cf)[-1][cf[-1, 1] != 0]
  if (length(sel) == 0) { lam <- cvm$lambda.min; cf <- as.matrix(coef(cvm, s = lam)); sel <- rownames(cf)[-1][cf[-1, 1] != 0] }
  list(model = cvm, lambda = lam, genes = sel, coef = cf[c("(Intercept)", sel), 1, drop = TRUE])
}
predict_glmnet <- function(fit, xnew) as.numeric(predict(fit$model, newx = xnew, s = fit$lambda, type = "response"))

# Random forest
fit_rf_sel <- function(x, y, k = 50, num.trees = 1000, seed = 1, threads = 2) {
  set.seed(seed)
  cw <- table(y); cw <- as.numeric(length(y) / (length(cw) * cw)); names(cw) <- names(table(y))
  rf0 <- ranger(x = x, y = y, num.trees = num.trees, importance = "impurity_corrected", probability = TRUE,
                class.weights = cw, seed = seed, num.threads = threads, verbose = FALSE)
  imp <- sort(rf0$variable.importance, decreasing = TRUE)
  sel <- names(imp)[seq_len(min(k, length(imp)))]
  rf1 <- ranger(x = x[, sel, drop = FALSE], y = y, num.trees = num.trees, probability = TRUE, class.weights = cw,
                importance = "permutation", seed = seed, num.threads = threads, verbose = FALSE)
  # Umbral de Youden con las predicciones OOB
  oob <- rf1$predictions[, "G3"]; thr <- youden_threshold(y, oob)
  list(model = rf1, genes = sel, importance_all = imp, importance_sel = sort(rf1$variable.importance, decreasing = TRUE), thr = thr)
}
# Recentrar para que el umbral sea 0,5
predict_rf <- function(fit, xnew) {
  p <- as.numeric(predict(fit$model, data = xnew[, fit$genes, drop = FALSE])$predictions[, "G3"])
  p <- pmin(pmax(p, 1e-4), 1 - 1e-4); thr <- pmin(pmax(fit$thr, 1e-4), 1 - 1e-4)
  plogis(qlogis(p) - qlogis(thr))
}

# Puntuación de una firma
# dirs: +1 o -1
signature_score <- function(Z, genes, dirs = NULL) {
  g <- intersect(genes, rownames(Z)); if (length(g) == 0) return(rep(NA_real_, ncol(Z)))
  if (is.null(dirs)) dirs <- rep(1, length(genes)); d <- dirs[match(g, genes)]
  colMeans(Z[g, , drop = FALSE] * d)
}

# Métricas
pr_auc <- function(y, p) {  # área bajo la curva PR
  o <- order(p, decreasing = TRUE); y <- y[o]; tp <- cumsum(y); fp <- cumsum(!y)
  prec <- tp / (tp + fp); rec <- tp / sum(y)
  sum(diff(c(0, rec)) * prec)
}
eval_metrics <- function(y, p, thr = 0.5, positive = "G3", ci = FALSE, boot = 500, seed = 1) {
  yb <- as.integer(y == positive); ok <- !is.na(p); yb <- yb[ok]; p <- p[ok]
  if (length(unique(yb)) < 2 || length(yb) < 10) return(data.table(n = length(yb), n_pos = sum(yb)))
  r <- pROC::roc(yb, p, quiet = TRUE, direction = "<")
  pred <- as.integer(p >= thr)
  tp <- sum(pred == 1 & yb == 1); tn <- sum(pred == 0 & yb == 0); fp <- sum(pred == 1 & yb == 0); fn <- sum(pred == 0 & yb == 1)
  sens <- tp / (tp + fn); spec <- tn / (tn + fp); ppv <- ifelse(tp + fp > 0, tp / (tp + fp), NA)
  out <- data.table(n = length(yb), n_pos = sum(yb), prevalencia = mean(yb),
                    AUC = as.numeric(r$auc), AUC_PR = pr_auc(yb, p), bal_acc = (sens + spec) / 2,
                    sens = sens, spec = spec, ppv = ppv, F1 = ifelse(is.na(ppv) | ppv + sens == 0, NA, 2 * ppv * sens / (ppv + sens)),
                    brier = mean((p - yb)^2), umbral = thr)
  if (ci) {
    ca <- as.numeric(pROC::ci.auc(r, method = "delong"))
    set.seed(seed); n <- length(yb)
    bs <- replicate(boot, { i <- sample.int(n, n, TRUE); if (length(unique(yb[i])) < 2) c(NA, NA) else {
      pr <- pr_auc(yb[i], p[i]); pd <- as.integer(p[i] >= thr); s <- sum(pd == 1 & yb[i] == 1) / sum(yb[i] == 1); e <- sum(pd == 0 & yb[i] == 0) / sum(yb[i] == 0); c(pr, (s + e) / 2) } })
    bs <- matrix(unlist(bs), nrow = 2)
    out[, `:=`(AUC_lo = ca[1], AUC_hi = ca[3], AUC_PR_lo = quantile(bs[1, ], .025, na.rm = TRUE), AUC_PR_hi = quantile(bs[1, ], .975, na.rm = TRUE),
               bal_acc_lo = quantile(bs[2, ], .025, na.rm = TRUE), bal_acc_hi = quantile(bs[2, ], .975, na.rm = TRUE))]
  }
  out
}
# Calibración
calibration <- function(y, p, positive = "G3", bins = 10) {
  yb <- as.integer(y == positive); p <- pmin(pmax(p, 1e-6), 1 - 1e-6); lp <- qlogis(p)
  slope <- tryCatch(coef(glm(yb ~ lp, family = binomial))[2], error = function(e) NA)
  intercept <- tryCatch(coef(glm(yb ~ offset(lp), family = binomial))[1], error = function(e) NA)
  q <- cut(p, breaks = unique(quantile(p, seq(0, 1, length.out = bins + 1))), include.lowest = TRUE)
  dec <- data.table(bin = q, p = p, y = yb)[, .(n = .N, pred = mean(p), obs = mean(y)), by = bin][order(pred)]
  list(intercept = as.numeric(intercept), slope = as.numeric(slope), deciles = dec)
}

# Índice de Nogueira (2018)
# S: réplicas x genes; d: total de genes
nogueira_stability <- function(S, d = ncol(S)) {
  M <- nrow(S); kbar <- mean(rowSums(S)); pf <- colMeans(S)
  num <- sum(pf * (1 - pf)) / d * M / (M - 1)
  den <- (kbar / d) * (1 - kbar / d)
  1 - num / den
}

# Umbral de Youden
youden_threshold <- function(y, s, positive = "G3") {
  if (all(is.na(s))) return(NA_real_)
  r <- pROC::roc(as.integer(y == positive), s, quiet = TRUE, direction = "<")
  as.numeric(pROC::coords(r, "best", best.method = "youden", ret = "threshold", transpose = FALSE)[1, 1])
}

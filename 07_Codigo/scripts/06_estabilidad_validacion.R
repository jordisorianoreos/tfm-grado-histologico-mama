# 06_estabilidad_validacion.R
# Bootstrap, firma final y validación

cfg <- c("00_config.R", "07_Codigo/scripts/00_config.R", "scripts/00_config.R")
source(cfg[file.exists(cfg)][1])
source(file.path(ROOT, "07_Codigo", "scripts", "ml_utils.R"))
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(ggrepel) })

mb   <- readRDS(file.path(DIR$processed, "metabric_clinical_analizada.rds"))
sb   <- readRDS(file.path(DIR$processed, "scanb_clinical_analizada.rds"))
X_tr <- readRDS(file.path(DIR$processed, "expr_train.rds"))
Z_te <- readRDS(file.path(DIR$processed, "z_test.rds"))
Z_sb <- readRDS(file.path(DIR$processed, "z_scanb.rds"))
Z_sb_qn <- readRDS(file.path(DIR$processed, "z_scanb_qn.rds"))
sc   <- readRDS(file.path(DIR$processed, "scale_params_train.rds"))
fin  <- readRDS(file.path(DIR$obj, "05_modelos_finales.rds"))
cvres <- fread(file.path(DIR$tab, "05_cv_anidada_resumen.csv"))
limma_tt <- fread(file.path(DIR$tab, "04_limma_resultados_completos.csv"))
ggi  <- fread(file.path(DIR$processed, "ggi_genefu.csv")); ivs <- fread(file.path(DIR$processed, "ivshina_pam18.csv"))
prolif11 <- readLines(file.path(DIR$processed, "prolif11_pam50.txt"))

tr <- mb[split == "train"][match(colnames(X_tr), sample_id)]; tr[, er := er_ihc]; tr[is.na(er), er := er_status]
sel13 <- tr$grade %in% c("G1", "G3"); X13 <- X_tr[, sel13]; y13 <- droplevels(factor(tr$grade[sel13], levels = c("G1", "G3")))

# Modelo con mejor AUC; si empatan, elastic net
cand <- cvres[estrato == "Todos" & modelo %in% c("LASSO", "ElasticNet_a0.5")][order(-AUC)]
primary <- if (abs(diff(cand$AUC)) < 0.005) "ElasticNet_a0.5" else cand$modelo[1]
alpha_p <- if (primary == "LASSO") 1 else 0.5
msg("Modelo principal para la estabilidad: %s (alpha = %.1f)", primary, alpha_p)

# Bootstrap
t0 <- Sys.time(); set.seed(SEED)
n <- ncol(X13); B <- PAR$n_boot
boot_sel <- vector("list", B); boot_n <- integer(B)
for (b in seq_len(B)) {
  i <- sample.int(n, n, replace = TRUE)
  g_keep <- prefilter_var(X13[, i], PAR$prefilter_genes)
  Zb <- t(zscore_genes(X13[g_keep, i], rowMeans(X13[g_keep, i]), rowSds(X13[g_keep, i])))
  fb <- fit_glmnet_sel(Zb, y13[i], alpha = alpha_p, pmax = PAR$max_genes, nfolds = PAR$inner_folds, seed = SEED + b)
  boot_sel[[b]] <- fb$genes; boot_n[b] <- length(fb$genes)
  if (b %% 10 == 0) msg("  bootstrap %d/%d (%.1f min)", b, B, as.numeric(difftime(Sys.time(), t0, units = "mins")))
}
all_g <- sort(unique(unlist(boot_sel)))
S <- t(sapply(boot_sel, function(g) all_g %in% g)) * 1L; colnames(S) <- all_g
freq <- data.table(gene = all_g, frecuencia = colMeans(S))[order(-frecuencia)]
stab <- nogueira_stability(S)  # genes elegidos alguna vez
stab_todos <- nogueira_stability(S, d = nrow(X13))  # todos los genes
msg("Estabilidad: %d genes seleccionados alguna vez; mediana de genes por réplica = %d; índice de Nogueira = %.3f (genes elegidos) y %.3f (todos los candidatos)", length(all_g), median(boot_n), stab, stab_todos)
save_table(freq, "06_bootstrap_frecuencia_seleccion")
save_table(data.table(modelo = primary, B = B, genes_distintos = length(all_g), genes_por_replica_mediana = median(boot_n),
                      genes_por_replica_min = min(boot_n), genes_por_replica_max = max(boot_n), nogueira = stab, nogueira_todos = stab_todos,
                      genes_freq_ge_0.5 = sum(freq$frecuencia >= .5), genes_freq_ge_0.7 = sum(freq$frecuencia >= .7), genes_freq_ge_0.9 = sum(freq$frecuencia >= .9)),
           "06_bootstrap_resumen_estabilidad")
saveRDS(list(S = S, boot_sel = boot_sel), file.path(DIR$obj, "06_bootstrap_selecciones.rds"))

# Firma y modelo final
sig_genes <- freq[frecuencia >= PAR$stab_thr]$gene
if (length(sig_genes) > PAR$max_genes) sig_genes <- freq$gene[seq_len(PAR$max_genes)]
if (length(sig_genes) < 5) { msg("Aviso: menos de 5 genes con frecuencia >= %.2f; se relaja el umbral a 0,5", PAR$stab_thr); sig_genes <- freq[frecuencia >= .5]$gene }
msg("Firma consenso: %d genes (frecuencia >= %.0f %%)", length(sig_genes), 100 * PAR$stab_thr)

# Ridge con los genes de la firma
Zs_tr <- t(zscore_genes(X13[sig_genes, ], sc$center[sig_genes], sc$scale[sig_genes]))
set.seed(SEED)
w <- class_weights(y13)
cv_ridge <- glmnet::cv.glmnet(Zs_tr, y13, family = "binomial", alpha = 0, weights = w, nfolds = 10, standardize = FALSE)
final_model <- list(genes = sig_genes, center = sc$center[sig_genes], scale = sc$scale[sig_genes],
                    glmnet = cv_ridge, lambda = cv_ridge$lambda.min,
                    coef = as.matrix(coef(cv_ridge, s = "lambda.min"))[, 1])
predict_signature <- function(model, X, standardize = TRUE) {
  # X: genes x muestras
  Z <- if (standardize) zscore_genes(X[model$genes, , drop = FALSE], model$center, model$scale) else X[model$genes, , drop = FALSE]
  as.numeric(predict(model$glmnet, newx = t(Z), s = model$lambda, type = "response"))
}
# Entorno mínimo para que el .rds no ocupe tanto
env_min <- new.env(parent = globalenv()); env_min$zscore_genes <- zscore_genes
environment(predict_signature) <- env_min; environment(env_min$zscore_genes) <- baseenv()
saveRDS(list(model = final_model, predict_signature = predict_signature), file.path(DIR$obj, "06_firma_final.rds"))

# Tabla de la firma
lim <- limma_tt[contraste == "G3_G1"]
sig_tab <- data.table(gene = sig_genes, coef_ridge = final_model$coef[sig_genes])
sig_tab <- merge(sig_tab, freq, by = "gene"); sig_tab <- merge(sig_tab, lim[, .(gene, logFC_G3_G1 = logFC, FDR_G3_G1 = adj.P.Val, t_G3_G1 = t)], by = "gene", all.x = TRUE)
sig_tab[, `:=`(en_GGI = gene %in% ggi$symbol_current, en_Ivshina18 = gene %in% ivs$symbol_current, en_Prolif11 = gene %in% prolif11,
               en_LASSO_final = gene %in% fin$final$LASSO$genes, en_EN_final = gene %in% fin$final$ElasticNet_a0.5$genes, en_RF_final = gene %in% fin$final$RandomForest_top50$genes)]
sig_tab <- sig_tab[order(-frecuencia, -abs(coef_ridge))]
save_table(sig_tab, "06_firma_final_genes"); print(sig_tab[, .(gene, coef_ridge, frecuencia, logFC_G3_G1, FDR_G3_G1, en_GGI, en_Ivshina18)], digits = 3)

p1 <- ggplot(freq[1:min(60, .N)], aes(reorder(gene, frecuencia), frecuencia, fill = frecuencia >= PAR$stab_thr)) + geom_col() + coord_flip() +
  geom_hline(yintercept = PAR$stab_thr, linetype = 2) + scale_fill_manual(values = c(`TRUE` = "#d95f02", `FALSE` = "grey70"), guide = "none") +
  theme_minimal(base_size = 9) + labs(title = sprintf("Frecuencia de selección (%d réplicas bootstrap, %s)", B, primary), x = NULL, y = "Frecuencia")
p2 <- ggplot(sig_tab, aes(reorder(gene, coef_ridge), coef_ridge, fill = coef_ridge > 0)) + geom_col() + coord_flip() +
  scale_fill_manual(values = c(`TRUE` = "#d95f02", `FALSE` = "#1b9e77"), labels = c("Mayor en G1", "Mayor en G3"), name = NULL) +
  theme_minimal(base_size = 9) + theme(legend.position = "bottom") + labs(title = "Coeficientes del modelo final (ridge)", x = NULL, y = "Coeficiente (por DE)")
save_fig(p1 | p2, "06_firma_frecuencia_y_coeficientes", width = 10, height = 7)

# Validación sin reentrenar
te <- mb[split == "test"][match(colnames(Z_te), sample_id)]; te[, er := er_ihc]; te[is.na(er), er := er_status]
stopifnot(identical(te$sample_id, colnames(Z_te)), identical(sb$sample_id, colnames(Z_sb)))
score_all <- function(Z, pam) {
  data.table(sample_id = colnames(Z),
             Firma = predict_signature(final_model, Z, standardize = FALSE),
             GGI = signature_score(Z, ggi$symbol_current, ggi$direction),
             Prolif11 = signature_score(Z, prolif11), Ivshina18 = signature_score(Z, ivs$symbol_current, ivs$direction),
             MKI67 = signature_score(Z, "MKI67"))
}
Z_tr_all <- zscore_genes(X_tr, sc$center, sc$scale)
sc_tr <- score_all(Z_tr_all); sc_tr <- merge(sc_tr, tr[, .(sample_id, grade, er, pam50)], by = "sample_id")
sc_te <- score_all(Z_te);     sc_te <- merge(sc_te, te[, .(sample_id, grade, er, pam50)], by = "sample_id")
sc_sb <- score_all(Z_sb);     sc_sb <- merge(sc_sb, sb[, .(sample_id, grade, er = er_status, pam50, platform)], by = "sample_id")
sc_sbq <- score_all(Z_sb_qn); sc_sbq <- merge(sc_sbq, sb[, .(sample_id, grade, er = er_status, pam50, platform)], by = "sample_id")
# Umbrales de Youden, del train
thr_base <- sapply(c("GGI", "Prolif11", "Ivshina18", "MKI67"), function(m) youden_threshold(sc_tr[grade %in% c("G1", "G3")]$grade, sc_tr[grade %in% c("G1", "G3")][[m]]))
to_prob <- function(d) { for (m in names(thr_base)) d[, (m) := plogis(get(m) - thr_base[[m]])]; d }
sc_te <- to_prob(sc_te); sc_sb <- to_prob(sc_sb); sc_sbq <- to_prob(sc_sbq)
saveRDS(list(train = sc_tr, test = sc_te, scanb = sc_sb, scanb_qn = sc_sbq, thr_base = thr_base), file.path(DIR$obj, "06_puntuaciones.rds"))

evaluate_set <- function(d, label) {
  d13 <- d[grade %in% c("G1", "G3")]
  strata <- list(Todos = rep(TRUE, nrow(d13)), `ER+` = d13$er %in% "ER+", `ER-` = d13$er %in% "ER-", `Luminal A` = d13$pam50 %in% "LumA", `Luminal B` = d13$pam50 %in% "LumB")
  if ("platform" %in% names(d13)) strata <- c(strata, list(`HiSeq 2000` = d13$platform == "HiSeq2000", `NextSeq 500` = d13$platform == "NextSeq500"))
  out <- list()
  for (s in names(strata)) for (m in c("Firma", "GGI", "Prolif11", "Ivshina18", "MKI67")) {
    r <- eval_metrics(d13$grade[strata[[s]]], d13[[m]][strata[[s]]], ci = (s == "Todos" | m == "Firma"), boot = 500)
    r[, `:=`(conjunto = label, estrato = s, modelo = m)]
    out[[length(out) + 1]] <- r
  }
  rbindlist(out, fill = TRUE)
}
val <- rbind(evaluate_set(sc_te, "METABRIC test interno"), evaluate_set(sc_sb, "SCAN-B (z por cohorte)"), evaluate_set(sc_sbq, "SCAN-B (cuantiles + z train)"), fill = TRUE)
setcolorder(val, c("conjunto", "estrato", "modelo"))
print(val[estrato == "Todos", .(conjunto, modelo, n, n_pos, AUC, AUC_lo, AUC_hi, AUC_PR, bal_acc, sens, spec, brier)], digits = 3)
save_table(val, "06_validacion_metricas")

# DeLong
delong <- rbindlist(lapply(list(list(sc_te, "METABRIC test interno"), list(sc_sb, "SCAN-B (z por cohorte)")), function(z) {
  d <- z[[1]][grade %in% c("G1", "G3")]; yb <- as.integer(d$grade == "G3")
  r0 <- pROC::roc(yb, d$Firma, quiet = TRUE, direction = "<")
  rbindlist(lapply(c("GGI", "Prolif11", "Ivshina18", "MKI67")[sapply(c("GGI", "Prolif11", "Ivshina18", "MKI67"), function(m) any(!is.na(d[[m]])))], function(m) {
    r1 <- pROC::roc(yb, d[[m]], quiet = TRUE, direction = "<"); tst <- pROC::roc.test(r0, r1, method = "delong")
    data.table(conjunto = z[[2]], comparacion = paste("Firma vs", m), AUC_firma = as.numeric(r0$auc), AUC_base = as.numeric(r1$auc), p_delong = tst$p.value) }))
}))
print(delong, digits = 3); save_table(delong, "06_validacion_delong")

# Calibración
cal <- rbindlist(lapply(list(list(sc_te, "METABRIC test interno"), list(sc_sb, "SCAN-B (z por cohorte)"), list(sc_sbq, "SCAN-B (cuantiles + z train)")), function(z) {
  d <- z[[1]][grade %in% c("G1", "G3")]; cc <- calibration(d$grade, d$Firma)
  cc$deciles[, `:=`(conjunto = z[[2]], intercepto = cc$intercept, pendiente = cc$slope)] }))
save_table(cal, "06_validacion_calibracion")
p <- ggplot(cal, aes(pred, obs)) + geom_abline(linetype = 2, colour = "grey50") + geom_line(colour = "#d95f02") + geom_point(aes(size = n), colour = "#d95f02") +
  facet_wrap(~conjunto) + coord_equal(xlim = c(0, 1), ylim = c(0, 1)) + theme_minimal(base_size = 10) +
  labs(title = "Calibración de la firma (deciles de probabilidad predicha)", x = "Probabilidad predicha de G3", y = "Proporción observada de G3", size = "n")
save_fig(p, "06_validacion_calibracion", width = 9, height = 3.8)

# Curvas ROC y PR
roc_df <- function(d, label) { d <- d[grade %in% c("G1", "G3")]; yb <- as.integer(d$grade == "G3")
  ms <- c("Firma", "GGI", "Prolif11", "MKI67"); ms <- ms[sapply(ms, function(m) any(!is.na(d[[m]])))]
  rbindlist(lapply(ms, function(m) { r <- pROC::roc(yb, d[[m]], quiet = TRUE, direction = "<")
    data.table(conjunto = label, modelo = m, auc = as.numeric(r$auc), fpr = 1 - r$specificities, tpr = r$sensitivities)[order(fpr, tpr)] })) }
rd <- rbind(roc_df(sc_te, "METABRIC test interno"), roc_df(sc_sb, "SCAN-B (RNA-seq)"))
rd[, modelo := factor(modelo, levels = c("Firma", "GGI", "Prolif11", "MKI67"))]
lab_auc <- unique(rd[, .(conjunto, modelo, auc)])[order(conjunto, modelo)]
lab_auc[, `:=`(txt = sprintf("%s: AUC %.3f", modelo, auc), y = 0.30 - 0.07 * (as.integer(modelo) - 1))]
pal_mod <- c(Firma = "#d95f02", GGI = "#7570b3", Prolif11 = "#1b9e77", MKI67 = "grey50")
p <- ggplot(rd, aes(fpr, tpr, colour = modelo)) + geom_abline(linetype = 3, colour = "grey60") + geom_path(linewidth = .7) + facet_wrap(~conjunto) +
  geom_text(data = lab_auc, aes(x = 0.98, y = y, label = txt), hjust = 1, size = 3, show.legend = FALSE) +
  scale_colour_manual(values = pal_mod) + coord_equal() + theme_minimal(base_size = 10) + theme(legend.position = "bottom") +
  labs(title = "Curvas ROC: G1 frente a G3, validación sin reentrenar", x = "1 - especificidad", y = "Sensibilidad", colour = NULL)
save_fig(p, "06_validacion_roc", width = 8, height = 5.5)
pr_df <- function(d, label) { d <- d[grade %in% c("G1", "G3")]; yb <- as.integer(d$grade == "G3")
  rbindlist(lapply(c("Firma", "GGI", "Prolif11", "MKI67")[sapply(c("Firma", "GGI", "Prolif11", "MKI67"), function(m) any(!is.na(d[[m]])))], function(m) { p <- d[[m]]; o <- order(p, decreasing = TRUE); y <- yb[o]; tp <- cumsum(y); fp <- cumsum(!y)
    data.table(conjunto = label, modelo = sprintf("%s (AUC-PR %.3f)", m, pr_auc(yb, p)), rec = tp / sum(y), prec = tp / (tp + fp)) })) }
pd <- rbind(pr_df(sc_te, "METABRIC test interno"), pr_df(sc_sb, "SCAN-B (RNA-seq)"))
p <- ggplot(pd, aes(rec, prec, colour = modelo)) + geom_path(linewidth = .7) + facet_wrap(~conjunto) + coord_equal(ylim = c(0, 1)) + theme_minimal(base_size = 10) +
  theme(legend.position = "bottom", legend.direction = "vertical") + labs(title = "Curvas precisión-exhaustividad (clase positiva: G3)", x = "Exhaustividad", y = "Precisión", colour = NULL)
save_fig(p, "06_validacion_pr", width = 8, height = 5.5)

# Probabilidad por grado
dist <- rbind(sc_tr[, .(conjunto = "METABRIC desarrollo", grade, p = Firma)], sc_te[, .(conjunto = "METABRIC test interno", grade, p = Firma)], sc_sb[, .(conjunto = "SCAN-B", grade, p = Firma)])
p <- ggplot(dist, aes(grade, p, fill = grade)) + geom_violin(alpha = .7, scale = "width") + geom_boxplot(width = .15, outlier.size = .4, fill = "white") +
  facet_wrap(~conjunto) + scale_fill_manual(values = COL_GRADE, guide = "none") + theme_minimal(base_size = 10) + geom_hline(yintercept = .5, linetype = 2) +
  labs(title = "Probabilidad de «tipo G3» según la firma, por grado histológico", x = NULL, y = "P(G3)")
save_fig(p, "06_firma_probabilidad_por_grado", width = 8.5, height = 4)

# Resumen
res_mem <- val[estrato == "Todos" & modelo == "Firma", .(conjunto, n, n_pos, AUC = sprintf("%.3f (%.3f-%.3f)", AUC, AUC_lo, AUC_hi),
                                                        AUC_PR = sprintf("%.3f (%.3f-%.3f)", AUC_PR, AUC_PR_lo, AUC_PR_hi), bal_acc = sprintf("%.3f (%.3f-%.3f)", bal_acc, bal_acc_lo, bal_acc_hi),
                                                        sens = round(sens, 3), spec = round(spec, 3), F1 = round(F1, 3), brier = round(brier, 3))]
print(res_mem); save_table(res_mem, "06_validacion_resumen_firma")
msg("06_estabilidad_validacion.R terminado en %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins")))

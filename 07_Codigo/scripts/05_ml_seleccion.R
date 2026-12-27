# 05_ml_seleccion.R
# Selección de genes y modelos G1 frente a G3

cfg <- c("00_config.R", "07_Codigo/scripts/00_config.R", "scripts/00_config.R")
source(cfg[file.exists(cfg)][1])
source(file.path(ROOT, "07_Codigo", "scripts", "ml_utils.R"))
suppressPackageStartupMessages({ library(caret); library(ggplot2); library(patchwork) })

mb   <- readRDS(file.path(DIR$processed, "metabric_clinical_analizada.rds"))
X_tr <- readRDS(file.path(DIR$processed, "expr_train.rds"))
genes <- fread(file.path(DIR$processed, "genes_final.csv"))
ggi  <- fread(file.path(DIR$processed, "ggi_genefu.csv"))
ivs  <- fread(file.path(DIR$processed, "ivshina_pam18.csv"))
prolif11 <- readLines(file.path(DIR$processed, "prolif11_pam50.txt"))
limma_tt <- fread(file.path(DIR$tab, "04_limma_resultados_completos.csv"))

tr <- mb[split == "train"][match(colnames(X_tr), sample_id)]
tr[, er := er_ihc]; tr[is.na(er), er := er_status]
sel13 <- tr$grade %in% c("G1", "G3")
X13 <- X_tr[, sel13]; y13 <- droplevels(factor(tr$grade[sel13], levels = c("G1", "G3"))); meta13 <- tr[sel13]
msg("Desarrollo G1/G3: %d tumores (G1 = %d, G3 = %d); %d genes", ncol(X13), sum(y13 == "G1"), sum(y13 == "G3"), nrow(X13))

baselines <- list(
  GGI        = list(genes = ggi$symbol_current, dirs = ggi$direction),
  Prolif11   = list(genes = prolif11, dirs = rep(1, length(prolif11))),
  Ivshina18  = list(genes = ivs$symbol_current, dirs = ivs$direction),
  MKI67      = list(genes = "MKI67", dirs = 1))
for (b in names(baselines)) msg("Modelo base %s: %d de %d genes presentes", b, length(intersect(baselines[[b]]$genes, rownames(X13))), length(baselines[[b]]$genes))
baselines <- baselines[sapply(baselines, function(b) length(intersect(b$genes, rownames(X13))) > 0)]

# Validación cruzada anidada
set.seed(SEED)
folds <- createMultiFolds(y13, k = PAR$outer_folds, times = PAR$outer_repeats)  # índices de entrenamiento
res_list <- list(); sel_list <- list(); pred_list <- list()
t0 <- Sys.time()
for (f in names(folds)) {
  i_tr <- folds[[f]]; i_te <- setdiff(seq_along(y13), i_tr)
  # Prefiltrado y estandarización
  g_keep <- prefilter_var(X13[, i_tr], PAR$prefilter_genes)
  ctr <- rowMeans(X13[g_keep, i_tr]); scl <- rowSds(X13[g_keep, i_tr])
  Ztr <- t(zscore_genes(X13[g_keep, i_tr], ctr, scl)); Zte <- t(zscore_genes(X13[g_keep, i_te], ctr, scl))
  ytr <- y13[i_tr]; yte <- y13[i_te]
  seed_f <- SEED + which(names(folds) == f)
  preds <- list()
  # LASSO, elastic net y random forest
  for (a in PAR$alphas) {
    nm <- if (a == 1) "LASSO" else sprintf("ElasticNet_a%.1f", a)
    fit <- fit_glmnet_sel(Ztr, ytr, alpha = a, pmax = PAR$max_genes, nfolds = PAR$inner_folds, seed = seed_f)
    preds[[nm]] <- predict_glmnet(fit, Zte)
    sel_list[[length(sel_list) + 1]] <- data.table(fold = f, modelo = nm, gene = fit$genes)
  }
  fit_rf <- fit_rf_sel(Ztr, ytr, k = PAR$max_genes, num.trees = PAR$rf_trees, seed = seed_f, threads = PAR$n_cores)
  preds[["RandomForest_top50"]] <- predict_rf(fit_rf, Zte)
  sel_list[[length(sel_list) + 1]] <- data.table(fold = f, modelo = "RandomForest_top50", gene = fit_rf$genes)
  # Modelos base
  Zte_full <- zscore_genes(X13[, i_te], rowMeans(X13[, i_tr]), rowSds(X13[, i_tr]))
  Ztr_full <- zscore_genes(X13[, i_tr], rowMeans(X13[, i_tr]), rowSds(X13[, i_tr]))
  for (b in names(baselines)) {
    s_tr <- signature_score(Ztr_full, baselines[[b]]$genes, baselines[[b]]$dirs)
    s_te <- signature_score(Zte_full, baselines[[b]]$genes, baselines[[b]]$dirs)
    thr <- youden_threshold(ytr, s_tr)
    preds[[b]] <- plogis(s_te - thr)
  }
  # Métricas en la partición de test
  for (m in names(preds)) {
    r <- eval_metrics(yte, preds[[m]]); r[, `:=`(fold = f, modelo = m, estrato = "Todos")]
    r_er <- eval_metrics(yte[meta13$er[i_te] %in% "ER+"], preds[[m]][meta13$er[i_te] %in% "ER+"]); r_er[, `:=`(fold = f, modelo = m, estrato = "ER+")]
    res_list[[length(res_list) + 1]] <- rbind(r, r_er, fill = TRUE)
    pred_list[[length(pred_list) + 1]] <- data.table(fold = f, modelo = m, sample_id = colnames(X13)[i_te], y = as.character(yte), p = preds[[m]])
  }
  msg("Partición %s terminada (%.1f min acumulados)", f, as.numeric(difftime(Sys.time(), t0, units = "mins")))
}
res <- rbindlist(res_list, fill = TRUE); sels <- rbindlist(sel_list); preds_cv <- rbindlist(pred_list)
fwrite(res, file.path(DIR$tab, "05_cv_anidada_metricas_por_particion.csv"))
fwrite(sels, file.path(DIR$tab, "05_cv_anidada_genes_seleccionados_por_particion.csv"))
saveRDS(preds_cv, file.path(DIR$obj, "05_cv_predicciones.rds"))

# Resumen
n_sel <- sels[, .(n_genes = .N), by = .(fold, modelo)]
res <- merge(res, n_sel, by = c("fold", "modelo"), all.x = TRUE)
summ <- res[, .(AUC = mean(AUC), AUC_sd = sd(AUC), AUC_PR = mean(AUC_PR), AUC_PR_sd = sd(AUC_PR), bal_acc = mean(bal_acc), bal_acc_sd = sd(bal_acc),
                sens = mean(sens), spec = mean(spec), F1 = mean(F1, na.rm = TRUE), brier = mean(brier), n_genes = mean(n_genes), n_genes_sd = sd(n_genes)),
            by = .(modelo, estrato)][order(estrato, -AUC)]
print(summ, digits = 3); save_table(summ, "05_cv_anidada_resumen")

ordm <- c("LASSO", "ElasticNet_a0.5", "RandomForest_top50", "GGI", "Prolif11", "Ivshina18", "MKI67")
long <- melt(res[estrato == "Todos", .(fold, modelo, AUC, AUC_PR, bal_acc)], id.vars = c("fold", "modelo"))
long[, modelo := factor(modelo, levels = ordm)]
long[, variable := factor(variable, levels = c("AUC", "AUC_PR", "bal_acc"), labels = c("AUC-ROC", "AUC-PR", "Exactitud balanceada"))]
p <- ggplot(long, aes(modelo, value, fill = modelo %in% ordm[1:3])) + geom_boxplot(outlier.size = .7) + facet_wrap(~variable, scales = "free_y") +
  scale_fill_manual(values = c(`TRUE` = "#7570b3", `FALSE` = "grey75"), labels = c("Modelo base", "Con selección de genes"), name = NULL) +
  theme_minimal(base_size = 10) + theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "bottom") +
  labs(title = "Validación cruzada anidada (5 x 2) en el desarrollo: G1 frente a G3", x = NULL, y = NULL)
save_fig(p, "05_cv_anidada_metricas", width = 9, height = 4.2)

# Estabilidad entre particiones
freq <- sels[, .(frecuencia = .N / length(folds)), by = .(modelo, gene)][order(modelo, -frecuencia)]
save_table(freq, "05_cv_frecuencia_seleccion_por_modelo")
pair_j <- rbindlist(lapply(unique(sels$modelo), function(m) {
  L <- split(sels[modelo == m]$gene, sels[modelo == m]$fold); cmb <- combn(names(L), 2)
  data.table(modelo = m, jaccard_medio_entre_particiones = mean(apply(cmb, 2, function(z) jaccard(L[[z[1]]], L[[z[2]]]))))
}))
print(pair_j); save_table(pair_j, "05_cv_jaccard_entre_particiones")

# Modelos finales
msg("Ajustando modelos finales sobre todo el conjunto de desarrollo G1/G3")
g_keep <- prefilter_var(X13, PAR$prefilter_genes)
ctr <- rowMeans(X13[g_keep, ]); scl <- rowSds(X13[g_keep, ])
Zall <- t(zscore_genes(X13[g_keep, ], ctr, scl))
final <- list()
for (a in PAR$alphas) {
  nm <- if (a == 1) "LASSO" else sprintf("ElasticNet_a%.1f", a)
  final[[nm]] <- fit_glmnet_sel(Zall, y13, alpha = a, pmax = PAR$max_genes, nfolds = PAR$inner_folds, seed = SEED)
}
final[["RandomForest_top50"]] <- fit_rf_sel(Zall, y13, k = PAR$max_genes, num.trees = PAR$rf_trees, seed = SEED, threads = PAR$n_cores)
# Elastic net con ER sin penalizar
er_num <- as.numeric(meta13$er == "ER+"); er_num[is.na(er_num)] <- mean(er_num, na.rm = TRUE)
Zall_er <- cbind(Zall, ER = er_num)
final[["ElasticNet_a0.5_ajustadoER"]] <- fit_glmnet_sel(Zall_er, y13, alpha = 0.5, pmax = PAR$max_genes + 1, nfolds = PAR$inner_folds, seed = SEED,
                                                       penalty.factor = c(rep(1, ncol(Zall)), 0))
final_genes <- rbindlist(lapply(names(final), function(m) data.table(modelo = m, gene = setdiff(final[[m]]$genes, "ER"))))
final_genes <- merge(final_genes, limma_tt[contraste == "G3_G1", .(gene, logFC_G3_G1 = logFC, FDR_G3_G1 = adj.P.Val)], by = "gene", all.x = TRUE)
save_table(final_genes[order(modelo, FDR_G3_G1)], "05_modelos_finales_genes")
saveRDS(list(final = final, prefilter_genes = g_keep, center = ctr, scale = scl, y = y13, samples = colnames(X13)), file.path(DIR$obj, "05_modelos_finales.rds"))

# Jaccard con limma
lim <- limma_tt[contraste == "G3_G1"][order(adj.P.Val)]
deg_strict <- lim[adj.P.Val < PAR$fdr_thr & abs(logFC) > PAR$lfc_thr]$gene
jac <- rbindlist(lapply(names(final), function(m) {
  g <- setdiff(final[[m]]$genes, "ER"); k <- length(g)
  data.table(modelo = m, n_genes = k,
             jaccard_top_k_limma = jaccard(g, lim$gene[seq_len(k)]),
             jaccard_top50_limma = jaccard(g, lim$gene[1:50]),
             jaccard_top200_limma = jaccard(g, lim$gene[1:200]),
             prop_en_DEG_estrictos = mean(g %in% deg_strict),
             prop_en_FDR005 = mean(g %in% lim[adj.P.Val < .05]$gene),
             p_hipergeom_top200 = phyper(length(intersect(g, lim$gene[1:200])) - 1, 200, nrow(lim) - 200, k, lower.tail = FALSE))
}))
# Jaccard entre modelos
mods <- c("LASSO", "ElasticNet_a0.5", "RandomForest_top50")
jm <- outer(mods, mods, Vectorize(function(a, b) jaccard(final[[a]]$genes, final[[b]]$genes)))
dimnames(jm) <- list(mods, mods)
print(jac, digits = 3); save_table(jac, "05_jaccard_modelos_vs_limma"); save_table(data.table(modelo = mods, jm), "05_jaccard_entre_modelos")

# Genes seleccionados en el volcano
vd <- copy(lim)[, seleccionado := fifelse(gene %in% final$ElasticNet_a0.5$genes, "Elastic net", fifelse(gene %in% final$LASSO$genes, "LASSO", fifelse(gene %in% final$RandomForest_top50$genes, "Random forest", "No")))]
p <- ggplot(vd, aes(logFC, -log10(P.Value))) + geom_point(colour = "grey80", size = .6) +
  geom_point(data = vd[seleccionado != "No"], aes(colour = seleccionado), size = 1.6) +
  scale_colour_manual(values = c("Elastic net" = "#d95f02", "LASSO" = "#7570b3", "Random forest" = "#1b9e77")) + theme_minimal(base_size = 10) +
  labs(title = "Genes seleccionados por los modelos finales sobre el contraste G3 - G1 de limma", x = "log2 FC (G3 - G1)", y = "-log10 p", colour = NULL) + theme(legend.position = "bottom")
save_fig(p, "05_genes_seleccionados_sobre_volcano", width = 6.5, height = 5)

msg("05_ml_seleccion.R terminado en %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins")))

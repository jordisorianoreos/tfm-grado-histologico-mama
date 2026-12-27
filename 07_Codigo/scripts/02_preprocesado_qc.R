# 02_preprocesado_qc.R
# Partición, filtrado de genes y control de calidad

cfg <- c("00_config.R", "07_Codigo/scripts/00_config.R", "scripts/00_config.R")
source(cfg[file.exists(cfg)][1])
suppressPackageStartupMessages({ library(caret); library(AnnotationDbi); library(org.Hs.eg.db); library(preprocessCore); library(ggplot2) })
set.seed(SEED)

clin_mb <- readRDS(file.path(DIR$processed, "metabric_clinical.rds"))
expr_mb <- readRDS(file.path(DIR$processed, "metabric_expr_log2.rds"))
annot_mb <- readRDS(file.path(DIR$processed, "metabric_gene_annot.rds"))
clin_sb <- readRDS(file.path(DIR$processed, "scanb_clinical.rds"))
expr_sb <- readRDS(file.path(DIR$processed, "scanb_expr_log2.rds"))

# Selección de muestras
flujo <- list()
flujo[["METABRIC: pacientes en cBioPortal"]] <- nrow(clin_mb)
mb <- clin_mb[has_expr == TRUE]
flujo[["METABRIC: con perfil de expresión"]] <- nrow(mb)
mb <- mb[!is.na(grade)]
flujo[["METABRIC: con grado histológico (cohorte analizada)"]] <- nrow(mb)
stopifnot(all(mb$sample_id %in% colnames(expr_mb)))
expr_mb <- expr_mb[, mb$sample_id]

flujo[["SCAN-B: perfiles en GSE96058 (incl. réplicas)"]] <- 3409L
flujo[["SCAN-B: tumores únicos con expresión"]] <- nrow(clin_sb)
sb <- clin_sb[!is.na(grade)]
flujo[["SCAN-B: con grado histológico (validación externa)"]] <- nrow(sb)
expr_sb <- expr_sb[, sb$sample_id]

# Partición 70/30 por grado
set.seed(SEED)
idx_train <- createDataPartition(mb$grade, p = PAR$train_frac, list = FALSE)[, 1]
mb[, split := "test"]; mb[idx_train, split := "train"]
split_tab <- mb[, .N, by = .(split, grade)][order(split, grade)]
print(dcast(split_tab, grade ~ split, value.var = "N"))
flujo[["METABRIC: desarrollo (train)"]] <- sum(mb$split == "train")
flujo[["METABRIC: test interno"]]       <- sum(mb$split == "test")
fwrite(mb[, .(sample_id, grade, split)], file.path(DIR$processed, "metabric_split.csv"))

tr_ids <- mb[split == "train", sample_id]; te_ids <- mb[split == "test", sample_id]
X_tr <- expr_mb[, tr_ids]; X_te <- expr_mb[, te_ids]

# Genes comunes (Entrez)
msg("Armonizando símbolos de genes (METABRIC <-> SCAN-B) a través de Entrez (org.Hs.eg.db)")
# METABRIC: completar los Entrez que faltan
annot_mb <- annot_mb[match(rownames(expr_mb), symbol)]
miss <- is.na(annot_mb$entrez)
if (any(miss)) {
  m1 <- suppressMessages(mapIds(org.Hs.eg.db, keys = annot_mb$symbol[miss], column = "ENTREZID", keytype = "SYMBOL", multiVals = "first"))
  annot_mb$entrez[miss] <- suppressWarnings(as.integer(m1))
}
# SCAN-B: buscar por símbolo y luego por alias
sb_sym <- rownames(expr_sb)
e1 <- suppressMessages(mapIds(org.Hs.eg.db, keys = sb_sym, column = "ENTREZID", keytype = "SYMBOL", multiVals = "first"))
need <- is.na(e1)
e2 <- suppressMessages(mapIds(org.Hs.eg.db, keys = sb_sym[need], column = "ENTREZID", keytype = "ALIAS", multiVals = "first"))
e1[need] <- e2
annot_sb <- data.table(symbol_scanb = sb_sym, entrez = suppressWarnings(as.integer(e1)))
msg("SCAN-B: %d de %d símbolos mapeados a Entrez (%d por alias)", sum(!is.na(annot_sb$entrez)), nrow(annot_sb), sum(!is.na(e2)))

# Un gen por Entrez
keep_mb <- !is.na(annot_mb$entrez)
rv_tr <- rowVars(X_tr, na.rm = TRUE)
ord <- order(annot_mb$entrez, -rv_tr); dup <- duplicated(annot_mb$entrez[ord]); sel_mb <- ord[!dup & keep_mb[ord]]
keep_sb <- !is.na(annot_sb$entrez)
rv_sb <- rowVars(expr_sb, na.rm = TRUE)
ord2 <- order(annot_sb$entrez, -rv_sb); dup2 <- duplicated(annot_sb$entrez[ord2]); sel_sb <- ord2[!dup2 & keep_sb[ord2]]
common <- intersect(annot_mb$entrez[sel_mb], annot_sb$entrez[sel_sb])
msg("Genes con Entrez: METABRIC %d, SCAN-B %d, comunes %d", length(sel_mb), length(sel_sb), length(common))

i_mb <- sel_mb[match(common, annot_mb$entrez[sel_mb])]
i_sb <- sel_sb[match(common, annot_sb$entrez[sel_sb])]
genes <- data.table(entrez = common, symbol = annot_mb$symbol[i_mb], symbol_scanb = annot_sb$symbol_scanb[i_sb])
X_tr <- X_tr[i_mb, ]; X_te <- X_te[i_mb, ]; X_sb <- expr_sb[i_sb, ]
rownames(X_tr) <- rownames(X_te) <- rownames(X_sb) <- genes$symbol
rm(expr_mb, expr_sb); gc()

# Filtrado de genes, solo con train
n_before <- nrow(X_tr)
# Quitar genes con más del 5 % de NA e imputar el resto con la mediana
na_frac <- rowMeans(is.na(X_tr))
keep_na <- na_frac <= 0.05
msg("Filtro NA: se eliminan %d genes con > 5 %% de valores perdidos", sum(!keep_na))
X_tr <- X_tr[keep_na, ]; X_te <- X_te[keep_na, ]; X_sb <- X_sb[keep_na, ]; genes <- genes[keep_na]
med_tr <- rowMedians(X_tr, na.rm = TRUE)
impute_rows <- function(x, med) { idx <- which(is.na(x), arr.ind = TRUE); if (nrow(idx)) x[idx] <- med[idx[, 1]]; x }
X_tr <- impute_rows(X_tr, med_tr); X_te <- impute_rows(X_te, med_tr)
X_sb <- impute_rows(X_sb, rowMedians(X_sb, na.rm = TRUE))

# Quitar el 25 % de genes con menos varianza
rv <- rowVars(X_tr)
thr <- quantile(rv, PAR$var_quantile)
keep_var <- rv > thr
msg("Filtro de varianza (cuantil %.2f, umbral %.3f): se eliminan %d genes", PAR$var_quantile, thr, sum(!keep_var))
X_tr <- X_tr[keep_var, ]; X_te <- X_te[keep_var, ]; X_sb <- X_sb[keep_var, ]; genes <- genes[keep_var]
genes[, `:=`(var_train = rv[keep_var], mean_train = rowMeans(X_tr))]
msg("Genes finales: %d (de %d comunes)", nrow(X_tr), n_before)
flujo[["Genes: METABRIC (símbolos únicos)"]] <- length(sel_mb)
flujo[["Genes: comunes con SCAN-B (Entrez)"]] <- length(common)
flujo[["Genes: tras filtros de NA y varianza (analizados)"]] <- nrow(X_tr)

# Estandarización
# Test: con la media y la desviación del train
# SCAN-B: dentro de su cohorte y, aparte, por cuantiles
sc <- list(center = rowMeans(X_tr), scale = rowSds(X_tr))
Z_tr <- zscore_genes(X_tr, sc$center, sc$scale)
Z_te <- zscore_genes(X_te, sc$center, sc$scale)
Z_sb <- zscore_genes(X_sb)
target <- as.numeric(X_tr)
X_sb_qn <- normalize.quantiles.use.target(X_sb, target = sample(target, min(length(target), 5e5)))
dimnames(X_sb_qn) <- dimnames(X_sb)
Z_sb_qn <- zscore_genes(X_sb_qn, sc$center, sc$scale)

# Control de calidad
qc <- rbind(
  data.table(cohort = "METABRIC train", sample_id = colnames(X_tr), mean = colMeans(X_tr), sd = colSds(X_tr), iqr = colIQRs(X_tr)),
  data.table(cohort = "METABRIC test",  sample_id = colnames(X_te), mean = colMeans(X_te), sd = colSds(X_te), iqr = colIQRs(X_te)),
  data.table(cohort = "SCAN-B",         sample_id = colnames(X_sb), mean = colMeans(X_sb), sd = colSds(X_sb), iqr = colIQRs(X_sb)))
qc[, z_mean := (mean - median(mean)) / mad(mean), by = cohort]
outliers <- qc[abs(z_mean) > 5]
msg("QC de muestras: %d muestras con intensidad media atípica (|z robusto| > 5); se conservan y se documentan", nrow(outliers))
save_table(qc, "02_qc_muestras")
# PCA del train
top <- order(rowVars(Z_tr), decreasing = TRUE)[1:2000]
pca <- prcomp(t(Z_tr[top, ]), center = FALSE, scale. = FALSE)
pc <- data.table(sample_id = colnames(Z_tr), PC1 = pca$x[, 1], PC2 = pca$x[, 2])
pc <- merge(pc, mb[, .(sample_id, grade, cohort)], by = "sample_id")
pc[, out := abs(PC1 - median(PC1)) / mad(PC1) > 5 | abs(PC2 - median(PC2)) / mad(PC2) > 5]
msg("QC PCA train: %d muestras a > 5 MAD en PC1 o PC2", sum(pc$out))
p <- ggplot(pc, aes(PC1, PC2, colour = grade)) + geom_point(alpha = .6, size = 1.3) +
  scale_colour_manual(values = COL_GRADE) + theme_minimal(base_size = 11) +
  labs(title = "QC: PCA del conjunto de desarrollo (2.000 genes más variables)",
       x = sprintf("PC1 (%.1f %%)", 100 * summary(pca)$importance[2, 1]),
       y = sprintf("PC2 (%.1f %%)", 100 * summary(pca)$importance[2, 2]), colour = "Grado")
save_fig(p, "02_qc_pca_train")
# Distribución de la expresión por cohorte
set.seed(SEED)
dens <- rbind(data.table(cohort = "METABRIC (log2 intensidad)", value = sample(as.numeric(X_tr), 2e5)),
              data.table(cohort = "SCAN-B (log2 FPKM+0,1)", value = sample(as.numeric(X_sb), 2e5)))
p <- ggplot(dens, aes(value, fill = cohort)) + geom_density(alpha = .5) + theme_minimal(base_size = 11) +
  labs(title = "Distribución de los valores de expresión por cohorte", x = "Expresión (escala log2)", y = "Densidad", fill = NULL) +
  theme(legend.position = "bottom")
save_fig(p, "02_distribucion_expresion_cohortes", width = 6, height = 4)

# Guardar
saveRDS(X_tr, file.path(DIR$processed, "expr_train.rds")); saveRDS(X_te, file.path(DIR$processed, "expr_test.rds")); saveRDS(X_sb, file.path(DIR$processed, "expr_scanb.rds"))
saveRDS(Z_tr, file.path(DIR$processed, "z_train.rds"));    saveRDS(Z_te, file.path(DIR$processed, "z_test.rds"));    saveRDS(Z_sb, file.path(DIR$processed, "z_scanb.rds"))
saveRDS(Z_sb_qn, file.path(DIR$processed, "z_scanb_qn.rds")); saveRDS(sc, file.path(DIR$processed, "scale_params_train.rds"))
saveRDS(mb, file.path(DIR$processed, "metabric_clinical_analizada.rds")); saveRDS(sb, file.path(DIR$processed, "scanb_clinical_analizada.rds"))
fwrite(genes, file.path(DIR$processed, "genes_final.csv"))
flujo_dt <- data.table(paso = names(flujo), n = unlist(flujo)); save_table(flujo_dt, "02_flujo_muestras"); print(flujo_dt)
save_table(dcast(split_tab, grade ~ split, value.var = "N"), "02_particion_por_grado")
msg("02_preprocesado_qc.R terminado")

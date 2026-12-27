# 04_limma.R
# Expresión diferencial entre grados

cfg <- c("00_config.R", "07_Codigo/scripts/00_config.R", "scripts/00_config.R")
source(cfg[file.exists(cfg)][1])
suppressPackageStartupMessages({ library(limma); library(ggplot2); library(ggrepel); library(pheatmap) })
set.seed(SEED)

mb <- readRDS(file.path(DIR$processed, "metabric_clinical_analizada.rds"))
X_tr <- readRDS(file.path(DIR$processed, "expr_train.rds"))
tr <- mb[split == "train"][match(colnames(X_tr), sample_id)]
stopifnot(identical(tr$sample_id, colnames(X_tr)))

# ER por IHC o, si falta, por expresión
tr[, er := er_ihc]; tr[is.na(er), er := er_status]
ok <- !is.na(tr$er) & !is.na(tr$cohort)
msg("limma: %d muestras de desarrollo; %d con ER y cohorte conocidos entran en el modelo ajustado", nrow(tr), sum(ok))
d <- tr[ok]; X <- X_tr[, ok]
d[, `:=`(grade = droplevels(grade), er = factor(er, levels = c("ER-", "ER+")), cohort = droplevels(factor(cohort)))]

# Modelo ajustado por ER y cohorte
design <- model.matrix(~ 0 + grade + er + cohort, data = d)
colnames(design) <- make.names(colnames(design))
fit <- lmFit(X, design)
cm <- makeContrasts(G3_G1 = gradeG3 - gradeG1, G2_G1 = gradeG2 - gradeG1, G3_G2 = gradeG3 - gradeG2, levels = design)
fit2 <- eBayes(contrasts.fit(fit, cm), trend = TRUE, robust = TRUE)

tt <- lapply(colnames(cm), function(k) {
  t <- topTable(fit2, coef = k, number = Inf, sort.by = "P")
  data.table(gene = rownames(t), contraste = k, t)[, .(gene, contraste, logFC, AveExpr, t, P.Value, adj.P.Val, B)]
})
tt <- rbindlist(tt)
fwrite(tt, file.path(DIR$tab, "04_limma_resultados_completos.csv"))
for (k in colnames(cm)) save_table(tt[contraste == k][order(adj.P.Val)][1:200], paste0("04_limma_top200_", k))

# Resumen por contraste
resumen <- tt[, .(
  FDR_0.05               = sum(adj.P.Val < PAR$fdr_thr),
  FDR_0.05_up            = sum(adj.P.Val < PAR$fdr_thr & logFC > 0),
  FDR_0.05_down          = sum(adj.P.Val < PAR$fdr_thr & logFC < 0),
  FDR_0.05_logFC_0.5     = sum(adj.P.Val < PAR$fdr_thr & abs(logFC) > PAR$lfc_thr),
  FDR_0.05_logFC_1       = sum(adj.P.Val < PAR$fdr_thr & abs(logFC) > 1),
  genes_analizados       = .N), by = contraste]
print(resumen); save_table(resumen, "04_limma_resumen_contrastes")

# Modelo sin ajustar
design0 <- model.matrix(~ 0 + grade, data = d); colnames(design0) <- make.names(colnames(design0))
fit0 <- eBayes(contrasts.fit(lmFit(X, design0), makeContrasts(G3_G1 = gradeG3 - gradeG1, levels = design0)), trend = TRUE, robust = TRUE)
t0 <- topTable(fit0, coef = "G3_G1", number = Inf, sort.by = "none"); t1 <- topTable(fit2, coef = "G3_G1", number = Inf, sort.by = "none")
comp <- data.table(gene = rownames(t0), logFC_sin_ajuste = t0$logFC, logFC_ajustado = t1[rownames(t0), "logFC"],
                   FDR_sin_ajuste = t0$adj.P.Val, FDR_ajustado = t1[rownames(t0), "adj.P.Val"])
comp_res <- data.table(
  DEG_sin_ajuste = sum(comp$FDR_sin_ajuste < .05 & abs(comp$logFC_sin_ajuste) > PAR$lfc_thr),
  DEG_ajustado   = sum(comp$FDR_ajustado < .05 & abs(comp$logFC_ajustado) > PAR$lfc_thr),
  comunes        = sum(comp$FDR_sin_ajuste < .05 & abs(comp$logFC_sin_ajuste) > PAR$lfc_thr & comp$FDR_ajustado < .05 & abs(comp$logFC_ajustado) > PAR$lfc_thr),
  cor_logFC      = cor(comp$logFC_sin_ajuste, comp$logFC_ajustado))
print(comp_res); save_table(comp_res, "04_limma_efecto_ajuste_ER_cohorte")
# Genes que pierden significación al ajustar
perdidos <- comp[FDR_sin_ajuste < .05 & abs(logFC_sin_ajuste) > PAR$lfc_thr & !(FDR_ajustado < .05 & abs(logFC_ajustado) > PAR$lfc_thr)][order(FDR_sin_ajuste)]
save_table(perdidos, "04_limma_genes_que_pierden_significacion_al_ajustar")

# Solo ER+
dp <- d[er == "ER+"]; Xp <- X[, d$er == "ER+"]
designp <- model.matrix(~ 0 + grade + cohort, data = dp); colnames(designp) <- make.names(colnames(designp))
fitp <- eBayes(contrasts.fit(lmFit(Xp, designp), makeContrasts(G3_G1 = gradeG3 - gradeG1, levels = designp)), trend = TRUE, robust = TRUE)
tp <- topTable(fitp, coef = "G3_G1", number = Inf, sort.by = "P")
tp <- data.table(gene = rownames(tp), tp)
save_table(tp[1:200], "04_limma_top200_G3_G1_solo_ERpos")
ov <- data.table(n_ERpos = nrow(dp), DEG_ERpos = sum(tp$adj.P.Val < .05 & abs(tp$logFC) > PAR$lfc_thr),
                 jaccard_top100_vs_ajustado = jaccard(tp$gene[1:100], tt[contraste == "G3_G1"][order(adj.P.Val)]$gene[1:100]),
                 cor_t_ERpos_vs_ajustado = cor(tp[match(rownames(t1), gene)]$t, t1$t))
print(ov); save_table(ov, "04_limma_sensibilidad_ERpos")

# Figuras
volcano <- function(k, n_lab = 12) {
  z <- tt[contraste == k]
  z[, estado := fifelse(adj.P.Val < PAR$fdr_thr & logFC > PAR$lfc_thr, "Sobreexpresado",
               fifelse(adj.P.Val < PAR$fdr_thr & logFC < -PAR$lfc_thr, "Infraexpresado", "No significativo"))]
  labs_dt <- rbind(z[estado == "Sobreexpresado"][order(P.Value)][1:n_lab], z[estado == "Infraexpresado"][order(P.Value)][1:n_lab])
  ggplot(z, aes(logFC, -log10(P.Value), colour = estado)) + geom_point(alpha = .5, size = .8) +
    geom_text_repel(data = labs_dt, aes(label = gene), size = 2.6, max.overlaps = 30, colour = "black") +
    scale_colour_manual(values = c("Sobreexpresado" = "#d95f02", "Infraexpresado" = "#1b9e77", "No significativo" = "grey70")) +
    geom_vline(xintercept = c(-PAR$lfc_thr, PAR$lfc_thr), linetype = 2, colour = "grey40") +
    theme_minimal(base_size = 10) + theme(legend.position = "bottom") +
    labs(title = sprintf("Contraste %s (ajustado por ER y cohorte)", sub("_", " - ", k)), x = "log2 FC", y = "-log10 p", colour = NULL)
}
save_fig(volcano("G3_G1"), "04_volcano_G3_G1", width = 6.5, height = 5.5)
save_fig(volcano("G2_G1"), "04_volcano_G2_G1", width = 6.5, height = 5.5)
save_fig(volcano("G3_G2"), "04_volcano_G3_G2", width = 6.5, height = 5.5)

# Venn
sig <- decideTests(fit2, p.value = PAR$fdr_thr, lfc = PAR$lfc_thr)
png(file.path(DIR$fig, "04_venn_contrastes.png"), width = 1800, height = 1500, res = 300)
vennDiagram(sig, include = c("up", "down"), show.include = FALSE, counts.col = c("#d95f02", "#1b9e77"), circle.col = c("#7570b3", "#e7298a", "#66a61e"),
            names = c("G3 - G1", "G2 - G1", "G3 - G2"), cex = c(1, .8, .7), main = "Genes diferenciales (FDR < 0.05; |log2FC| > 0.5)")
legend(-3.05, -1.75, legend = c("Sobreexpresados", "Infraexpresados"), x.intersp = 0, text.col = c("#d95f02", "#1b9e77"), bty = "n", cex = .8)
dev.off()
save_table(data.table(gene = rownames(sig), as.data.frame(unclass(sig))), "04_limma_decideTests")

# Heatmap, 50 primeros genes
top50 <- tt[contraste == "G3_G1"][order(adj.P.Val)]$gene[1:50]
ordc <- order(d$grade)
ann <- data.frame(Grado = d$grade[ordc], ER = d$er[ordc], row.names = d$sample_id[ordc])
M <- t(scale(t(X[top50, ordc])))
M[M > 3] <- 3; M[M < -3] <- -3
png(file.path(DIR$fig, "04_heatmap_top50_G3_G1.png"), width = 2400, height = 2000, res = 300)
pheatmap(M, cluster_cols = FALSE, show_colnames = FALSE, annotation_col = ann, fontsize_row = 5,
         annotation_colors = list(Grado = COL_GRADE, ER = c("ER-" = "grey30", "ER+" = "grey80")),
         color = colorRampPalette(c("#2166ac", "white", "#b2182b"))(51), main = "50 genes más significativos (G3 - G1), desarrollo")
dev.off()

# Histograma de p-valores
p <- ggplot(tt, aes(P.Value)) + geom_histogram(bins = 50, fill = "grey60") + facet_wrap(~contraste) + theme_minimal(base_size = 10) +
  labs(title = "Distribución de p-valores por contraste", x = "p", y = "Genes")
save_fig(p, "04_histograma_pvalores", width = 8, height = 3)

# Guardar
saveRDS(list(fit2 = fit2, design = design, contrasts = cm, samples = d$sample_id), file.path(DIR$obj, "04_limma_fit.rds"))
msg("04_limma.R terminado")

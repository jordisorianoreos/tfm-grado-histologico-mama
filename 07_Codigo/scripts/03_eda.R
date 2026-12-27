# 03_eda.R
# Análisis exploratorio

cfg <- c("00_config.R", "07_Codigo/scripts/00_config.R", "scripts/00_config.R")
source(cfg[file.exists(cfg)][1])
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
set.seed(SEED)

mb <- readRDS(file.path(DIR$processed, "metabric_clinical_analizada.rds"))
sb <- readRDS(file.path(DIR$processed, "scanb_clinical_analizada.rds"))
Z_tr <- readRDS(file.path(DIR$processed, "z_train.rds"))
X_tr <- readRDS(file.path(DIR$processed, "expr_train.rds"))
X_sb <- readRDS(file.path(DIR$processed, "expr_scanb.rds"))
Z_sb <- readRDS(file.path(DIR$processed, "z_scanb.rds"))

# Tabla descriptiva por grado
fmt_med <- function(x) sprintf("%.1f (%.1f-%.1f)", median(x, na.rm = TRUE), quantile(x, .25, na.rm = TRUE), quantile(x, .75, na.rm = TRUE))
fmt_pct <- function(x, lev) { n <- sum(x == lev, na.rm = TRUE); sprintf("%d (%.1f %%)", n, 100 * n / sum(!is.na(x))) }
desc_block <- function(d, label) {
  byg <- split(d, d$grade)
  row <- function(name, f) data.table(Variable = name, G1 = f(byg$G1), G2 = f(byg$G2), G3 = f(byg$G3), Total = f(d))
  out <- rbind(
    row("n", function(z) as.character(nrow(z))),
    row("Edad al diagnóstico, mediana (RIC)", function(z) fmt_med(z$age)),
    row("Tamaño tumoral (mm), mediana (RIC)", function(z) fmt_med(z$tumor_size)),
    row("ER positivo, n (%)", function(z) fmt_pct(z$er_status, "ER+")),
    row("HER2 positivo, n (%)", function(z) fmt_pct(z$her2_status, "HER2+")),
    row("PAM50 luminal A, n (%)", function(z) fmt_pct(z$pam50, "LumA")),
    row("PAM50 luminal B, n (%)", function(z) fmt_pct(z$pam50, "LumB")),
    row("PAM50 HER2-enriquecido, n (%)", function(z) fmt_pct(z$pam50, "Her2")),
    row("PAM50 basal, n (%)", function(z) fmt_pct(z$pam50, "Basal")),
    row("Seguimiento (meses), mediana (RIC)", function(z) fmt_med(z$os_months)),
    row("Muertes (cualquier causa), n (%)", function(z) fmt_pct(z$os_event, 1)))
  out[, Cohorte := label]; out
}
mb2 <- copy(mb); mb2[is.na(er_status), er_status := er_ihc]  # si falta, se usa la IHC
tab_mb <- desc_block(mb2, "METABRIC")
tab_sb <- desc_block(sb, "SCAN-B")
desc <- rbind(tab_mb, tab_sb)
save_table(desc, "03_tabla_descriptiva_por_grado")
print(desc)
# Ganglios y lotes
save_table(mb[, .N, by = .(cohort, grade)][order(cohort, grade)], "03_metabric_cohorte_por_grado")
save_table(sb[, .N, by = .(platform, grade)][order(platform, grade)], "03_scanb_plataforma_por_grado")

# Distribución del grado
gd <- rbind(mb[, .(Cohorte = "METABRIC", grade)], sb[, .(Cohorte = "SCAN-B", grade)])[, .N, by = .(Cohorte, grade)]
gd[, pct := 100 * N / sum(N), by = Cohorte]
p <- ggplot(gd, aes(grade, pct, fill = grade)) + geom_col() + facet_wrap(~Cohorte) +
  geom_text(aes(label = sprintf("%d\n(%.1f %%)", N, pct)), vjust = -0.2, size = 3) +
  scale_fill_manual(values = COL_GRADE, guide = "none") + ylim(0, 65) + theme_minimal(base_size = 11) +
  labs(title = "Distribución del grado histológico", x = NULL, y = "% de tumores")
save_fig(p, "03_distribucion_grado", width = 6, height = 3.8)

# PCA
top <- order(rowVars(Z_tr), decreasing = TRUE)[1:2000]
pca <- prcomp(t(Z_tr[top, ]), center = FALSE)
ve <- 100 * summary(pca)$importance[2, 1:10]
pc <- data.table(sample_id = colnames(Z_tr), pca$x[, 1:10])
pc <- merge(pc, mb2[, .(sample_id, grade, er_status, pam50, cohort, age)], by = "sample_id")
pc[, pam50 := factor(pam50, levels = c("LumA", "LumB", "Her2", "Basal", "Normal", "claudin-low", "NC"))]
lab <- function(i) sprintf("PC%d (%.1f %%)", i, ve[i])
base <- function(col, title, pal = NULL) {
  g <- ggplot(pc[!is.na(get(col))], aes(PC1, PC2, colour = .data[[col]])) + geom_point(alpha = .6, size = 1.1) +
    theme_minimal(base_size = 10) + labs(title = title, x = lab(1), y = lab(2), colour = NULL) + theme(legend.position = "bottom")
  if (!is.null(pal)) g <- g + scale_colour_manual(values = pal)
  g
}
p <- (base("grade", "Grado", COL_GRADE) | base("er_status", "Estado ER")) / (base("pam50", "Subtipo PAM50") | base("cohort", "Cohorte (lote) METABRIC"))
save_fig(p, "03_pca_train_covariables", width = 9, height = 8)

# R2 de cada PC con las covariables
assoc <- rbindlist(lapply(1:10, function(i) {
  rbindlist(lapply(c("grade", "er_status", "pam50", "cohort"), function(v) {
    d <- pc[!is.na(get(v))]; f <- as.formula(sprintf("PC%d ~ %s", i, v)); a <- anova(lm(f, d))
    data.table(PC = paste0("PC", i), var_explicada = ve[i], covariable = v, R2 = a$`Sum Sq`[1] / sum(a$`Sum Sq`), p = a$`Pr(>F)`[1])
  }))
}))
save_table(assoc, "03_pca_asociacion_covariables")
p <- ggplot(assoc, aes(PC, covariable, fill = R2)) + geom_tile() + geom_text(aes(label = sprintf("%.2f", R2)), size = 3) +
  scale_fill_gradient(low = "white", high = "#d95f02", limits = c(0, 1)) + theme_minimal(base_size = 10) +
  scale_x_discrete(limits = paste0("PC", 1:10)) + labs(title = "R² de cada componente explicado por las covariables (train)", x = NULL, y = NULL)
save_fig(p, "03_pca_asociacion_covariables", width = 7, height = 3)

# Marcadores por grado
markers <- intersect(c("MKI67", "AURKA", "TOP2A", "ESR1", "ERBB2", "FOXM1"), rownames(X_tr))
md <- rbindlist(lapply(markers, function(g) data.table(gene = g, sample_id = colnames(X_tr), expr = X_tr[g, ])))
md <- merge(md, mb[, .(sample_id, grade)], by = "sample_id")
p <- ggplot(md, aes(grade, expr, fill = grade)) + geom_boxplot(outlier.size = .5, width = .6) + facet_wrap(~gene, scales = "free_y") +
  scale_fill_manual(values = COL_GRADE, guide = "none") + theme_minimal(base_size = 10) +
  labs(title = "Genes marcadores por grado (METABRIC, desarrollo)", x = NULL, y = "log2 intensidad")
save_fig(p, "03_marcadores_por_grado", width = 7, height = 4.5)
kw <- md[, .(p_kruskal = kruskal.test(expr ~ grade)$p.value, mediana_G1 = median(expr[grade == "G1"]), mediana_G2 = median(expr[grade == "G2"]), mediana_G3 = median(expr[grade == "G3"])), by = gene]
save_table(kw, "03_marcadores_kruskal")

# Plataformas de SCAN-B
top_sb <- order(rowVars(Z_sb), decreasing = TRUE)[1:2000]
pca_sb <- prcomp(t(Z_sb[top_sb, ]), center = FALSE)
ve_sb <- 100 * summary(pca_sb)$importance[2, 1:5]
pcs <- data.table(sample_id = colnames(Z_sb), PC1 = pca_sb$x[, 1], PC2 = pca_sb$x[, 2])
pcs <- merge(pcs, sb[, .(sample_id, grade, platform, er_status)], by = "sample_id")
p1 <- ggplot(pcs, aes(PC1, PC2, colour = platform)) + geom_point(alpha = .5, size = 1) + theme_minimal(base_size = 10) +
  labs(title = "SCAN-B: plataforma de secuenciación", x = sprintf("PC1 (%.1f %%)", ve_sb[1]), y = sprintf("PC2 (%.1f %%)", ve_sb[2]), colour = NULL) + theme(legend.position = "bottom")
p2 <- ggplot(pcs, aes(PC1, PC2, colour = grade)) + geom_point(alpha = .5, size = 1) + scale_colour_manual(values = COL_GRADE) + theme_minimal(base_size = 10) +
  labs(title = "SCAN-B: grado", x = sprintf("PC1 (%.1f %%)", ve_sb[1]), y = sprintf("PC2 (%.1f %%)", ve_sb[2]), colour = NULL) + theme(legend.position = "bottom")
save_fig(p1 | p2, "03_pca_scanb", width = 9, height = 4.5)
a <- anova(lm(PC1 ~ platform, pcs)); a2 <- anova(lm(PC2 ~ platform, pcs))
save_table(data.table(PC = c("PC1", "PC2"), R2_plataforma = c(a$`Sum Sq`[1] / sum(a$`Sum Sq`), a2$`Sum Sq`[1] / sum(a2$`Sum Sq`))), "03_scanb_pca_plataforma")

# Medias por gen: METABRIC frente a SCAN-B
cm <- data.table(gene = rownames(X_tr), metabric = rowMeans(X_tr), scanb = rowMeans(X_sb))
rho <- cor(cm$metabric, cm$scanb, method = "spearman")
p <- ggplot(cm, aes(metabric, scanb)) + geom_bin2d(bins = 60) + theme_minimal(base_size = 10) + scale_fill_viridis_c() +
  labs(title = sprintf("Expresión media por gen: METABRIC frente a SCAN-B (rho de Spearman = %.2f)", rho), x = "METABRIC (log2 intensidad)", y = "SCAN-B (log2 FPKM)")
save_fig(p, "03_medias_por_gen_cohortes", width = 6, height = 4.5)
save_table(data.table(rho_spearman_medias = rho), "03_correlacion_medias_cohortes")

msg("03_eda.R terminado")

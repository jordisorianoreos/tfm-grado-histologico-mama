# 07_enriquecimiento.R
# Enriquecimiento y comparación con otras firmas

cfg <- c("00_config.R", "07_Codigo/scripts/00_config.R", "scripts/00_config.R")
source(cfg[file.exists(cfg)][1])
suppressPackageStartupMessages({ library(limma); library(ggplot2); library(patchwork) })

genes <- fread(file.path(DIR$processed, "genes_final.csv"))
sig_tab <- fread(file.path(DIR$tab, "06_firma_final_genes.csv"))
limma_tt <- fread(file.path(DIR$tab, "04_limma_resultados_completos.csv"))
lf <- readRDS(file.path(DIR$obj, "04_limma_fit.rds"))
scores <- readRDS(file.path(DIR$obj, "06_puntuaciones.rds"))
ggi <- fread(file.path(DIR$processed, "ggi_genefu.csv")); ivs <- fread(file.path(DIR$processed, "ivshina_pam18.csv"))
prolif11 <- readLines(file.path(DIR$processed, "prolif11_pam50.txt"))
X_tr <- readRDS(file.path(DIR$processed, "expr_train.rds"))

universe <- genes$symbol
sig <- sig_tab$gene
gs_files <- c(Hallmark = "msigdb_v7.5.1_hallmark", KEGG = "msigdb_v7.5.1_c2_kegg", Reactome = "msigdb_v7.5.1_c2_reactome", `GO:BP` = "msigdb_v7.5.1_c5_gobp")
gsets <- lapply(gs_files, function(f) read_gmt(file.path(DIR$processed, "genesets", paste0(f, ".gmt"))))

# ORA (test hipergeométrico)
ora <- function(query, universe, sets, min_size = 10, max_size = 500) {
  query <- intersect(query, universe); N <- length(universe); k <- length(query)
  sets <- lapply(sets, intersect, universe); sz <- lengths(sets); sets <- sets[sz >= min_size & sz <= max_size]
  res <- rbindlist(lapply(names(sets), function(s) {
    m <- length(sets[[s]]); x <- length(intersect(query, sets[[s]]))
    data.table(conjunto = s, tamano = m, solapamiento = x, esperado = k * m / N, ratio = (x / k) / (m / N),
               p = phyper(x - 1, m, N - m, k, lower.tail = FALSE), genes = paste(intersect(query, sets[[s]]), collapse = "/"))
  }))
  res[, FDR := p.adjust(p, "BH")]; res[order(p)]
}
lim <- limma_tt[contraste == "G3_G1"]
deg_up <- lim[adj.P.Val < PAR$fdr_thr & logFC > PAR$lfc_thr]$gene; deg_dn <- lim[adj.P.Val < PAR$fdr_thr & logFC < -PAR$lfc_thr]$gene
queries <- list(Firma = sig, `DEG G3>G1` = deg_up, `DEG G3<G1` = deg_dn)
ora_all <- rbindlist(lapply(names(queries), function(q) rbindlist(lapply(names(gsets), function(c) {
  r <- ora(queries[[q]], universe, gsets[[c]]); r[, `:=`(consulta = q, coleccion = c, n_consulta = length(intersect(queries[[q]], universe)))]; r }))))
setcolorder(ora_all, c("consulta", "coleccion"))
fwrite(ora_all, file.path(DIR$tab, "07_ora_completo.csv"))
save_table(ora_all[FDR < .05][order(consulta, coleccion, p)][, head(.SD, 15), by = .(consulta, coleccion)], "07_ora_top15_por_coleccion")
print(ora_all[consulta == "Firma" & FDR < .05, .(coleccion, conjunto, tamano, solapamiento, ratio, FDR)][order(FDR)][1:25], digits = 3)

# Figura de la firma
top_f <- ora_all[consulta == "Firma" & FDR < .05][order(coleccion, p)][, head(.SD, 8), by = coleccion]
if (nrow(top_f)) {
  top_f[, conjunto := gsub("_", " ", sub("^(HALLMARK|KEGG|REACTOME|GOBP)_", "", conjunto))]
  top_f[, conjunto := factor(conjunto, levels = rev(unique(conjunto)))]
  p <- ggplot(top_f, aes(-log10(FDR), conjunto, size = solapamiento, colour = ratio)) + geom_point() + facet_wrap(~coleccion, scales = "free_y", ncol = 2) +
    scale_colour_viridis_c(option = "C", end = .9) + theme_minimal(base_size = 9) + labs(title = "Sobrerrepresentación de la firma (ORA, FDR < 0,05)", x = "-log10 FDR", y = NULL, size = "Genes", colour = "Razón")
  save_fig(p, "07_ora_firma", width = 11, height = 7)
}

# camera, G3-G1
fit2 <- lf$fit2; design <- lf$design; cm <- lf$contrasts
X <- X_tr[, lf$samples]
cam <- rbindlist(lapply(c("Hallmark", "KEGG"), function(c) {
  idx <- ids2indices(gsets[[c]], rownames(X)); idx <- idx[lengths(idx) >= 10]
  r <- camera(X, idx, design, contrast = cm[, "G3_G1"], inter.gene.cor = 0.01)
  data.table(coleccion = c, conjunto = rownames(r), r)
}))
save_table(cam[order(coleccion, FDR)], "07_camera_G3_G1")
print(cam[coleccion == "Hallmark"][order(FDR)][1:15, .(conjunto, NGenes, Direction, PValue, FDR)], digits = 3)
camh <- cam[coleccion == "Hallmark"][order(PValue)][1:20]
camh[, conjunto := factor(gsub("_", " ", sub("HALLMARK_", "", conjunto)), levels = rev(gsub("_", " ", sub("HALLMARK_", "", conjunto))))]
p <- ggplot(camh, aes(-log10(FDR), conjunto, fill = Direction)) + geom_col() + scale_fill_manual(values = c(Up = "#d95f02", Down = "#1b9e77"), labels = c(Down = "Mayor en G1", Up = "Mayor en G3"), name = NULL) +
  theme_minimal(base_size = 9) + theme(legend.position = "bottom") + labs(title = "camera: conjuntos Hallmark asociados al contraste G3 - G1", x = "-log10 FDR", y = NULL)
save_fig(p, "07_camera_hallmark", width = 6.5, height = 5.5)

# Solapamiento con otras firmas
pub <- list(GGI = intersect(ggi$symbol_current, universe), Ivshina18 = intersect(ivs$symbol_current, universe), Prolif11 = intersect(prolif11, universe),
            `limma top50 G3-G1` = lim[order(adj.P.Val)]$gene[1:50])
ov <- rbindlist(lapply(names(pub), function(n) {
  x <- length(intersect(sig, pub[[n]])); data.table(firma = n, tamano_firma_publicada = length(pub[[n]]), tamano_nuestra_firma = length(sig), comunes = x,
    genes_comunes = paste(intersect(sig, pub[[n]]), collapse = "/"), jaccard = jaccard(sig, pub[[n]]),
    p_hipergeom = phyper(x - 1, length(pub[[n]]), length(universe) - length(pub[[n]]), length(sig), lower.tail = FALSE))
}))
print(ov, digits = 3); save_table(ov, "07_solapamiento_firmas_publicadas")

# Correlación entre puntuaciones
cors <- rbindlist(lapply(list(list(scores$test, "METABRIC test interno"), list(scores$scanb, "SCAN-B")), function(z) {
  d <- z[[1]]; m <- cor(d[, .(Firma, GGI, Prolif11, Ivshina18, MKI67)], method = "spearman", use = "pairwise")
  data.table(conjunto = z[[2]], comparacion = rownames(m)[row(m)][upper.tri(m)], con = colnames(m)[col(m)][upper.tri(m)], rho = m[upper.tri(m)])
}))
save_table(cors, "07_correlacion_puntuaciones")
d <- scores$scanb
p <- ggplot(d, aes(GGI, qlogis(pmin(pmax(Firma, 1e-4), 1 - 1e-4)), colour = grade)) + geom_point(alpha = .35, size = .7) + scale_colour_manual(values = COL_GRADE) +
  theme_minimal(base_size = 10) + labs(title = sprintf("SCAN-B: firma frente a GGI (rho = %.2f)", cors[conjunto == "SCAN-B" & comparacion == "Firma" & con == "GGI"]$rho),
                                       x = "Puntuación GGI (media de z con signo)", y = "Firma (logit de P(G3))", colour = "Grado")
save_fig(p, "07_firma_vs_ggi_scanb", width = 6, height = 4.5)

# Anotación de los genes de la firma
ann <- rbindlist(lapply(sig, function(g) data.table(gene = g,
  hallmark = paste(sub("HALLMARK_", "", names(gsets$Hallmark)[sapply(gsets$Hallmark, function(s) g %in% s)]), collapse = "; "),
  kegg = paste(sub("KEGG_", "", names(gsets$KEGG)[sapply(gsets$KEGG, function(s) g %in% s)]), collapse = "; "))))
save_table(merge(sig_tab[, .(gene, coef_ridge, frecuencia, logFC_G3_G1, en_GGI, en_Ivshina18)], ann, by = "gene")[order(-frecuencia)], "07_firma_anotacion_funcional")
msg("07_enriquecimiento.R terminado")

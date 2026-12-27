# 09_analisis_robustez.R
# Análisis de robustez (la firma no se modifica)

cfg <- c("00_config.R", "07_Codigo/scripts/00_config.R", "scripts/00_config.R")
source(cfg[file.exists(cfg)][1])
source(file.path(ROOT, "07_Codigo", "scripts", "ml_utils.R"))
suppressPackageStartupMessages({ library(survival); library(ggplot2); library(patchwork) })

scores <- readRDS(file.path(DIR$obj, "06_puntuaciones.rds"))
recl   <- readRDS(file.path(DIR$obj, "08_datos_reclasificacion.rds"))
boot   <- readRDS(file.path(DIR$obj, "06_bootstrap_selecciones.rds"))
X_tr   <- readRDS(file.path(DIR$processed, "expr_train.rds"))
sig    <- fread(file.path(DIR$tab, "06_firma_final_genes.csv"))
cox08  <- fread(file.path(DIR$tab, "08_cox_G2_tipoG3_vs_tipoG1.csv"))
clip <- function(p, e = 1e-6) pmin(pmax(p, e), 1 - e)
sets <- list(`METABRIC test interno` = scores$test, `SCAN-B (z por cohorte)` = scores$scanb)

# Calibración
# Corrección por la prevalencia de G3 en el train
d_tr <- scores$train[grade %in% c("G1", "G3")]
pi_tr <- mean(d_tr$grade == "G3"); off_tr <- qlogis(pi_tr)
msg("Prevalencia de G3 (G1/G3) en el desarrollo = %.3f; desplazamiento del logit = %.3f", pi_tr, off_tr)
cal_rows <- list(); cal_curves <- list()
for (s in c(names(sets), "SCAN-B (cuantiles + z train)")) {
  d <- (if (s %in% names(sets)) sets[[s]] else scores$scanb_qn)[grade %in% c("G1", "G3")]
  yb <- as.integer(d$grade == "G3"); pi_loc <- mean(yb)
  versions <- list(`Original (pesos por clase)` = d$Firma,
                   `Corregida (prevalencia del desarrollo)` = plogis(qlogis(clip(d$Firma)) + off_tr),
                   `Corregida (prevalencia local)` = plogis(qlogis(clip(d$Firma)) + qlogis(pi_loc)))
  for (v in names(versions)) {
    p <- versions[[v]]; cc <- calibration(d$grade, p)
    cal_rows[[length(cal_rows) + 1]] <- data.table(conjunto = s, version = v, prevalencia = pi_loc, prob_media = mean(p),
                                                    intercepto = cc$intercept, pendiente = cc$slope, brier = mean((p - yb)^2),
                                                    AUC = as.numeric(pROC::auc(yb, p, quiet = TRUE, direction = "<")))
    if (s %in% names(sets) && v != "Corregida (prevalencia local)") cal_curves[[length(cal_curves) + 1]] <- cc$deciles[, `:=`(conjunto = s, version = v)]
  }
}
cal_tab <- rbindlist(cal_rows); print(cal_tab, digits = 3); save_table(cal_tab, "09_calibracion_correccion_prevalencia")
cc <- rbindlist(cal_curves)
p <- ggplot(cc, aes(pred, obs, colour = version)) + geom_abline(linetype = 2, colour = "grey50") + geom_line() + geom_point(size = 1.6) +
  facet_wrap(~conjunto) + coord_equal(xlim = c(0, 1), ylim = c(0, 1)) + scale_colour_manual(values = c("#d95f02", "#7570b3")) +
  theme_minimal(base_size = 10) + theme(legend.position = "bottom") +
  labs(title = "Calibración antes y después de corregir por la prevalencia del desarrollo", x = "Probabilidad predicha de G3", y = "Proporción observada de G3", colour = NULL)
save_fig(p, "09_calibracion_corregida", width = 8.5, height = 4.6)

# Diferencia de AUC con IC 95 %
fast_auc <- function(y, s) { r <- rank(s); n1 <- sum(y); n0 <- length(y) - n1; (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
B_auc <- 2000; set.seed(SEED)
dauc <- rbindlist(lapply(names(sets), function(s) {
  d <- sets[[s]][grade %in% c("G1", "G3")]; yb <- as.integer(d$grade == "G3"); i1 <- which(yb == 1); i0 <- which(yb == 0)
  bases <- c("GGI", "Ivshina18", "Prolif11", "MKI67"); bases <- bases[sapply(bases, function(m) !all(is.na(d[[m]])))]
  idx <- replicate(B_auc, c(sample(i1, replace = TRUE), sample(i0, replace = TRUE)))  # bootstrap pareado
  rbindlist(lapply(bases, function(m) {
    obs <- fast_auc(yb, d$Firma) - fast_auc(yb, d[[m]])
    bt <- apply(idx, 2, function(i) fast_auc(yb[i], d$Firma[i]) - fast_auc(yb[i], d[[m]][i]))
    r0 <- pROC::roc(yb, d$Firma, quiet = TRUE, direction = "<"); r1 <- pROC::roc(yb, d[[m]], quiet = TRUE, direction = "<")
    tst <- pROC::roc.test(r0, r1, method = "delong")
    data.table(conjunto = s, comparacion = paste("Firma -", m), dAUC = obs, lo_boot = quantile(bt, .025), hi_boot = quantile(bt, .975),
               lo_delong = tst$conf.int[1], hi_delong = tst$conf.int[2], p_delong = tst$p.value)
  }))
}))
print(dauc, digits = 3); save_table(dauc, "09_diferencia_auc_ic")
dauc[, comparacion := factor(comparacion, levels = rev(unique(comparacion)))]
p <- ggplot(dauc, aes(dAUC, comparacion)) + geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
  geom_errorbarh(aes(xmin = lo_boot, xmax = hi_boot), height = .2, colour = "#d95f02") + geom_point(size = 2.5, colour = "#d95f02") +
  facet_wrap(~conjunto, ncol = 1) + theme_minimal(base_size = 10) +
  labs(title = "Diferencia de AUC (G1 frente a G3): firma menos cada firma de referencia", x = "Diferencia de AUC con IC 95 % (bootstrap pareado, 2.000 réplicas)", y = NULL)
save_fig(p, "09_diferencia_auc", width = 7.5, height = 4.8)

# Valor añadido a las variables clínicas
# Modelo clínico con y sin la firma
mb <- recl$metabric; sb <- recl$scanb
mk <- function(d) { d <- d[grade %in% c("G1", "G3"), .(y = as.integer(grade == "G3"), age, ltam = log(pmax(tumor_size, 1)), ganglios = as.integer(nodes_pos_c > 0),
                                                         er, her2, firma = firma_logit)]; d[complete.cases(d)] }
clin_sets <- list(`METABRIC test interno` = mk(mb[split == "test"]), `SCAN-B` = mk(sb))
optimism_auc <- function(f, d, B = 200, seed = SEED) {
  # Avisos por separación casi completa
  set.seed(seed); app <- fast_auc(d$y, predict(suppressWarnings(glm(f, binomial, d))))
  opt <- mean(replicate(B, { i <- sample(nrow(d), replace = TRUE); m <- suppressWarnings(glm(f, binomial, d[i]))
    fast_auc(d$y[i], predict(m)) - fast_auc(d$y, predict(m, newdata = d)) }))
  c(aparente = app, corregido = app - opt)
}
f_clin <- y ~ age + ltam + ganglios + er + her2; f_full <- update(f_clin, . ~ . + firma)
va <- rbindlist(lapply(names(clin_sets), function(s) {
  d <- clin_sets[[s]]; m0 <- glm(f_clin, binomial, d); m1 <- glm(f_full, binomial, d)
  lr <- anova(m0, m1, test = "LRT"); sd_f <- sd(d$firma)
  or <- exp(c(coef(m1)["firma"], confint.default(m1)["firma", ]) * sd_f)
  a0 <- optimism_auc(f_clin, d); a1 <- optimism_auc(f_full, d); af <- fast_auc(d$y, d$firma)
  data.table(conjunto = s, n = nrow(d), n_G3 = sum(d$y), AUC_clinico = a0["corregido"], AUC_firma_sola = af, AUC_clinico_mas_firma = a1["corregido"],
             dAUC = a1["corregido"] - a0["corregido"], OR_firma_por_DE = or[1], OR_lo = or[2], OR_hi = or[3], p_LRT = lr$`Pr(>Chi)`[2])
}))
print(va, digits = 3); save_table(va, "09_valor_anadido_clinico")

# RMST en los G2
rmst_diff <- function(d, time, event, tau, label) {
  d <- d[grade == "G2" & !is.na(get(time)) & !is.na(get(event))]; d[, grupo := droplevels(grupo)]
  fit <- survfit(as.formula(sprintf("Surv(%s, %s) ~ grupo", time, event)), data = d)
  tb <- summary(fit, rmean = tau)$table
  r1 <- tb["grupo=G2 tipo G1", c("rmean", "se(rmean)")]; r3 <- tb["grupo=G2 tipo G3", c("rmean", "se(rmean)")]
  dif <- r3[1] - r1[1]; se <- sqrt(r1[2]^2 + r3[2]^2)
  data.table(cohorte = label, desenlace = toupper(sub("_event", "", event)), tau_meses = tau, RMST_tipoG1 = r1[1], RMST_tipoG3 = r3[1],
             diferencia = dif, lo = dif - 1.96 * se, hi = dif + 1.96 * se, p = 2 * pnorm(-abs(dif / se)))
}
rmst <- rbind(rmst_diff(mb, "os_months", "os_event", 120, "METABRIC"), rmst_diff(mb, "dss_months", "dss_event", 120, "METABRIC"),
              rmst_diff(mb, "rfs_months", "rfs_event", 120, "METABRIC"), rmst_diff(sb, "os_months", "os_event", 72, "SCAN-B"))
print(rmst, digits = 3); save_table(rmst, "09_rmst_G2")

# HR antes y después de 5 años
covs <- c("age", "tumor_size", "nodes_pos_c", "er", "her2")
piece <- rbindlist(lapply(c("os", "dss", "rfs"), function(o) {
  tm <- paste0(o, "_months"); ev <- paste0(o, "_event")
  d <- mb[grade == "G2" & !is.na(get(tm)) & !is.na(get(ev)), c(tm, ev, "grupo", covs), with = FALSE]
  setnames(d, c(tm, ev), c("tiempo", "evento")); d[, tipoG3 := as.integer(grupo == "G2 tipo G3")]
  ds <- as.data.table(survSplit(Surv(tiempo, evento) ~ ., data = d, cut = 60, episode = "tramo", zero = -0.5))  # por los tiempos de 0 meses
  ds[, tramo := factor(tramo, labels = c("0-5 años", "> 5 años"))]
  rbindlist(lapply(c("crudo", "ajustado"), function(mod) {
    f <- if (mod == "crudo") Surv(tstart, tiempo, evento) ~ tipoG3:tramo else as.formula(paste("Surv(tstart, tiempo, evento) ~ tipoG3:tramo +", paste(covs, collapse = " + ")))
    du <- if (mod == "crudo") ds else ds[complete.cases(ds[, ..covs])]
    m <- coxph(f, data = du); ci <- summary(m)$conf.int; k <- grep("tipoG3", rownames(ci))
    data.table(desenlace = toupper(o), modelo = mod, tramo = levels(ds$tramo), HR = ci[k, 1], lo = ci[k, 3], hi = ci[k, 4],
               p = summary(m)$coefficients[k, "Pr(>|z|)"], eventos = as.integer(table(du[evento == 1]$tramo)))
  }))
}))
print(piece, digits = 3); save_table(piece, "09_cox_por_tramos_metabric")

# Potencia en SCAN-B
# Schoenfeld, con el HR de METABRIC
za <- qnorm(.975); zb <- qnorm(.80)
sb_g2 <- sb[grade == "G2" & !is.na(os_months) & !is.na(os_event)]; D <- sum(sb_g2$os_event); pg <- mean(sb_g2$grupo == "G2 tipo G3")
hr_ref <- cox08[cohorte == "METABRIC" & desenlace == "os_event"]
pot <- data.table(eventos_SCANB = D, prop_tipoG3 = pg, HR_minimo_detectable_80 = exp((za + zb) / sqrt(D * pg * (1 - pg))),
                  referencia = c("HR crudo OS METABRIC", "HR ajustado OS METABRIC"), HR_referencia = hr_ref$HR)
pot[, potencia := pnorm(sqrt(D * pg * (1 - pg)) * abs(log(HR_referencia)) - za)]
pot[, eventos_necesarios_80 := ceiling((za + zb)^2 / (pg * (1 - pg) * log(HR_referencia)^2))]
print(pot, digits = 3); save_table(pot, "09_potencia_scanb")

# Estabilidad por módulos
# Agrupar genes por correlación
S <- boot$S; g_all <- colnames(S)
cols <- scores$train[grade %in% c("G1", "G3")]$sample_id
R <- cor(t(X_tr[g_all, intersect(cols, colnames(X_tr))]))
hc <- hclust(as.dist(1 - abs(R)), method = "average")
mod_stab <- rbindlist(lapply(c(0.3, 0.5, 0.7), function(h) {
  cl <- cutree(hc, h = h); Sm <- sapply(split(g_all, cl), function(g) as.integer(rowSums(S[, g, drop = FALSE]) > 0))
  data.table(corte_1_menos_r = h, r_minimo_medio = 1 - h, n_modulos = ncol(Sm), modulos_por_replica = mean(rowSums(Sm)),
             nogueira_modulos = nogueira_stability(Sm), nogueira_genes = nogueira_stability(S),
             modulos_freq_ge_0.7 = sum(colMeans(Sm) >= .7))
}))
print(mod_stab, digits = 3); save_table(mod_stab, "09_estabilidad_modulos")
cl <- cutree(hc, h = 0.5); fg <- colMeans(S)
mods <- rbindlist(lapply(split(g_all, cl), function(g) {
  g <- g[order(-fg[g])]
  data.table(n_genes = length(g), frecuencia_modulo = mean(rowSums(S[, g, drop = FALSE]) > 0),
             genes_firma = paste(intersect(g, sig$gene), collapse = ", "), genes_principales = paste(head(g, 6), collapse = ", "))
}))[order(-frecuencia_modulo, -n_genes)]
mods[, modulo := paste0("M", seq_len(.N))]; setcolorder(mods, "modulo")
print(head(mods, 15)); save_table(mods, "09_modulos_frecuencia")
# Genes dentro y fuera de los módulos de la firma
core_mod <- unique(cl[sig$gene]); in_core <- g_all[cl[g_all] %in% core_mod]
nucleo <- data.table(modulos_nucleo = length(core_mod), genes_en_modulos_nucleo = length(in_core),
                     frac_genes_replica_en_nucleo = mean(rowSums(S[, in_core, drop = FALSE]) / rowSums(S)),
                     modulos_nucleo_por_replica = mean(sapply(split(g_all, cl)[as.character(core_mod)], function(g) rowSums(S[, g, drop = FALSE]) > 0) |> rowSums()),
                     modulos_perifericos_por_replica = mean(rowSums(sapply(split(g_all, cl)[setdiff(names(split(g_all, cl)), as.character(core_mod))], function(g) rowSums(S[, g, drop = FALSE]) > 0))))
print(nucleo, digits = 3); save_table(nucleo, "09_estabilidad_nucleo")
top <- head(mods, 20)
top[, etiqueta := sprintf("%s (%d): %s", modulo, n_genes, ifelse(genes_firma != "", genes_firma, genes_principales))]
top[, etiqueta := factor(etiqueta, levels = rev(etiqueta))]
p <- ggplot(top, aes(frecuencia_modulo, etiqueta, fill = genes_firma != "")) + geom_col() + geom_vline(xintercept = PAR$stab_thr, linetype = 2) +
  scale_fill_manual(values = c(`TRUE` = "#d95f02", `FALSE` = "grey70"), labels = c(`TRUE` = "Contiene genes de la firma", `FALSE` = "Sin genes de la firma"), name = NULL) +
  theme_minimal(base_size = 9) + theme(legend.position = "bottom") +
  labs(title = "Frecuencia de selección por módulo de genes correlacionados",
       subtitle = sprintf("Correlación media >= 0.5. Índice de Nogueira por gen = %.2f; por módulo = %.2f", mod_stab[corte_1_menos_r == .5]$nogueira_genes, mod_stab[corte_1_menos_r == .5]$nogueira_modulos),
       x = "Frecuencia en 100 réplicas bootstrap", y = NULL)
save_fig(p, "09_estabilidad_modulos", width = 9, height = 6)

# Cambio de lambda
# Rejilla más amplia que en 06
suppressPackageStartupMessages(library(glmnet))
firma <- readRDS(file.path(DIR$obj, "06_firma_final.rds"))$model
leer_z <- function(f) t(readRDS(file.path(DIR$processed, f))[firma$genes, , drop = FALSE])
Zl <- list(train = leer_z("z_train.rds"), test = leer_z("z_test.rds"), scanb = leer_z("z_scanb.rds"))
meta <- lapply(scores[c("train", "test", "scanb")], function(d) d[, .(sample_id, grade)])
y_de <- function(k) meta[[k]]$grade[match(rownames(Zl[[k]]), meta[[k]]$sample_id)]
es13 <- y_de("train") %in% c("G1", "G3"); y13 <- droplevels(factor(y_de("train")[es13], levels = c("G1", "G3")))
rejilla <- exp(seq(log(max(firma$glmnet$lambda)), log(1e-4), length.out = 200))
set.seed(SEED)
cv_amp <- cv.glmnet(Zl$train[es13, ], y13, family = "binomial", alpha = 0, weights = class_weights(y13), nfolds = 10,
                    standardize = FALSE, lambda = rejilla)
casos <- c(memoria = firma$lambda, minimo_rejilla_ampliada = cv_amp$lambda.min, regla_1_error_estandar = cv_amp$lambda.1se, casi_sin_penalizar = min(rejilla))
predice <- function(k, l, m = cv_amp) as.numeric(predict(m, newx = Zl[[k]], s = l, type = "response"))
auc13 <- function(k, p) { s <- y_de(k) %in% c("G1", "G3"); as.numeric(pROC::auc(pROC::roc(as.integer(y_de(k)[s] == "G3"), p[s], quiet = TRUE, direction = "<"))) }
ref <- lapply(setNames(names(Zl), names(Zl)), function(k) predice(k, firma$lambda, firma$glmnet))
sens <- rbindlist(lapply(names(casos), function(n) {
  p <- if (n == "memoria") ref else lapply(setNames(names(Zl), names(Zl)), predice, l = casos[[n]])
  b <- if (n == "memoria") firma$coef else as.matrix(coef(cv_amp, s = casos[[n]]))[, 1]
  g2 <- function(k) { s <- y_de(k) == "G2"; (p[[k]][s] >= .5) == (ref[[k]][s] >= .5) }
  data.table(caso = n, lambda = casos[[n]], auc_test = auc13("test", p$test), auc_scanb = auc13("scanb", p$scanb),
             signos_iguales = sum(sign(b[firma$genes]) == sign(firma$coef[firma$genes])),
             g2_mismo_grupo_metabric = mean(c(g2("train"), g2("test"))), g2_mismo_grupo_scanb = mean(g2("scanb")),
             spearman_scanb = cor(p$scanb, ref$scanb, method = "spearman"))
}))
print(sens, digits = 3); save_table(sens, "09_sensibilidad_lambda")

# Firma frente a GGI en los G2
# Mismas pacientes y covariables
cox_dos <- function(d, time, event, label) {
  d <- as.data.table(d)[grade == "G2"]
  d[, `:=`(Firma_alto = as.integer(grupo == "G2 tipo G3"), GGI_alto = as.integer(grupo_ggi == "G2 GGI alto"))]
  covs <- c("age", "tumor_size", "nodes_pos_c", "er", "her2")
  d <- d[complete.cases(d[, c(time, event, covs), with = FALSE])]
  ajusta <- function(v) coxph(reformulate(c(v, covs), sprintf("Surv(%s, %s)", time, event)), data = d)
  fila <- function(v, mod, m) { s <- summary(m); data.table(cohorte = label, modelo = mod, termino = v, n = m$n, eventos = m$nevent,
    HR = s$conf.int[v, 1], lo = s$conf.int[v, 3], hi = s$conf.int[v, 4], p = s$coefficients[v, 5], indice_C = s$concordance[[1]]) }
  m1 <- ajusta("Firma_alto"); m2 <- ajusta("GGI_alto"); m12 <- ajusta(c("Firma_alto", "GGI_alto"))
  rbind(fila("Firma_alto", "solo firma", m1), fila("GGI_alto", "solo GGI", m2), fila("Firma_alto", "ambos", m12), fila("GGI_alto", "ambos", m12))
}
cmp <- rbind(cox_dos(recl$metabric, "dss_months", "dss_event", "METABRIC (DSS)"), cox_dos(recl$scanb, "os_months", "os_event", "SCAN-B (OS)"))
print(cmp, digits = 3); save_table(cmp, "09_cox_G2_firma_vs_GGI")

msg("09_analisis_robustez.R terminado")

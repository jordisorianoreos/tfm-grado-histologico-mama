# 08_reclasificacion_G2_supervivencia.R
# Reclasificación de los G2 y supervivencia

cfg <- c("00_config.R", "07_Codigo/scripts/00_config.R", "scripts/00_config.R")
source(cfg[file.exists(cfg)][1])
suppressPackageStartupMessages({ library(survival); library(survminer); library(ggplot2); library(patchwork) })

mb <- readRDS(file.path(DIR$processed, "metabric_clinical_analizada.rds"))
sb <- readRDS(file.path(DIR$processed, "scanb_clinical_analizada.rds"))
scores <- readRDS(file.path(DIR$obj, "06_puntuaciones.rds"))

# Grupos
sc_mb <- rbind(scores$train[, .(sample_id, Firma, GGI, conjunto = "desarrollo")], scores$test[, .(sample_id, Firma, GGI, conjunto = "test")], fill = TRUE)
# Poner el GGI en la misma escala
sc_mb[conjunto == "desarrollo", GGI := plogis(GGI - scores$thr_base[["GGI"]])]
d_mb <- merge(mb, sc_mb, by = "sample_id")
d_sb <- merge(sb, scores$scanb[, .(sample_id, Firma, GGI)], by = "sample_id")
assign_groups <- function(d) {
  d[, grupo := fifelse(grade == "G2", fifelse(Firma >= 0.5, "G2 tipo G3", "G2 tipo G1"), as.character(grade))]
  d[, grupo := factor(grupo, levels = c("G1", "G2 tipo G1", "G2 tipo G3", "G3"))]
  d[, grupo_ggi := fifelse(grade == "G2", fifelse(GGI >= 0.5, "G2 GGI alto", "G2 GGI bajo"), as.character(grade))]
  d
}
d_mb <- assign_groups(d_mb); d_sb <- assign_groups(d_sb)
tab_g <- rbind(d_mb[, .(cohorte = "METABRIC", .N), by = grupo], d_sb[, .(cohorte = "SCAN-B", .N), by = grupo])[order(cohorte, grupo)]
tab_g[, pct_de_G2 := ifelse(grepl("G2", grupo), round(100 * N / sum(N[grepl("G2", grupo)]), 1), NA), by = cohorte]
print(tab_g); save_table(tab_g, "08_grupos_reclasificacion")
# Concordancia con el GGI
conc <- rbindlist(lapply(list(list(d_mb, "METABRIC"), list(d_sb, "SCAN-B")), function(z) {
  g2 <- z[[1]][grade == "G2"]
  # Tabla 2x2
  t <- table(firma_tipoG3 = factor(g2$grupo == "G2 tipo G3", levels = c(FALSE, TRUE)),
             ggi_alto     = factor(g2$grupo_ggi == "G2 GGI alto", levels = c(FALSE, TRUE)))
  po <- sum(diag(t)) / sum(t)
  pe <- sum(rowSums(t) * colSums(t)) / sum(t)^2
  data.table(cohorte = z[[2]], n_G2 = nrow(g2), concordancia = po, kappa = (po - pe) / (1 - pe), firma_tipoG3_pct = mean(g2$grupo == "G2 tipo G3"), ggi_alto_pct = mean(g2$grupo_ggi == "G2 GGI alto"))
}))
print(conc, digits = 3); save_table(conc, "08_concordancia_firma_ggi_en_G2")

# Kaplan-Meier y log-rank
km_plot <- function(d, time, event, title, ylab, cohort_label, xmax = PAR$surv_horizon_m) {
  d <- d[!is.na(get(time)) & !is.na(get(event))]
  f <- as.formula(sprintf("Surv(%s, %s) ~ grupo", time, event))
  fit <- surv_fit(f, data = d)
  g2 <- d[grade == "G2"]; lr <- survdiff(as.formula(sprintf("Surv(%s, %s) ~ grupo", time, event)), data = g2)
  p_g2 <- pchisq(lr$chisq, df = 1, lower.tail = FALSE)
  g <- ggsurvplot(fit, data = d, palette = c(COL_GRADE[["G1"]], COL_G2[["G2 tipo G1"]], COL_G2[["G2 tipo G3"]], COL_GRADE[["G3"]]),
                  risk.table = TRUE, risk.table.height = .28, risk.table.title = "Pacientes en riesgo", xlim = c(0, xmax), break.time.by = 60, censor.size = 2,
                  legend.title = "", legend.labs = levels(d$grupo), xlab = "Meses", ylab = ylab,
                  title = sprintf("%s: %s\nLog-rank «G2 tipo G1» frente a «G2 tipo G3»: %s", cohort_label, title, if (p_g2 < 1e-4) "p < 0.0001" else sprintf("p = %.3f", p_g2)),
                  ggtheme = theme_minimal(base_size = 10), font.title = c(10, "bold"))
  list(plot = g, p_g2 = p_g2, fit = fit)
}
save_km <- function(obj, name, w = 7.5, h = 6.5) { png(file.path(DIR$fig, paste0(name, ".png")), width = w * 300, height = h * 300, res = 300); print(obj$plot); dev.off() }

km_res <- list()
k1 <- km_plot(d_mb, "os_months", "os_event", "supervivencia global", "Supervivencia global", "METABRIC"); save_km(k1, "08_km_metabric_OS")
k2 <- km_plot(d_mb, "dss_months", "dss_event", "supervivencia específica de la enfermedad", "Supervivencia específica", "METABRIC"); save_km(k2, "08_km_metabric_DSS")
k3 <- km_plot(d_mb, "rfs_months", "rfs_event", "supervivencia libre de recaída", "Supervivencia libre de recaída", "METABRIC"); save_km(k3, "08_km_metabric_RFS")
k4 <- km_plot(d_sb, "os_months", "os_event", "supervivencia global", "Supervivencia global", "SCAN-B", xmax = 120); save_km(k4, "08_km_scanb_OS")
# Solo ER+
d_mb[, er := er_ihc]; d_mb[is.na(er), er := er_status]
k5 <- km_plot(d_mb[er %in% "ER+"], "dss_months", "dss_event", "supervivencia específica, tumores ER+", "Supervivencia específica", "METABRIC ER+"); save_km(k5, "08_km_metabric_DSS_ERpos")
k6 <- km_plot(d_sb[er_status %in% "ER+"], "os_months", "os_event", "supervivencia global, tumores ER+", "Supervivencia global", "SCAN-B ER+", xmax = 120); save_km(k6, "08_km_scanb_OS_ERpos")
logrank <- data.table(cohorte = c("METABRIC", "METABRIC", "METABRIC", "SCAN-B", "METABRIC ER+", "SCAN-B ER+"), desenlace = c("OS", "DSS", "RFS", "OS", "DSS", "OS"),
                      p_logrank_G2tipoG1_vs_G2tipoG3 = c(k1$p_g2, k2$p_g2, k3$p_g2, k4$p_g2, k5$p_g2, k6$p_g2))
print(logrank); save_table(logrank, "08_logrank_G2")
# Supervivencia por años
surv_at <- function(fit, times) { s <- summary(fit, times = times, extend = TRUE); data.table(grupo = sub("grupo=", "", s$strata), t = s$time, surv = s$surv, lo = s$lower, hi = s$upper) }
sa <- rbind(surv_at(k2$fit, c(60, 120, 180))[, `:=`(cohorte = "METABRIC", desenlace = "DSS")], surv_at(k4$fit, c(60, 96))[, `:=`(cohorte = "SCAN-B", desenlace = "OS")])
save_table(sa, "08_supervivencia_a_5_10_15_anos")

# Cox
cox_tab <- function(d, time, event, label, covs) {
  d <- d[grade == "G2" & !is.na(get(time)) & !is.na(get(event))]
  d[, tipoG3 := as.integer(grupo == "G2 tipo G3")]
  f0 <- as.formula(sprintf("Surv(%s, %s) ~ tipoG3", time, event)); m0 <- coxph(f0, data = d)
  f1 <- as.formula(sprintf("Surv(%s, %s) ~ tipoG3 + %s", time, event, paste(covs, collapse = " + "))); m1 <- coxph(f1, data = d)
  zph <- tryCatch(cox.zph(m1)$table["tipoG3", "p"], error = function(e) NA)
  s0 <- summary(m0)$conf.int["tipoG3", ]; s1 <- summary(m1)$conf.int["tipoG3", ]
  rbind(data.table(cohorte = label, desenlace = event, modelo = "crudo", n = m0$n, eventos = m0$nevent, HR = s0[1], lo = s0[3], hi = s0[4], p = summary(m0)$coefficients["tipoG3", "Pr(>|z|)"], p_zph = NA),
        data.table(cohorte = label, desenlace = event, modelo = paste("ajustado:", paste(covs, collapse = ", ")), n = m1$n, eventos = m1$nevent, HR = s1[1], lo = s1[3], hi = s1[4], p = summary(m1)$coefficients["tipoG3", "Pr(>|z|)"], p_zph = zph))
}
d_mb[, `:=`(nodes_pos_c = pmin(nodes_pos, 10), her2 = factor(her2_status, levels = c("HER2-", "HER2+")))]
d_sb[, `:=`(nodes_pos_c = fifelse(node_status == "NodePositive", 1L, 0L), her2 = factor(her2_status, levels = c("HER2-", "HER2+")), er = er_status)]
covs_mb <- c("age", "tumor_size", "nodes_pos_c", "er", "her2"); covs_sb <- c("age", "tumor_size", "nodes_pos_c", "er", "her2")
cox <- rbind(cox_tab(d_mb, "os_months", "os_event", "METABRIC", covs_mb), cox_tab(d_mb, "dss_months", "dss_event", "METABRIC", covs_mb),
             cox_tab(d_mb, "rfs_months", "rfs_event", "METABRIC", covs_mb), cox_tab(d_sb, "os_months", "os_event", "SCAN-B", covs_sb))
print(cox, digits = 3); save_table(cox, "08_cox_G2_tipoG3_vs_tipoG1")
# Firma continua, ajustada por grado
d_mb[, firma_logit := qlogis(pmin(pmax(Firma, 1e-4), 1 - 1e-4))]; d_sb[, firma_logit := qlogis(pmin(pmax(Firma, 1e-4), 1 - 1e-4))]
m_all <- coxph(Surv(dss_months, dss_event) ~ grade + firma_logit + age + tumor_size + nodes_pos_c + er + her2, data = d_mb)
m_sb  <- coxph(Surv(os_months, os_event) ~ grade + firma_logit + age + tumor_size + nodes_pos_c + er + her2, data = d_sb)
extra <- rbind(data.table(cohorte = "METABRIC (DSS)", termino = rownames(summary(m_all)$conf.int), summary(m_all)$conf.int[, c(1, 3, 4)], p = summary(m_all)$coefficients[, 5]),
               data.table(cohorte = "SCAN-B (OS)", termino = rownames(summary(m_sb)$conf.int), summary(m_sb)$conf.int[, c(1, 3, 4)], p = summary(m_sb)$coefficients[, 5]))
setnames(extra, c("cohorte", "termino", "HR", "lo", "hi", "p")); print(extra, digits = 3); save_table(extra, "08_cox_firma_continua_ajustada_por_grado")

# Forest plot
cox[, etiqueta := sprintf("%s · %s · %s", cohorte, toupper(sub("_event", "", desenlace)), ifelse(modelo == "crudo", "crudo", "ajustado"))]
cox[, etiqueta := factor(etiqueta, levels = rev(etiqueta))]
p <- ggplot(cox, aes(HR, etiqueta, colour = modelo == "crudo")) + geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = .2) + geom_point(size = 2.5) + scale_x_log10() +
  scale_colour_manual(values = c(`TRUE` = "grey40", `FALSE` = "#d95f02"), labels = c("Ajustado", "Crudo"), name = NULL) + theme_minimal(base_size = 10) + theme(legend.position = "bottom") +
  labs(title = "HR de «G2 tipo G3» frente a «G2 tipo G1» (Cox)", x = "Hazard ratio (escala log)", y = NULL)
save_fig(p, "08_forest_cox_G2", width = 7.5, height = 4.5)

# Características de los dos grupos
car <- d_mb[grade == "G2", .(n = .N, edad_mediana = median(age, na.rm = TRUE), tamano_mediana = median(tumor_size, na.rm = TRUE),
                             ER_pos_pct = 100 * mean(er == "ER+", na.rm = TRUE), HER2_pos_pct = 100 * mean(her2 == "HER2+", na.rm = TRUE),
                             LumA_pct = 100 * mean(pam50 == "LumA", na.rm = TRUE), LumB_pct = 100 * mean(pam50 == "LumB", na.rm = TRUE),
                             NPI_mediana = median(npi, na.rm = TRUE), quimio_pct = 100 * mean(chemo, na.rm = TRUE)), by = grupo][order(grupo)]
print(car, digits = 3); save_table(car, "08_caracteristicas_subgrupos_G2_metabric")
saveRDS(list(metabric = d_mb, scanb = d_sb), file.path(DIR$obj, "08_datos_reclasificacion.rds"))
msg("08_reclasificacion_G2_supervivencia.R terminado")

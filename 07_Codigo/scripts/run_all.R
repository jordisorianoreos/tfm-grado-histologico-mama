# run_all.R
# Ejecuta todos los pasos
# Rscript 07_Codigo/scripts/run_all.R
# Rscript 07_Codigo/scripts/run_all.R 04 05   (solo algunos)

args <- commandArgs(trailingOnly = TRUE)
# Carpeta de los scripts
# Rscript cambia los espacios de la ruta por "~+~"
arg_file <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
cand_dir <- c(if (length(arg_file)) dirname(gsub("~+~", " ", sub("^--file=", "", arg_file[1]), fixed = TRUE)),
              ".", file.path("07_Codigo", "scripts"))
cand_dir <- cand_dir[file.exists(file.path(cand_dir, "00_config.R"))]
if (!length(cand_dir)) stop("No se encuentra 00_config.R: ejecuta run_all.R desde la raíz del TFM o desde 07_Codigo/scripts.")
setwd(cand_dir[1])
source("00_config.R")

steps <- c("01" = "01_descarga_carga.R", "02" = "02_preprocesado_qc.R", "03" = "03_eda.R", "04" = "04_limma.R",
           "05" = "05_ml_seleccion.R", "06" = "06_estabilidad_validacion.R", "07" = "07_enriquecimiento.R",
           "08" = "08_reclasificacion_G2_supervivencia.R", "09" = "09_analisis_robustez.R")
if (length(args)) steps <- steps[args]

log_file <- file.path(DIR$log, sprintf("run_%s.log", format(Sys.time(), "%Y%m%d_%H%M%S")))
times <- list()
for (s in names(steps)) {
  msg("========== Paso %s: %s ==========", s, steps[[s]])
  t0 <- Sys.time()
  out <- capture.output(source(steps[[s]], echo = FALSE, local = new.env()), type = "output")
  cat(out, file = log_file, sep = "\n", append = TRUE)
  times[[s]] <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  msg("Paso %s terminado en %.1f min", s, times[[s]])
  gc()
}
tt <- data.table::data.table(paso = names(times), script = steps[names(times)], minutos = round(unlist(times), 2))
data.table::fwrite(tt, file.path(DIR$log, "tiempos_ejecucion.csv")); print(tt)
writeLines(c(capture.output(sessionInfo()), "", sprintf("Semilla global: %d", SEED), sprintf("Fecha: %s", Sys.time())), file.path(DIR$log, "sessionInfo.txt"))
msg("Pipeline completo. Log: %s", log_file)

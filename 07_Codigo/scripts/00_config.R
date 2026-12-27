# 00_config.R
# Rutas, parámetros y funciones comunes
# TFM - Jordi Soriano Reos

suppressPackageStartupMessages({
  library(data.table)
  library(matrixStats)
})

# Rutas
# Busca la carpeta raíz del proyecto
find_root <- function(start = getwd()) {
  d <- normalizePath(start, winslash = "/", mustWork = TRUE)
  for (i in 1:5) {
    if (dir.exists(file.path(d, "07_Codigo")) && dir.exists(file.path(d, "06_Datos"))) return(d)
    d <- dirname(d)
  }
  stop("No se encuentra la raíz del proyecto (carpeta con 06_Datos y 07_Codigo). ",
       "Ejecuta los scripts desde la raíz del TFM o desde 07_Codigo/scripts.")
}
ROOT <- find_root()

DIR <- list(
  raw       = file.path(ROOT, "06_Datos", "raw"),
  # Carpeta de METABRIC
  metabric  = if (dir.exists(file.path(ROOT, "06_Datos", "brca_metabric"))) file.path(ROOT, "06_Datos", "brca_metabric") else file.path(ROOT, "06_Datos", "raw", "brca_metabric"),
  geo       = file.path(ROOT, "06_Datos", "raw", "GEO"),
  external  = file.path(ROOT, "06_Datos", "external"),
  processed = file.path(ROOT, "06_Datos", "processed"),
  fig       = file.path(ROOT, "08_Resultados", "figuras"),
  tab       = file.path(ROOT, "08_Resultados", "tablas"),
  obj       = file.path(ROOT, "08_Resultados", "objetos"),
  log       = file.path(ROOT, "08_Resultados", "logs")
)
invisible(lapply(DIR, dir.create, recursive = TRUE, showWarnings = FALSE))

# Parámetros
SEED <- 20261115  # semilla

PAR <- list(
  # Partición y filtrado
  train_frac      = 0.70,
  var_quantile    = 0.25,
  # limma
  fdr_thr         = 0.05,
  lfc_thr         = 0.5,
  # Modelos
  outer_folds     = 5,
  outer_repeats   = 2,
  inner_folds     = 5,
  max_genes       = 50,  # máximo de genes
  prefilter_genes = 5000,
  alphas          = c(1, 0.5),  # LASSO y elastic net
  rf_trees        = 1000,
  # Bootstrap
  n_boot          = 100,
  stab_thr        = 0.70,
  # Supervivencia
  surv_horizon_m  = 240,  # meses
  n_cores         = max(1L, min(4L, parallel::detectCores() - 1L))
)

# Funciones auxiliares
# Mensaje con la hora
msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S]"), sprintf(...), "\n")

# Guardar tabla en CSV
save_table <- function(x, name, dir = DIR$tab) {
  f <- file.path(dir, paste0(name, ".csv"))
  fwrite(as.data.table(x), f)
  invisible(f)
}

# Guardar figura
save_fig <- function(p, name, width = 7, height = 5, pdf = FALSE, dir = DIR$fig) {
  f <- file.path(dir, paste0(name, ".png"))
  ggplot2::ggsave(f, p, width = width, height = height, dpi = 300, bg = "white")
  if (pdf) ggplot2::ggsave(sub("png$", "pdf", f), p, width = width, height = height)
  invisible(f)
}

# z-score por gen
zscore_genes <- function(x, center = NULL, scale = NULL) {
  if (is.null(center)) center <- rowMeans(x, na.rm = TRUE)
  if (is.null(scale))  scale  <- rowSds(x, na.rm = TRUE)
  scale[scale == 0 | is.na(scale)] <- 1
  (x - center) / scale
}

# Leer archivos GMT
read_gmt <- function(f) {
  l <- strsplit(readLines(f), "\t")
  setNames(lapply(l, function(z) unique(z[-(1:2)])), sapply(l, `[`, 1))
}

# Índice de Jaccard
jaccard <- function(a, b) { a <- unique(a); b <- unique(b); length(intersect(a, b)) / length(union(a, b)) }

# Colores
COL_GRADE <- c(G1 = "#1b9e77", G2 = "#e6ab02", G3 = "#d95f02")
COL_G2    <- c("G2 tipo G1" = "#66c2a5", "G2 tipo G3" = "#fc8d62")

msg("Configuración cargada. Raíz del proyecto: %s", ROOT)

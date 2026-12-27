# Descarga de datos de GEO

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
for (p in c("GEOquery", "breastCancerTRANSBIG", "Biobase")) {
  if (!requireNamespace(p, quietly = TRUE)) BiocManager::install(p, ask = FALSE, update = FALSE)
}
library(GEOquery)

# Carpeta del proyecto
tfm_dir <- if (dir.exists("06_Datos")) "." else file.path("..", "..")
stopifnot(dir.exists(file.path(tfm_dir, "06_Datos")))
geo_dir <- file.path(tfm_dir, "06_Datos", "raw", "GEO")
dir.create(geo_dir, recursive = TRUE, showWarnings = FALSE)

# Archivos grandes: más tiempo de espera
options(timeout = 3600)

# SCAN-B (GSE96058)
# Datos clínicos, dos plataformas
gse <- getGEO("GSE96058", GSEMatrix = TRUE, destdir = geo_dir)
clin_scanb <- dplyr::bind_rows(lapply(gse, Biobase::pData))
grep("nhg", names(clin_scanb), value = TRUE)  # columna del grado
# table(clin_scanb$`nhg:ch1`, useNA = "ifany")

# Expresión
getGEOSuppFiles("GSE96058", baseDir = geo_dir)

# TRANSBIG (GSE7390)
library(breastCancerTRANSBIG); data(transbig)
table(Biobase::pData(transbig)$grade, useNA = "ifany")
# También: getGEO("GSE7390", destdir = geo_dir)

# install_requirements.R
# Instala los paquetes

options(repos = c(CRAN = "https://cloud.r-project.org"))

cran <- c("data.table", "matrixStats", "glmnet", "ranger", "pROC", "caret",
          "survival", "survminer", "ggplot2", "ggrepel", "patchwork", "pheatmap",
          "viridisLite", "renv")
bioc <- c("limma", "org.Hs.eg.db", "AnnotationDbi", "preprocessCore")

inst <- rownames(installed.packages())
falta_cran <- setdiff(cran, inst)
if (length(falta_cran)) install.packages(falta_cran)

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
falta_bioc <- setdiff(bioc, inst)
if (length(falta_bioc)) BiocManager::install(falta_bioc, ask = FALSE, update = FALSE)

# Solo para descargar de GEO
# BiocManager::install("GEOquery")

ok <- sapply(c(cran, bioc), requireNamespace, quietly = TRUE)
if (all(ok)) cat("\nTodos los paquetes están instalados.\n") else
  cat("\nNo se han podido instalar:", paste(names(ok)[!ok], collapse = ", "), "\n")

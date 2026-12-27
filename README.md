# Genes asociados al grado histológico del cáncer de mama

Código del Trabajo Final de Máster de **Jordi Soriano Reos** (Máster Universitario en Ciencia de Datos, Universitat Oberta de Catalunya). Tutora: Ana Belén Nieto Librero.

El trabajo identifica una firma de 13 genes que distingue los grados histológicos 1 y 3, la valida sin reentrenar en una cohorte independiente (SCAN-B) y la usa para reclasificar los tumores de grado 2.

> Resultado de investigación. La firma no está validada para decisiones clínicas.

Pipeline en R que implementa los objetivos OE1–OE7 de la memoria. El Anexo D de la memoria describe los scripts y cómo ejecutarlos.

## Contenido del repositorio

```
├── 06_Datos/            # instrucciones para descargar los datos
└── 07_Codigo/scripts/   # scripts en R
```

Los datos no se incluyen. Las figuras y tablas se guardan en `08_Resultados/`, que se crea al ejecutar el código.

## 1. Requisitos

- R ≥ 4.3 (probado con R 4.3.3 y 4.6.1; los resultados de la memoria se obtuvieron con R 4.6.1) y, opcionalmente, RStudio.
- Unos 8 GB de RAM libres y ~3 GB de disco para los datos intermedios. No necesita GPU.
- Paquetes: se instalan con `install_requirements.R` (CRAN: data.table, matrixStats, glmnet, ranger, pROC, caret, survival, survminer, ggplot2, ggrepel, patchwork, pheatmap; Bioconductor: limma, org.Hs.eg.db, AnnotationDbi, preprocessCore).

## 2. Datos de partida (no se modifican nunca)

Hay que descargarlos de sus fuentes originales y colocarlos así:

```
06_Datos/
├── brca_metabric/                       # cBioPortal, estudio brca_metabric (datahub)
│   ├── data_clinical_patient.txt
│   ├── data_clinical_sample.txt
│   ├── data_mrna_illumina_microarray.txt
│   └── case_lists/cases_mRNA.txt
├── raw/GEO/
│   ├── GSE96058-GPL11154_series_matrix.txt.gz       # SCAN-B, clínica (HiSeq 2000)
│   ├── GSE96058-GPL18573_series_matrix.txt.gz       # SCAN-B, clínica (NextSeq 500)
│   └── GSE96058/GSE96058_gene_expression_3273_samples_and_136_replicates_transformed.csv.gz
└── external/
    ├── genefu_sig.ggi.rda               # lista de genes del GGI (paquete genefu, GitHub bhklab/genefu)
    └── msigdbr_7.5.1_sysdata.rda        # gene sets MSigDB v7.5.1 (paquete msigdbr 7.5.1)
```

Fuentes: METABRIC en https://www.cbioportal.org/study/summary?id=brca_metabric (o el repositorio cBioPortal/datahub) y SCAN-B en https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96058.

## 3. Ejecución

Desde la carpeta raíz del repositorio (la que contiene `06_Datos` y `07_Codigo`):

```
Rscript 07_Codigo/scripts/install_requirements.R   # solo la primera vez
Rscript 07_Codigo/scripts/run_all.R                # pipeline completo (unos 14 min)
Rscript 07_Codigo/scripts/run_all.R 06 07 08 09    # solo algunos pasos (09 necesita los resultados de 06 y 08)
```

En RStudio: *Session → Set Working Directory* a la carpeta raíz, abrir `07_Codigo/scripts/run_all.R` y pulsar **Source**. Cada script también puede ejecutarse por separado en orden.

En Windows, si `Rscript` no se reconoce, usa la ruta completa, por ejemplo `"C:\Program Files\R\R-4.6.1\bin\Rscript.exe" 07_Codigo\scripts\run_all.R`.

## 4. Scripts

| Script | OE | Qué hace | Salidas principales |
|---|---|---|---|
| `00_config.R` | OE7 | Rutas relativas, semilla (20261115) y parámetros | — |
| `ml_utils.R` | OE3–OE4 | Funciones de modelado, métricas, calibración y estabilidad | — |
| `01_descarga_carga.R` | OE1 | Carga y recodifica METABRIC y SCAN-B; GGI, Ivshina, proliferación, gene sets | `06_Datos/processed/*.rds`, `genesets/*.gmt` |
| `02_preprocesado_qc.R` | OE1 | Partición 70/30, armonización y filtrado de genes, estandarización, QC | `expr_*.rds`, `z_*.rds`, `02_*.csv/png` |
| `03_eda.R` | OE1 | Tabla descriptiva, PCA y covariables, marcadores | `03_*` |
| `04_limma.R` | OE2 | Expresión diferencial (G3–G1, G2–G1, G3–G2) | `04_*` |
| `05_ml_seleccion.R` | OE3 | Validación cruzada anidada (LASSO, elastic net, random forest, modelos base), Jaccard | `05_*` |
| `06_estabilidad_validacion.R` | OE4 | Bootstrap, firma consenso, modelo final, validación interna y externa | `06_*`, `objetos/06_firma_final.rds` |
| `07_enriquecimiento.R` | OE5 | ORA, camera, comparación con firmas publicadas | `07_*` |
| `08_reclasificacion_G2_supervivencia.R` | OE6 | Reclasificación de G2, Kaplan-Meier, log-rank, Cox | `08_*` |
| `09_analisis_robustez.R` | OE4, OE6 | Análisis de robustez (no modifica la firma): corrección de la calibración por prevalencia, diferencia de AUC con IC, valor añadido sobre variables clínicas, RMST y HR por tramos, potencia de SCAN-B, estabilidad por módulos, sensibilidad al valor de λ y comparación pronóstica con el GGI en los G2 | `09_*` |
| `run_all.R` | OE7 | Ejecuta todo y guarda tiempos y `sessionInfo` | `08_Resultados/logs/` |

## 5. Aplicar la firma a una cohorte nueva

El objeto `06_firma_final.rds` se genera al ejecutar el paso 06. Los genes y sus coeficientes se guardan en `08_Resultados/tablas/06_firma_final_genes.csv`.

```r
library(glmnet)
f <- readRDS("08_Resultados/objetos/06_firma_final.rds")
# X: matriz genes x muestras (log2), con los 13 genes de f$model$genes como nombres de fila
Z <- t(scale(t(X[f$model$genes, ])))            # estandarización dentro de la nueva cohorte
p <- f$predict_signature(f$model, Z, standardize = FALSE)   # probabilidad de «tipo G3»
```

Uso exclusivo para investigación: la firma no está validada para decisiones clínicas.

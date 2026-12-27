# Datos

Los datos no se redistribuyen en este repositorio. Son públicos y están desidentificados; hay que descargarlos de sus fuentes originales, respetando sus condiciones de uso, y colocarlos en esta carpeta.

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

# 01_descarga_carga.R
# Carga de METABRIC y SCAN-B
# METABRIC: https://cbioportal-datahub.s3.amazonaws.com/brca_metabric.tar.gz
# SCAN-B: GEO, GSE96058

cfg <- c("00_config.R", "07_Codigo/scripts/00_config.R", "scripts/00_config.R")
source(cfg[file.exists(cfg)][1])

# METABRIC: datos clínicos
msg("METABRIC: leyendo datos clínicos")
cp <- fread(file.path(DIR$metabric, "data_clinical_patient.txt"), skip = 4, na.strings = c("", "NA"))
cs <- fread(file.path(DIR$metabric, "data_clinical_sample.txt"),  skip = 4, na.strings = c("", "NA"))
clin_mb <- merge(cs, cp, by = "PATIENT_ID", all.x = TRUE)

# Recodificar variables
clin_mb[, `:=`(
  sample_id   = SAMPLE_ID,
  patient_id  = PATIENT_ID,
  grade       = factor(ifelse(is.na(GRADE), NA, paste0("G", GRADE)), levels = c("G1", "G2", "G3")),
  er_ihc      = factor(fifelse(ER_IHC == "Positve", "ER+", fifelse(ER_IHC == "Negative", "ER-", NA_character_)),
                       levels = c("ER-", "ER+")),  # "Positve" viene así en el original
  er_status   = factor(fifelse(ER_STATUS == "Positive", "ER+", fifelse(ER_STATUS == "Negative", "ER-", NA_character_)),
                       levels = c("ER-", "ER+")),
  pr_status   = factor(fifelse(PR_STATUS == "Positive", "PR+", fifelse(PR_STATUS == "Negative", "PR-", NA_character_))),
  her2_status = factor(fifelse(HER2_STATUS == "Positive", "HER2+", fifelse(HER2_STATUS == "Negative", "HER2-", NA_character_))),
  pam50       = factor(CLAUDIN_SUBTYPE),
  cohort      = factor(COHORT),
  age         = AGE_AT_DIAGNOSIS,
  tumor_size  = suppressWarnings(as.numeric(TUMOR_SIZE)),
  nodes_pos   = suppressWarnings(as.numeric(LYMPH_NODES_EXAMINED_POSITIVE)),
  npi         = NPI,
  stage       = TUMOR_STAGE,
  histology   = HISTOLOGICAL_SUBTYPE,
  chemo       = CHEMOTHERAPY == "YES",
  hormone     = HORMONE_THERAPY == "YES",
  radio       = RADIO_THERAPY == "YES",
  os_months   = OS_MONTHS,
  os_event    = as.integer(substr(OS_STATUS, 1, 1) == "1"),
  dss_event   = as.integer(VITAL_STATUS == "Died of Disease"),
  rfs_months  = RFS_MONTHS,
  rfs_event   = as.integer(substr(RFS_STATUS, 1, 1) == "1"),
  vital       = VITAL_STATUS
)]
# Muertes por otras causas: censuradas
clin_mb[, dss_months := os_months]

# Muestras con expresión
case_mrna <- readLines(file.path(DIR$metabric, "case_lists", "cases_mRNA.txt"))
ids_mrna  <- strsplit(sub("^case_list_ids:\\s*", "", grep("^case_list_ids", case_mrna, value = TRUE)), "\t")[[1]]
clin_mb[, has_expr := sample_id %in% ids_mrna]
msg("METABRIC: %d pacientes; %d con expresión; grado conocido en %d de ellas",
    nrow(clin_mb), sum(clin_mb$has_expr), sum(clin_mb$has_expr & !is.na(clin_mb$grade)))

# METABRIC: expresión
f_expr <- file.path(DIR$metabric, "data_mrna_illumina_microarray.txt")
if (!file.exists(f_expr)) stop("Falta ", f_expr, ". Descarga brca_metabric.tar.gz de cBioPortal.")
msg("METABRIC: leyendo matriz de expresión (log2, Illumina HT-12 v3); puede tardar 1-2 min")
ex <- fread(f_expr, na.strings = c("", "NA"))
sym <- ex$Hugo_Symbol; entrez <- ex$Entrez_Gene_Id
ex[, c("Hugo_Symbol", "Entrez_Gene_Id") := NULL]
expr_mb <- as.matrix(ex); rm(ex); gc()
msg("METABRIC: %d filas (genes) x %d muestras", nrow(expr_mb), ncol(expr_mb))

# Símbolos duplicados: la fila con más varianza
keep <- !is.na(sym) & sym != ""
expr_mb <- expr_mb[keep, ]; sym <- sym[keep]; entrez <- entrez[keep]
rv  <- rowVars(expr_mb, na.rm = TRUE)
ord <- order(sym, -rv)
dup <- duplicated(sym[ord])
sel <- ord[!dup]
msg("METABRIC: %d filas sin símbolo eliminadas; %d símbolos duplicados resueltos", sum(!keep), sum(dup))
expr_mb <- expr_mb[sel, ]; rownames(expr_mb) <- sym[sel]
gene_annot_mb <- data.table(symbol = sym[sel], entrez = entrez[sel])
# Valores perdidos por gen
na_frac <- rowMeans(is.na(expr_mb))
msg("METABRIC: %d genes finales; %d genes con algún NA (máx. %.1f %% de muestras)",
    nrow(expr_mb), sum(na_frac > 0), 100 * max(na_frac))

saveRDS(clin_mb,       file.path(DIR$processed, "metabric_clinical.rds"))
saveRDS(expr_mb,       file.path(DIR$processed, "metabric_expr_log2.rds"))
saveRDS(gene_annot_mb, file.path(DIR$processed, "metabric_gene_annot.rds"))
fwrite(clin_mb[, .(sample_id, patient_id, grade, er_ihc, er_status, pr_status, her2_status, pam50, cohort, age,
                   tumor_size, nodes_pos, npi, stage, histology, chemo, hormone, radio,
                   os_months, os_event, dss_months, dss_event, rfs_months, rfs_event, has_expr)],
       file.path(DIR$processed, "metabric_clinical.csv"))

# SCAN-B: datos clínicos
msg("SCAN-B: leyendo series matrix (dos plataformas: HiSeq 2000 y NextSeq 500)")
read_series_matrix <- function(f) {
  l <- readLines(f); l <- l[grepl("^!Sample_", l)]
  x <- lapply(strsplit(l, "\t"), function(z) gsub('^"|"$', "", z))
  d <- as.data.table(do.call(cbind, lapply(x, `[`, -1)))
  setnames(d, make.unique(sapply(x, `[`, 1)))
  # Separar "clave: valor"
  ch <- grep("characteristics", names(d), value = TRUE)
  for (c in ch) {
    key <- sub(":.*$", "", d[[c]][1]); key <- gsub("[^a-z0-9]+", "_", tolower(key))
    d[, (key) := sub("^[^:]*:\\s*", "", get(c))]; d[, (c) := NULL]
  }
  d
}
s1 <- read_series_matrix(file.path(DIR$geo, "GSE96058-GPL11154_series_matrix.txt.gz"))
s2 <- read_series_matrix(file.path(DIR$geo, "GSE96058-GPL18573_series_matrix.txt.gz"))
clin_sb <- rbind(s1, s2, fill = TRUE)
na_to <- function(x) { x[x %in% c("NA", "")] <- NA; x }
clin_sb <- clin_sb[, .(
  sample_id   = `!Sample_title`,
  gsm         = `!Sample_geo_accession`,
  platform    = factor(fifelse(instrument_model == "HiSeq 2000", "HiSeq2000", "NextSeq500")),
  is_replicate = grepl("repl", `!Sample_title`),
  age         = as.numeric(na_to(age_at_diagnosis)),
  tumor_size  = as.numeric(na_to(tumor_size)),
  nodes_group = na_to(lymph_node_group),
  node_status = na_to(lymph_node_status),
  er_status   = factor(fifelse(er_status == "1", "ER+", fifelse(er_status == "0", "ER-", NA_character_)), levels = c("ER-", "ER+")),
  pr_status   = factor(fifelse(pgr_status == "1", "PR+", fifelse(pgr_status == "0", "PR-", NA_character_))),
  her2_status = factor(fifelse(her2_status == "1", "HER2+", fifelse(her2_status == "0", "HER2-", NA_character_))),
  ki67_status = na_to(ki67_status),
  grade       = factor(na_to(nhg), levels = c("G1", "G2", "G3")),
  pam50       = factor(na_to(pam50_subtype)),
  os_months   = as.numeric(na_to(overall_survival_days)) / 30.4375,
  os_event    = as.integer(na_to(overall_survival_event)),
  endocrine   = na_to(endocrine_treated) == "1",
  chemo       = na_to(chemo_treated) == "1"
)]
msg("SCAN-B: %d perfiles (%d réplicas); grado conocido en %d tumores únicos",
    nrow(clin_sb), sum(clin_sb$is_replicate), sum(!clin_sb$is_replicate & !is.na(clin_sb$grade)))

# SCAN-B: expresión
# Se quitan las réplicas
f_sb <- file.path(DIR$geo, "GSE96058", "GSE96058_gene_expression_3273_samples_and_136_replicates_transformed.csv.gz")
if (!file.exists(f_sb)) stop("Falta ", f_sb, ". Descárgalo con GEOquery::getGEOSuppFiles('GSE96058').")
msg("SCAN-B: leyendo matriz de expresión (~600 MB comprimidos); puede tardar varios minutos")
sb <- fread(f_sb)
gsym <- sb[[1]]; sb[, 1 := NULL]
expr_sb <- as.matrix(sb); rm(sb); gc()
rownames(expr_sb) <- gsym
keep_cols <- !grepl("repl", colnames(expr_sb))
expr_sb <- expr_sb[, keep_cols, drop = FALSE]
# Símbolos duplicados
rv <- rowVars(expr_sb, na.rm = TRUE); ord <- order(rownames(expr_sb), -rv); dup <- duplicated(rownames(expr_sb)[ord])
expr_sb <- expr_sb[ord[!dup], ]
msg("SCAN-B: %d genes x %d tumores (sin réplicas)", nrow(expr_sb), ncol(expr_sb))
# Mismo orden en clínicos y expresión
clin_sb <- clin_sb[!is_replicate & sample_id %in% colnames(expr_sb)]
expr_sb <- expr_sb[, clin_sb$sample_id]
stopifnot(identical(colnames(expr_sb), clin_sb$sample_id))

saveRDS(clin_sb, file.path(DIR$processed, "scanb_clinical.rds"))
saveRDS(expr_sb, file.path(DIR$processed, "scanb_expr_log2.rds"))
fwrite(clin_sb, file.path(DIR$processed, "scanb_clinical.csv"))

# Firmas publicadas y gene sets
msg("Recursos externos: GGI (genefu), Ivshina (PAM-18) y MSigDB v7.5.1")
dir.create(file.path(DIR$processed, "genesets"), showWarnings = FALSE)

# GGI (Sotiriou 2006), del paquete genefu
load(file.path(DIR$external, "genefu_sig.ggi.rda"))
ggi <- as.data.table(sig.ggi)[, .(symbol = as.character(NCBI.gene.symbol), entrez = as.character(EntrezGene.ID),
                                  direction = ifelse(grade == 3, 1L, -1L))]
# Pasar de Entrez a símbolo
suppressPackageStartupMessages(library(org.Hs.eg.db))
ggi[!is.na(entrez), symbol_current := suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db, keys = entrez, column = "SYMBOL",
                                                                           keytype = "ENTREZID", multiVals = "first"))]
ggi[is.na(symbol_current), symbol_current := symbol]
ggi <- unique(ggi[!is.na(symbol_current)], by = "symbol_current")
fwrite(ggi, file.path(DIR$processed, "ggi_genefu.csv"))
msg("GGI: %d genes únicos con símbolo (%d sobreexpresados en G3, %d en G1)",
    nrow(ggi), sum(ggi$direction == 1), sum(ggi$direction == -1))

# Ivshina 2006, tabla 1
ivshina <- data.table(
  symbol_2006 = c("BRRN1", "CDCA8", "MYBL2", "FLJ11029", "FOSB", "C6orf173", "STK6", "ANLN", "CENPE", "TTK",
                  "SCUBE2", "FOS", "TPX2", "Spc24", "FOXM1", "MELK", "CDCA5", "CDCA3"),
  direction   = c(1, 1, 1, 1, -1, 1, 1, 1, 1, 1, -1, -1, 1, 1, 1, 1, 1, 1))  # -1: más expresión en G1
alias_ivs <- c(BRRN1 = "NCAPH", FLJ11029 = "PRR11", C6orf173 = "CENPW", STK6 = "AURKA", Spc24 = "SPC24")
ivshina[, symbol_current := ifelse(symbol_2006 %in% names(alias_ivs), alias_ivs[symbol_2006], symbol_2006)]
fwrite(ivshina, file.path(DIR$processed, "ivshina_pam18.csv"))

# 11 genes de proliferación del PAM50 (Nielsen 2010)
prolif11 <- c("BIRC5", "CCNB1", "CDC20", "NUF2", "CEP55", "NDC80", "MKI67", "PTTG1", "RRM2", "TYMS", "UBE2C")
writeLines(prolif11, file.path(DIR$processed, "prolif11_pam50.txt"))

# MSigDB v7.5.1
e <- new.env(); load(file.path(DIR$external, "msigdbr_7.5.1_sysdata.rda"), envir = e)
gs  <- as.data.table(e$msigdbr_genesets); gg <- as.data.table(e$msigdbr_geneset_genes); gn <- as.data.table(e$msigdbr_genes)
write_gmt <- function(sel, name) {
  ids <- gs[sel, .(gs_name, gs_id, gs_exact_source)]
  m <- merge(gg[gs_id %in% ids$gs_id], unique(gn[, .(gene_id, human_gene_symbol)], by = "gene_id"), by = "gene_id", allow.cartesian = TRUE)
  m <- merge(m, ids, by = "gs_id", allow.cartesian = TRUE)
  lines <- m[, .(line = paste(c(gs_name[1], gs_exact_source[1], unique(human_gene_symbol)), collapse = "\t")), by = gs_name]
  writeLines(lines$line, file.path(DIR$processed, "genesets", paste0(name, ".gmt")))
  msg("  %s: %d conjuntos", name, nrow(lines))
}
write_gmt(gs$gs_cat == "H",                                   "msigdb_v7.5.1_hallmark")
write_gmt(gs$gs_cat == "C2" & gs$gs_subcat == "CP:KEGG",      "msigdb_v7.5.1_c2_kegg")
write_gmt(gs$gs_cat == "C2" & gs$gs_subcat == "CP:REACTOME",  "msigdb_v7.5.1_c2_reactome")
write_gmt(gs$gs_cat == "C5" & gs$gs_subcat == "GO:BP",        "msigdb_v7.5.1_c5_gobp")

msg("01_descarga_carga.R terminado")

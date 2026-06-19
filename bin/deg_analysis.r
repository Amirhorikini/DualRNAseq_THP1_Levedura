#!/usr/bin/env Rscript

# Capturar os argumentos passados pelo Nextflow
args <- commandArgs(trailingOnly = TRUE)
metadata_path <- args[1]
quant_dir <- "./"

library(tximport)
library(DESeq2)
library(edgeR)
library(biomaRt)
library(tidyverse)

# 1. Carregar Metadados
metadata <- read.csv(metadata_path, row.names = 1)
files <- file.path(quant_dir, rownames(metadata), "quant.sf")
names(files) <- rownames(metadata)

# 2. Mapeamento de Transcritos para Genes (biomaRt)
mart <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
tx2gene <- getBM(attributes = c("ensembl_transcript_id_version", "ensembl_gene_id"), mart = mart)

txi <- tximport(files, type = "salmon", tx2gene = tx2gene)

# --- FLUXO 1: DESeq2 ---
dds <- DESeqDataSetFromTximport(txi, colData = metadata, design = ~ condition)
dds <- DESeq(dds)
res_deseq <- results(dds, contrast = c("condition", "THP1_Candida", "Controle"))
df_deseq <- as.data.frame(res_deseq) %>% filter(padj < 0.05)

# --- FLUXO 2: edgeR ---
cts <- txi$counts
norm_factors <- calcNormFactors(cts)
dge <- DGEList(counts = cts, samples = metadata, norm.factors = norm_factors)
design <- model.matrix(~ condition, data = metadata)
dge <- estimateDisp(dge, design)
fit <- glmQLFit(dge, design)
qlf <- glmQLFTest(fit, coef = 2)
df_edger <- as.data.frame(topTags(qlf, n = Inf)) %>% filter(FDR < 0.05)

# --- INTERSEÇÃO MATEMÁTICA (DESeq2 ∩ edgeR) ---
common_genes <- intersect(rownames(df_deseq), rownames(df_edger))

# --- ANOTAÇÃO FUNCIONAL (GO, KEGG e Links NCBI) ---
annotation <- getBM(
    attributes = c("ensembl_gene_id", "external_gene_name", "description", "go_id", "kegg_enzyme"),
    filters = "ensembl_gene_id",
    values = common_genes,
    mart = mart
)

annot_clean <- annotation %>%
    group_by(ensembl_gene_id, external_gene_name, description) %>%
    summarise(
        GeneOntology_IDs = paste(unique(go_id), collapse = "; "),
        KEGG_Pathway_Enzymes = paste(unique(kegg_enzyme), collapse = "; "),
        .groups = 'drop'
    )

# Unificar dados de expressão com as anotações
final_table <- df_deseq[common_genes, ] %>%
    rownames_to_column("ensembl_gene_id") %>%
    select(ensembl_gene_id, log2FoldChange, padj) %>%
    inner_join(annot_clean, by = "ensembl_gene_id") %>%
    mutate(NCBI_Link = paste0("https://www.ncbi.nlm.nih.gov/gene/?term=", external_gene_name))

# --- EXPORTAR PLANILHAS REQUISITADAS ---

# Planilha 1: Lista Geral dos Genes em Comum
write.csv(final_table, "Lista_Geral_Genes_Comuns.csv", row.names = FALSE)

# Planilha 2: FoldChange >= 2 (Top 20 Up e Top 20 Down)
# Nota: FoldChange de 2 em escala log2 equivale a log2FoldChange >= 1 ou <= -1
filtered_fc <- final_table %>% filter(abs(log2FoldChange) >= 1)

top_up <- filtered_fc %>% filter(log2FoldChange >= 1) %>% arrange(desc(log2FoldChange)) %>% head(20)
top_down <- filtered_fc %>% filter(log2FoldChange <= -1) %>% arrange(log2FoldChange) %>% head(20)

write.csv(bind_rows(top_up, top_down), "Top20_Up_and_Down_FC2.csv", row.names = FALSE)
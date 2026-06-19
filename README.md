# DualRNAseq (THP1 + Levedura)

Pipeline de Bioinformática desenvolvido em **Nextflow** para análise de RNA-seq de dupla espécie (*Dual RNA-seq*), avaliando o perfil transcricional de macrófagos humanos (**THP-1**) desafiados com *Candida albicans* versus o grupo Controle.

## 📐 Modelo Lógico-Matemático de Interseção

Para mitigar falsos positivos e aumentar a robustez estatística dos Genes Diferencialmente Expressos (DEGs), este pipeline implementa uma abordagem de consenso rigorosa utilizando a teoria dos conjuntos entre as ferramentas **DESeq2** ($D$) e **edgeR** ($E$):

$$\text{DEGs}_{\text{comum}} = D \cap E = \{ g \in \text{Genes} \mid P_{\text{adj, DESeq2}}(g) < 0.05 \land FDR_{\text{edgeR}}(g) < 0.05 \}$$

Os critérios de corte aplicados para isolar os Top Genes modulados baseiam-se na variação biológica do Fold-Change ($FC$):

$$\log_2(|FC|) \ge 1 \implies |FC| \ge 2$$

## 🚀 Etapas do Pipeline
1. **Controle de Qualidade:** FastQC.
2. **Quantificação:** Mapeamento pseudo-alinhado contra o transcriptoma humano (`Hg38`) via Salmon.
3. **Relatório Unificado:** MultiQC.
4. **Análise de Expressão Diferencial:** Execução em ambiente R isolado rodando em paralelo DESeq2 e edgeR.
5. **Mineração de Dados:** Filtros de Fold-Change, cruzamentos de tabelas, mapeamento de caminhos metabólicos (KEGG), Gene Ontology (GO) via biomaRt e links diretos ao NCBI.

## 📦 Como Executar

```bash
nextflow run Amirhorikini/DualRNAseq_THP1_Levedura -profile docker
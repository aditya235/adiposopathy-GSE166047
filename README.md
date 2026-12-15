# Transcriptomic evidence of adiposopathy in subcutaneous adipose tissue (GSE166047)

Code and result tables for:

> Saxena A, Mathur SK, Tiwari PK, Raj U, Wahi N. *RNA-Seq Reveals Transcriptomic Evidence of Adiposopathy in Diabetic Adipose Tissue: Healthcare Implications of the 'Sick Fat' Hypothesis.* Journal of Applied Biotechnology Reports (under review, manuscript JABR-2611-2094).

The study re-analyses the public RNA-seq dataset [GSE166047](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE166047), which holds subcutaneous adipose tissue from four groups of five people:

| Group | GEO samples | Description |
| --- | --- | --- |
| CTRL | GSM5060703–GSM5060707 | Normal-weight women |
| OBF | GSM5060708–GSM5060712 | Obese women without diabetes |
| OBM | GSM5060713–GSM5060717 | Obese men |
| OBT2D | GSM5060718–GSM5060722 | Obese women with type 2 diabetes |

## Contents

| Path | What it is |
| --- | --- |
| `data/counts.csv` | Raw count matrix from GEO (39,376 Entrez Gene IDs × 20 samples) |
| `notebooks/adiposopathy_analysis.ipynb` | Primary analysis (R kernel): annotation, DESeq2 OBT2D vs CTRL, QC plots, curated-pathway ORA and Figures 1–6 |
| `scripts/curated_gene_sets.R` | The 12 curated adiposopathy gene sets used for over-representation analysis |
| `scripts/revision_analyses.R` | Writes Supplementary Tables S1–S6: DEG tables, ORA with the tested-gene background and BH-FDR, GO/KEGG/Reactome/Hallmark enrichment, edgeR and limma-voom comparison, outlier check, OBF comparisons and a power estimate |
| `results/` | Supplementary Tables S1–S6, `log.txt` (every number quoted in the manuscript's revision) and `sessionInfo.txt` |
| `figures/` | Figures 1–6 of the manuscript: 600 dpi LZW-compressed TIFF for submission and 300 dpi PNG, written by the notebook |
| `.github/workflows/run-analysis.yml` | On every change to the code, notebook or data: runs `revision_analyses.R` and the notebook in the Bioconductor container, then commits the tables to `results/` and the figures to `figures/` |

### Supplementary tables

| File | Content |
| --- | --- |
| `TableS1_DEGs_OBT2D_vs_CTRL.csv` | Differentially expressed genes, OBT2D vs CTRL (adjusted P < 0.05, \|log2FC\| > 1) |
| `TableS1b_all_genes_OBT2D_vs_CTRL.csv` | DESeq2 results for all modelled genes |
| `TableS2_curated_gene_sets.csv` | Every gene in the curated sets, the sets it belongs to, and whether it is a DEG |
| `TableS3_curated_ORA.csv` | Curated-pathway ORA by direction: odds ratio, P, BH-FDR (background = tested genes and, for comparison, pre-filtered genes) |
| `TableS4_standard_enrichment.csv` | GO Biological Process, KEGG, Reactome and MSigDB Hallmark enrichment by direction |
| `TableS5_DEG_method_overlap.csv` | Whether each DESeq2 DEG is also called by edgeR (LRT, exact) and limma-voom, plus its edgeR quasi-likelihood FDR |
| `TableS6_obesity_vs_diabetes.csv` | Each DEG's log2FC and adjusted P in OBF vs CTRL and OBT2D vs OBF (outlier sample GSM5060712 excluded) |

## Reproduce

Requires R ≥ 4.4 with Bioconductor packages DESeq2, edgeR, limma, AnnotationDbi and org.Hs.eg.db, and msigdbr 7.5.1 from CRAN.

```r
install.packages(c("BiocManager", "remotes"))
BiocManager::install(c("DESeq2", "edgeR", "limma", "AnnotationDbi", "org.Hs.eg.db"))
remotes::install_version("msigdbr", version = "7.5.1")
```

```bash
Rscript scripts/revision_analyses.R data/counts.csv results scripts/curated_gene_sets.R
```

The primary analysis and Figures 1–6 come from `notebooks/adiposopathy_analysis.ipynb`. Run it from the `notebooks/` folder with `counts.csv` copied there; it also needs ggplot2, dplyr, tidyr, pheatmap, RColorBrewer, ggrepel, scales and ragg, and writes the figures to `figures/`.

## Data source

Messa L, Rey F, Pandini C, et al. RNA-seq dataset of subcutaneous adipose tissue: transcriptional differences between obesity and healthy women. *Data Brief.* 2021;39:107647. doi:10.1016/j.dib.2021.107647

Rey F, Messa L, Pandini C, et al. Transcriptome analysis of subcutaneous adipose tissue from severely obese patients highlights deregulation profiles in coding and non-coding oncogenes. *Int J Mol Sci.* 2021;22(4):1989. doi:10.3390/ijms22041989

## License

Code: MIT License (see `LICENSE`). The count data belong to the original GEO submitters.

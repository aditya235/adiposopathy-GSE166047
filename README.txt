Revision analyses for JABR-2611-2094 (R1)

Run in the same R environment as the manuscript notebook (with DESeq2, edgeR, limma, msigdbr==7.5.1 and org.Hs.eg.db installed):

  Rscript revision_analyses.R counts.csv out genesets.R

This writes Supplementary Tables S1-S6 and log.txt (every number quoted in the response letter) to ./out.
Then replace the highlighted numbers in the manuscript and the "confirm" items in the response letter.

draft_tables_check_only/ was generated offline WITHOUT org.Hs.eg.db (gene symbols came from msigdbr instead), so it has 156 DEGs rather than 159.
Use it only to preview the outputs. Do not submit it.
genesets.R holds the 12 curated gene sets, copied unchanged from the notebook.

## Revision analyses for JABR-2611-2094 — reproduces the notebook pipeline, then adds
## reviewer-requested checks.
## Usage: Rscript scripts/revision_analyses.R data/counts.csv results scripts/curated_gene_sets.R
suppressPackageStartupMessages({
  library(DESeq2); library(edgeR); library(limma); library(msigdbr)
})
args <- commandArgs(TRUE); cf <- args[1]; od <- args[2]; dir.create(od, showWarnings = FALSE)
log <- file(file.path(od, "log.txt"), "w"); say <- function(...) { m <- paste0(...); cat(m, "\n"); writeLines(m, log) }

say("R: ", R.version$version.string, " | DESeq2 ", packageVersion("DESeq2"), " | edgeR ", packageVersion("edgeR"),
    " | limma ", packageVersion("limma"),  " | msigdbr ", packageVersion("msigdbr"))

## ---- load + annotate (identical to notebook) ----
raw <- read.csv(cf, row.names = 1, check.names = FALSE)
grp <- setNames(c(rep("CTRL",5), rep("OBF",5), rep("OBM",5), rep("OBT2D",5)), colnames(raw))
say("Entrez IDs in matrix: ", nrow(raw))
msig <- msigdbr(species = "Homo sapiens")
if (requireNamespace("org.Hs.eg.db", quietly = TRUE)) {   # identical to the manuscript notebook
  sm <- AnnotationDbi::select(org.Hs.eg.db::org.Hs.eg.db, keys = rownames(raw), columns = "SYMBOL", keytype = "ENTREZID")
  sm <- sm[!is.na(sm$SYMBOL), ]; sm <- sm[!duplicated(sm$ENTREZID), ]; sm <- sm[!duplicated(sm$SYMBOL), ]
  cm <- raw[sm$ENTREZID, ]; rownames(cm) <- sm$SYMBOL
  say("Annotation: org.Hs.eg.db ", packageVersion("org.Hs.eg.db"), " | genes kept: ", nrow(cm), " | removed: ", nrow(raw) - nrow(cm))
} else {                                                    # offline fallback
  mp <- unique(msig[, c("entrez_gene","gene_symbol")]); mp <- mp[!duplicated(mp$entrez_gene), ]
  sym <- mp$gene_symbol[match(rownames(raw), mp$entrez_gene)]
  sym[is.na(sym)] <- paste0("ENTREZ_", rownames(raw)[is.na(sym)])
  keep <- !duplicated(sym); cm <- raw[keep, ]; rownames(cm) <- sym[keep]
  say("Annotation: msigdbr fallback (org.Hs.eg.db not installed) | rows: ", nrow(cm))
}
run_deseq <- function(g1, g0, tag) {
  ks <- names(grp)[grp %in% c(g0, g1)]
  ct <- round(as.matrix(cm[, ks])); mode(ct) <- "integer"
  ct <- ct[rowSums(ct) >= 10, ]
  cd <- data.frame(condition = factor(grp[ks], levels = c(g0, g1)), row.names = ks)
  dds <- DESeq(DESeqDataSetFromMatrix(ct, cd, ~condition), quiet = TRUE)
  res <- results(dds, contrast = c("condition", g1, g0), alpha = 0.05)
  df <- as.data.frame(res); df$gene <- rownames(df)
  df$direction <- ifelse(!is.na(df$padj) & df$padj < 0.05 & df$log2FoldChange > 1, "UP",
                  ifelse(!is.na(df$padj) & df$padj < 0.05 & df$log2FoldChange < -1, "DOWN", NA))
  n_out <- sum(is.na(df$pvalue) & df$baseMean > 0)
  n_lowc <- sum(!is.na(df$pvalue) & is.na(df$padj))
  say(sprintf("[%s] after count>=10 prefilter: %d | Cook's outliers: %d | independent filtering: %d | tested: %d | DEGs: %d (up %d, down %d) | padj<0.05 any FC: %d",
              tag, nrow(ct), n_out, n_lowc, sum(!is.na(df$padj)), sum(!is.na(df$direction)),
              sum(df$direction == "UP", na.rm = TRUE), sum(df$direction == "DOWN", na.rm = TRUE),
              sum(df$padj < 0.05, na.rm = TRUE)))
  list(dds = dds, df = df, ct = ct, cd = cd)
}

main <- run_deseq("OBT2D", "CTRL", "OBT2D vs CTRL")
df <- main$df; sig <- df[!is.na(df$direction), ]
out <- sig[order(sig$padj), c("gene","baseMean","log2FoldChange","lfcSE","stat","pvalue","padj","direction")]
write.csv(out, file.path(od, "TableS1_DEGs_OBT2D_vs_CTRL.csv"), row.names = FALSE)
write.csv(df[order(df$padj), c("gene","baseMean","log2FoldChange","lfcSE","stat","pvalue","padj","direction")], file.path(od, "TableS1b_all_genes_OBT2D_vs_CTRL.csv"), row.names = FALSE)

key <- c("SPP1","MMP7","MMP9","COL12A1","CXCL10","CHI3L1","IL1RN","ADAMTS2","MXRA5","LOXL1","ASPN","HAVCR2",
         "CD209","FERMT3","LCP1","CIDEA","FADS1","PCK1","BMP3","CA3","GLUL","GYS2","ADH1A","ADH1B","ADH1C")
kt <- df[match(key, df$gene), c("gene","baseMean","log2FoldChange","lfcSE","padj","direction")]
write.csv(kt, file.path(od, "key_genes_OBT2D_vs_CTRL.csv"), row.names = FALSE)

## ---- curated ORA: background = genes actually tested, BH FDR ----
source(args[3])  # gene_sets
tested <- df$gene[!is.na(df$padj)]
up <- sig$gene[sig$direction == "UP"]; dn <- sig$gene[sig$direction == "DOWN"]
ora1 <- function(q, set, bg) {
  set <- intersect(set, bg); a <- sum(q %in% set); b <- length(q) - a
  c0 <- length(set) - a; d <- length(bg) - length(set) - b
  ft <- fisher.test(matrix(c(a, b, c0, d), 2), alternative = "greater")
  c(k = a, set_size = length(set), OR = unname(ft$estimate), p = ft$p.value)
}
ora_tab <- function(bg, label) {
  r <- do.call(rbind, lapply(names(gene_sets), function(nm) rbind(
    data.frame(pathway = nm, direction = "UP", t(ora1(up, gene_sets[[nm]], bg)),
               hits = paste(sort(intersect(up, gene_sets[[nm]])), collapse = ", ")),
    data.frame(pathway = nm, direction = "DOWN", t(ora1(dn, gene_sets[[nm]], bg)),
               hits = paste(sort(intersect(dn, gene_sets[[nm]])), collapse = ", ")))))
  r$FDR <- p.adjust(r$p, "BH"); r$background <- label; r
}
o_tested <- ora_tab(tested, sprintf("tested genes (n=%d)", length(tested)))
o_pref <- ora_tab(rownames(main$ct), sprintf("prefiltered genes (n=%d)", nrow(main$ct)))
write.csv(rbind(o_tested, o_pref), file.path(od, "TableS3_curated_ORA.csv"), row.names = FALSE)
say("\nCurated ORA, background = tested genes, FDR<0.05:")
print(o_tested[o_tested$FDR < 0.05, c("pathway","direction","k","set_size","OR","p","FDR")], digits = 3)
capture.output(print(o_tested[o_tested$FDR < 0.05, c("pathway","direction","k","set_size","OR","p","FDR")], digits = 3), file = log)

## how many curated-set members are DEGs at all (circularity check)
allset <- unique(unlist(gene_sets))
say(sprintf("Curated sets: %d unique genes; %d are among the %d DEGs (%.0f%%)",
            length(allset), sum(allset %in% sig$gene), nrow(sig), 100*mean(allset %in% sig$gene)))
mem <- data.frame(gene = allset, in_DEGs = allset %in% sig$gene,
                  sets = sapply(allset, function(g) paste(names(gene_sets)[sapply(gene_sets, function(s) g %in% s)], collapse = "; ")))
write.csv(mem[order(-mem$in_DEGs, mem$gene), ], file.path(od, "TableS2_curated_gene_sets.csv"), row.names = FALSE)

## ---- standard enrichment: MSigDB GO BP, Hallmark, KEGG, Reactome (hypergeometric, universe = tested genes) ----
dbs <- list(GO_BP = msig[msig$gs_subcat == "GO:BP", ], Hallmark = msig[msig$gs_cat == "H", ],
            KEGG = msig[msig$gs_subcat == "CP:KEGG", ], Reactome = msig[msig$gs_subcat == "CP:REACTOME", ])
hyper <- function(q, sets, bg) {
  q <- intersect(q, bg)
  r <- do.call(rbind, lapply(names(sets), function(nm) { s <- intersect(sets[[nm]], bg)
    if (length(s) < 10 || length(s) > 500) return(NULL); k <- sum(q %in% s); if (k == 0) return(NULL)
    data.frame(term = nm, k = k, n_query = length(q), set_size = length(s), bg = length(bg),
               p = phyper(k - 1, length(s), length(bg) - length(s), length(q), lower.tail = FALSE),
               genes = paste(sort(intersect(q, s)), collapse = ", ")) }))
  # BH over all testable sets (sets with k=0 have p=1)
  ntest <- sum(sapply(sets, function(x) { n <- length(intersect(x, bg)); n >= 10 && n <= 500 }))
  r$FDR <- pmin(1, p.adjust(c(r$p, rep(1, ntest - nrow(r))), "BH")[seq_len(nrow(r))]); r[order(r$p), ]
}
std <- list()
for (db in names(dbs)) { sets <- split(dbs[[db]]$gene_symbol, dbs[[db]]$gs_name)
  for (dir in c("UP","DOWN")) { q <- if (dir == "UP") up else dn
    r <- hyper(q, sets, tested); if (!is.null(r) && nrow(r)) std[[paste(db, dir)]] <- cbind(db = db, direction = dir, r) } }
stdt <- do.call(rbind, std)
write.csv(stdt, file.path(od, "TableS4_standard_enrichment.csv"), row.names = FALSE)
say("\nStandard enrichment, terms with FDR<0.05 per db/direction:")
for (k in split(stdt, paste(stdt$db, stdt$direction))) {
  s <- head(k[k$FDR < 0.05, ], 10)
  say(sprintf("-- %s %s: %d terms FDR<0.05", k$db[1], k$direction[1], sum(k$FDR < 0.05)))
  if (nrow(s)) for (i in seq_len(nrow(s))) say(sprintf("   %s | %d/%d | FDR=%.2e | %s", s$term[i], s$k[i], s$set_size[i], s$FDR[i], substr(s$genes[i], 1, 90)))
}

## ---- sensitivity: edgeR (LRT, exact, QL) and limma-voom with sample weights ----
d_sig <- sig$gene
y <- calcNormFactors(DGEList(main$ct, group = main$cd$condition)); des <- model.matrix(~condition, main$cd)
y2 <- estimateDisp(y[filterByExpr(y, des), , keep.lib.sizes = FALSE], des)
pick <- function(tab, fdr, lfc) rownames(tab)[tab[[fdr]] < 0.05 & abs(tab[[lfc]]) > 1]
lrt <- topTags(glmLRT(glmFit(y2, des), coef = 2), n = Inf)$table
ext <- topTags(exactTest(y2), n = Inf)$table
qlt <- topTags(glmQLFTest(glmQLFit(y2, des), coef = 2), n = Inf)$table
vq  <- topTable(eBayes(lmFit(voomWithQualityWeights(y2, des), des)), coef = 2, n = Inf)
s_lrt <- pick(lrt, "FDR", "logFC"); s_ex <- pick(ext, "FDR", "logFC"); s_ql <- pick(qlt, "FDR", "logFC"); s_vq <- pick(vq, "adj.P.Val", "logFC")
pc <- function(x) sprintf("%d (%.0f%%)", length(intersect(d_sig, x)), 100 * length(intersect(d_sig, x)) / length(d_sig))
say(sprintf("\nSensitivity (of %d DESeq2 DEGs): edgeR-LRT %s | edgeR-exact %s | voom+QW %s | edgeR-QL %s (QL min FDR %.3f) | >=1 other %s | all three %s",
  length(d_sig), pc(s_lrt), pc(s_ex), pc(s_vq), pc(s_ql), min(qlt$FDR), pc(union(union(s_lrt, s_ex), s_vq)), pc(Reduce(intersect, list(s_lrt, s_ex, s_vq)))))
cmn <- intersect(d_sig, rownames(lrt))
say(sprintf("Direction agreement with edgeR: %d/%d", sum(sign(df[match(cmn, df$gene), "log2FoldChange"]) == sign(lrt[cmn, "logFC"])), length(cmn)))
write.csv(data.frame(gene = d_sig, edgeR_LRT = d_sig %in% s_lrt, edgeR_exact = d_sig %in% s_ex, voom_QW = d_sig %in% s_vq,
                     edgeR_QL_FDR = qlt[d_sig, "FDR"]), file.path(od, "TableS5_DEG_method_overlap.csv"), row.names = FALSE)
# DESeq2 without the high-depth control sample
hi <- names(which.max(colSums(main$ct))); keep2 <- setdiff(colnames(main$ct), hi)
dd2 <- DESeq(DESeqDataSetFromMatrix(main$ct[, keep2], main$cd[keep2, , drop = FALSE], ~condition), quiet = TRUE)
r2 <- as.data.frame(results(dd2, alpha = 0.05)); s2 <- rownames(r2)[!is.na(r2$padj) & r2$padj < 0.05 & abs(r2$log2FoldChange) > 1]
say(sprintf("Without %s: %d DEGs; overlap %d; key genes kept %d/%d", hi, length(s2), length(intersect(s2, d_sig)),
            length(intersect(intersect(key, d_sig), s2)), length(intersect(key, d_sig))))

## ---- obesity vs diabetes (OBF outlier GSM5060712 excluded) ----
pair <- function(g1, g0, drop = "GSM5060712") {
  ks <- setdiff(names(grp)[grp %in% c(g0, g1)], drop)
  ct <- round(as.matrix(cm[, ks])); ct <- ct[rowSums(ct) >= 10, ]
  d <- DESeq(DESeqDataSetFromMatrix(ct, data.frame(condition = factor(grp[ks], levels = c(g0, g1)), row.names = ks), ~condition), quiet = TRUE)
  as.data.frame(results(d, alpha = 0.05)) }
tvo <- pair("OBT2D", "OBF"); ovc <- pair("OBF", "CTRL")
x <- tvo[d_sig, ]; z <- ovc[d_sig, ]; L <- df[match(d_sig, df$gene), "log2FoldChange"]
say(sprintf("\nOBT2D vs OBF: same direction %d/%d (%.0f%%), padj<0.05 %d | OBF vs CTRL same direction %d (%.0f%%) | median share of LFC present in OBF %.2f",
  sum(sign(x$log2FoldChange) == sign(L), na.rm = TRUE), length(d_sig), 100 * mean(sign(x$log2FoldChange) == sign(L), na.rm = TRUE),
  sum(x$padj < 0.05, na.rm = TRUE), sum(sign(z$log2FoldChange) == sign(L), na.rm = TRUE), 100 * mean(sign(z$log2FoldChange) == sign(L), na.rm = TRUE),
  median(z$log2FoldChange / L, na.rm = TRUE)))
write.csv(data.frame(gene = d_sig, LFC_T2D_vs_CTRL = L, padj_T2D_vs_CTRL = df[match(d_sig, df$gene), "padj"],
                     LFC_OBF_vs_CTRL = z$log2FoldChange, padj_OBF_vs_CTRL = z$padj, LFC_T2D_vs_OBF = x$log2FoldChange, padj_T2D_vs_OBF = x$padj),
          file.path(od, "TableS6_obesity_vs_diabetes.csv"), row.names = FALSE)

## ---- power: per-gene detectable fold change at n=5 (approximate, using median dispersion) ----
disp <- dispersions(main$dds); bm <- mcols(main$dds)$baseMean
ok <- !is.na(disp) & bm > 0
for (mu in c(10, 50, 200, 1000)) {
  dsel <- median(disp[ok & bm > mu/2 & bm < mu*2])
  # Wald test SE of log(FC) with n per group: sqrt(2/n * (1/mu + disp))
  se <- sqrt(2/5 * (1/mu + dsel)); z <- qnorm(1 - 0.001/2)  # ~ nominal p for FDR 0.05 here
  pw <- sapply(c(1, 2), function(l2) pnorm(abs(l2*log(2))/se - z))
  say(sprintf("Power, mean count ~%d (median dispersion %.3f): 2-fold %.2f, 4-fold %.2f", mu, dsel, pw[1], pw[2]))
}
writeLines(capture.output(sessionInfo()), file.path(od, "sessionInfo.txt"))
close(log)

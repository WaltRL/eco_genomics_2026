#--------------------------------------------------------------------------------
#Final Project - Zebra Fish Transcriptomics Analysis
#--------------------------------------------------------------------------------
  
#Canva Link for Figures: https://canva.link/u71fid4tng8kdgx
  
  
  
  
### PART 1: Creating Counts Matrix -----------------------------------------------

graphics.off()

setwd("~/projects/eco_genomics_2026/final_project/counts_data/counts")

rm(list=ls())

.libPaths(c("/projappl/project_2003522/rpackages_421", .libPaths()))
libpath <- .libPaths()[1]
libpath
# this command can be used to check that the folder is now visible:
.libPaths()

library(vsn)
library(DESeq2)
library(pheatmap)
library(RColorBrewer)
library(ggplot2)
library(ggpubr)
library(UpSetR)
library(gridExtra)
library(dplyr)
library(topGO)
library(org.Dr.eg.db)
library(WGCNA)
library(CorLevelPlot)
library(Rmisc)

pkgs <- c("DESeq2", "topGO", "org.Dr.eg.db", "WGCNA", "vsn", "UpSetR",
          "pheatmap", "ggplot2", "ggpubr", "gridExtra", "RColorBrewer", "dplyr")
R.version.string
data.frame(package = pkgs,
           version = sapply(pkgs, function(p) as.character(packageVersion(p))),
           row.names = NULL)

citation()                # how to cite your R version
citation("topGO")         # repeat for pheatmap and org.Dr.eg.db
sessionInfo()             # save this with your code

###sample upload###
###get count data files from directory###
sampleFiles<-grep('.counts',list.files("."),value=TRUE)
head(sampleFiles)
sampleFiles

sampleCondition <- c("LPS", "LPS", "LPS", "Control", "Control", "Control",
                     "LPS", "LPS", "LPS", "Control", "Control", "Control",
                     "LPS", "LPS", "LPS", "Control", "Control", "Control",
                     "LPS", "LPS", "LPS", "Control", "Control", "Control",
                     "LPS", "LPS", "LPS", "Control", "Control", "Control",
                     "LPS", "LPS", "LPS", "Control", "Control", "Control",
                     "Control")
length(sampleFiles)
Linerep<- c("LS1", "LS1", "LS1", "LS1", "LS1", "LS1",
            "LS2", "LS2", "LS2", "LS2", "LS2", "LS2",
            "RS1", "RS1", "RS1", "RS1", "RS1", "RS1",
            "RS2", "RS2", "RS2", "RS2", "RS2", "RS2",
            "SS1", "SS1", "SS1", "SS1", "SS1", "SS1",
            "SS2", "SS2", "SS2", "SS2", "SS2", "SS2",
            "SS2")
Line<-c("LS", "LS", "LS", "LS", "LS", "LS",
        "LS", "LS", "LS", "LS", "LS", "LS",
        "CS", "CS", "CS", "CS", "CS", "CS",
        "CS", "CS", "CS", "CS", "CS", "CS",
        "SS", "SS", "SS", "SS", "SS", "SS",
        "SS", "SS", "SS", "SS", "SS", "SS",
        "SS")


length(Linerep)
###Create master table###
sampleTableAll<-data.frame(sampleName=sampleFiles, fileName=sampleFiles, condition=sampleCondition, type=Line, rep=Linerep)
head(sampleTableAll)

###convert to deseqdataset from htseqcounts
#ddsHTSeq<-DESeqDataSetFromHTSeqCount(sampleTable=sampleTableAll, directory=".", design=~condition+type)

#saveRDS(ddsHTSeq, file = "counts.matrix.rds")

ddsHTSeq <- readRDS("counts.matrix.rds")

###remove ".counts" from sample names###
colnames(ddsHTSeq) <- sub("\\.counts$", "", colnames(ddsHTSeq))

# check
colnames(ddsHTSeq)
head(colData(ddsHTSeq))




#### PART 2: Starting to look inside and exploring data distributions ----------




##Importing Data

countsTable <- counts(ddsHTSeq)
head(countsTable)
dim(countsTable) #[1] 32520 37

# Let's see how many reads we have from each sample
colSums(countsTable)
mean(colSums(countsTable)) #20936080

barplot(colSums(countsTable), names.arg=colnames(countsTable),cex.names=0.5, las=3,ylim = c(0, max(colSums(countsTable)) * 1.05))
abline(h=mean(colSums(countsTable)), col="blue", lwd=2)

# apply(countsTable,2,mean) # 2 in the apply function does the action across columns
# apply(countsTable,1,mean) # 1 in the apply function does the action across rows (prints ~32,000 values)
hist(apply(countsTable,1,mean),xlim=c(0,1000), ylim=c(0,25000),breaks=10000)



#### PART 3: Working with DESeq ------------------------------------------------



conds <- as.data.frame(colData(ddsHTSeq))
conds$condition <- factor(conds$condition, levels = c("Control", "LPS"))
conds$type <- factor(conds$type)

dds <- DESeqDataSetFromMatrix(countData = countsTable,
                              colData   = conds,
                              design    = ~ type + condition)
dds_all <- dds   # FIX: untouched copy with all 37 samples, used only for the outlier checks

# Helper: run a slow step once, save it, and just reload it on later runs.
# Delete the .rds file (or add redo = TRUE) to force a re-run, e.g. after changing
# the gene filter or the sample table.
cache_dir <- "~/projects/eco_genomics_2026/final_project/rds_cache"
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
cached <- function(name, expr, redo = FALSE) {
  f <- file.path(cache_dir, paste0(name, ".rds"))
  if (!redo && file.exists(f)) { message("Loading cached ", name); return(readRDS(f)) }
  out <- expr                      # only evaluated when there is no saved copy
  saveRDS(out, f)
  out
}



## ---- OUTLIER CHECKS ----
# FIX: everything in this block uses dds_all / *_qc objects (all 37 samples), so it can be
# re-run at any time, even after the outliers have been removed from dds.
dds_qc <- dds_all[rowSums(counts(dds_all) >= 10) >= 6, ]
dds_main_qc <- cached("dds_main_all_samples", DESeq(dds_qc))   # for Cook's distance only

vsd_qc  <- vst(dds_qc, blind = TRUE)
vmat    <- assay(vsd_qc)
meta_qc <- as.data.frame(colData(vsd_qc))[, c("condition", "type", "rep")]

# A. Sample correlation heatmap
sample_cor <- stats::cor(vmat)
pheatmap(sample_cor, annotation_col = meta_qc, fontsize = 6,
         main = "Sample-to-sample correlation (VST)")

# B. PCA with sample names
pca_qc <- plotPCA(vsd_qc, intgroup = c("condition", "type", "rep"), returnData = TRUE)
ggplot(pca_qc, aes(PC1, PC2, color = type, shape = condition)) +
  geom_point(size = 3) +
  geom_text(aes(label = name), size = 2.5, vjust = -1, show.legend = FALSE) +
  theme_bw()

# C. Correlation of each sample with others from the same line x treatment
grp <- setNames(paste(meta_qc$type, meta_qc$condition), rownames(meta_qc))
within_cor <- sapply(names(grp), function(s) {
  mates <- setdiff(names(grp)[grp == grp[s]], s)
  median(sample_cor[s, mates])
})

# D. Cook's distance: number of genes where this sample is extreme
cooks  <- assays(dds_main_qc)[["cooks"]]
p      <- length(resultsNames(dds_main_qc))
cutoff <- qf(0.99, p, ncol(dds_main_qc) - p)
cooks_genes <- colSums(cooks > cutoff, na.rm = TRUE)
par(mar = c(8, 5, 2, 1))
boxplot(log10(cooks), range = 0, las = 2, cex.axis = 0.5,
        ylab = "log10 Cook's distance")

# E. Summary table: flag samples > 3 MADs from the median
rz    <- function(x) (x - median(x)) / mad(x)
raw   <- countsTable[, colnames(dds_qc)]
qc <- data.frame(meta_qc,
                 reads_M        = colSums(raw) / 1e6,
                 genes_detected = colSums(raw > 0),
                 within_cor     = within_cor,
                 cooks_genes    = cooks_genes)
qc$n_flags <- (abs(rz(log10(qc$reads_M))) > 3) +
  (abs(rz(qc$genes_detected)) > 3) +      # FIX: flags too many genes as well as too few
  (rz(qc$within_cor) < -3) +
  (rz(log10(qc$cooks_genes + 1)) > 3)
qc[order(-qc$n_flags, qc$within_cor), ]

suspects <- c("RS1_LPS_F_3", "RS1_Saline_F_1", "LS1_Saline_F_19", "SS1_LPS_F_11")

# How each suspect differs from the normal samples in its own group
resid <- sapply(suspects, function(s) {
  mates <- setdiff(names(grp)[grp == grp[s]], suspects)
  vmat[, s] - rowMeans(vmat[, mates])
})
round(stats::cor(resid), 2)     # high values = same underlying cause

# Genes raised in all four
shared_up <- sort(apply(resid, 1, min), decreasing = TRUE)[1:40]
data.frame(symbol = unname(AnnotationDbi::mapIds(org.Dr.eg.db,
                                                 keys = sub("\\.\\d+$", "", names(shared_up)),
                                                 column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")),
           min_diff = round(shared_up, 2))

## Removing the Ouliers

outliers <- c("RS1_LPS_F_3", "RS1_Saline_F_1", "LS1_Saline_F_19", "SS1_LPS_F_11")
stopifnot(all(outliers %in% colnames(dds_all)))             # catches typos in the names
dds   <- dds_all[, !colnames(dds_all) %in% outliers]        # FIX: always starts from dds_all
conds <- as.data.frame(colData(dds))
stopifnot(ncol(dds) == 33)
cache_dir <- "~/projects/eco_genomics_2026/final_project/rds_cache_no_outliers"
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

# FIX: defined here (they were commented out further down), in a new folder so the
# results from all 37 samples are not overwritten
results_dir <- "~/projects/eco_genomics_2026/final_project/results_no_outliers"
fig_dir     <- file.path(results_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)


# Filter once, so both models use the same genes
dds <- dds[rowSums(counts(dds) >= 10) >= 6, ]
nrow(dds) #16943

# FIX: vsd for all plots below, made AFTER removing the outliers and filtering
vsd <- vst(dds, blind = TRUE)

# Model A: overall LPS effect (averaged across lines, controlling for line)
dds_main <- cached("dds_main", {
  d <- dds
  design(d) <- ~ type + condition
  DESeq(d)
})
stopifnot(identical(colnames(dds_main), colnames(dds)))     # FIX: stops if an old cached model loads
resultsNames(dds_main)
res_LPS_overall <- results(dds_main, name = "condition_LPS_vs_Control")
summary(res_LPS_overall)

# Model B: line-specific LPS responses (interaction)
dds_int <- cached("dds_int", {
  d <- dds
  design(d) <- ~ type + condition + type:condition
  DESeq(d)
})
resultsNames(dds_int)
#[1] "Intercept"                "type_LS_vs_CS"            "type_SS_vs_CS"
#[4] "condition_LPS_vs_Control" "typeLS.conditionLPS"      "typeSS.conditionLPS"

# Model C: size-selection effect on its own ------------------------------------

## C1. Does expression differ among lines at all? (LRT: LS vs CS vs SS together)
dds_sel <- cached("dds_sel", {
  d <- dds
  design(d) <- ~ type + condition
  DESeq(d, test = "LRT", reduced = ~ condition)
})
res_sel_any <- results(dds_sel)
summary(res_sel_any)
sum(res_sel_any$padj < 0.05, na.rm = TRUE)     # genes affected by size selection (979)
# Note: the LRT padj is the useful part; its log2FoldChange column only shows
# one comparison, so use the pairwise results below for direction.

## C2. Which lines differ, and in which direction? (pairwise, from Model A)
res_sel_LSvsCS <- results(dds_main, name = "type_LS_vs_CS")
res_sel_SSvsCS <- results(dds_main, name = "type_SS_vs_CS")
res_sel_LSvsSS <- results(dds_main, contrast = c("type", "LS", "SS"))
summary(res_sel_LSvsCS)
summary(res_sel_SSvsCS)
summary(res_sel_LSvsSS)

## C3. Baseline differences only (Control fish, no LPS), from Model B
res_base_LSvsCS <- results(dds_int, name = "type_LS_vs_CS")
res_base_SSvsCS <- results(dds_int, name = "type_SS_vs_CS")
res_base_LSvsSS <- results(dds_int, contrast = list("type_LS_vs_CS", "type_SS_vs_CS"))

res_CS <- results(dds_int, name = "condition_LPS_vs_Control")
res_LS <- results(dds_int, contrast = list(c("condition_LPS_vs_Control", "typeLS.conditionLPS")))
res_SS <- results(dds_int, contrast = list(c("condition_LPS_vs_Control", "typeSS.conditionLPS")))
res_LSvsCS <- results(dds_int, name = "typeLS.conditionLPS")
res_SSvsCS <- results(dds_int, name = "typeSS.conditionLPS")




#### PART 4: Early Visualizations ----------------------------------------------


## ---- Heatmaps comparing models ----

#mean Sd Plot
meanSdPlot(assay(vsd))


# Shared annotation + column order (grouped by line, then treatment)
annot <- as.data.frame(colData(vsd)[, c("condition", "type")])
ann_colors <- list(condition = c(Control = "grey75", LPS = "firebrick"),
                   type      = c(CS = "#1b9e77", LS = "#d95f02", SS = "#7570b3"))
ord <- order(vsd$type, vsd$condition)

### Heatmap 1: Model A - top 50 overall LPS-responsive genes ------------------
resA <- res_LPS_overall[!is.na(res_LPS_overall$padj), ]
sum(resA$padj < 0.05)                                  # number of DEGs (Model A) = 233
topA <- head(rownames(resA)[order(resA$padj)], 50)

matA <- assay(vsd)[topA, ord]
matA <- matA - rowMeans(matA)                          # center each gene

pheatmap(matA,
         annotation_col = annot, annotation_colors = ann_colors,
         cluster_cols = FALSE, show_colnames = FALSE, fontsize_row = 6,
         main = "Model A: top 50 LPS-responsive genes (overall)")

### Heatmap 2: Model B - top 50 genes with line-specific LPS responses --------
# A gene counts if its LPS response in LS or SS differs from CS
padjInt <- pmin(res_LSvsCS$padj, res_SSvsCS$padj, na.rm = TRUE)
names(padjInt) <- rownames(res_LSvsCS)
sum(padjInt < 0.05, na.rm = TRUE)                      # number of interaction genes (181)
topB <- head(names(sort(padjInt)), 50)

matB <- assay(vsd)[topB, ord]
matB <- matB - rowMeans(matB)

pheatmap(matB,
         annotation_col = annot, annotation_colors = ann_colors,
         cluster_cols = FALSE, show_colnames = FALSE, fontsize_row = 6,
         main = "Model B: top 50 genes with line-specific LPS responses")

### Heatmap 3: top 50 size-selection genes -------------------------------------
resC <- res_sel_any[!is.na(res_sel_any$padj), ]
topC <- head(rownames(resC)[order(resC$padj)], 50)

ordC   <- order(vsd$type, vsd$rep, vsd$condition)
annotC <- as.data.frame(colData(vsd)[, c("condition", "type", "rep")])

matC <- assay(vsd)[topC, ordC]
matC <- matC - rowMeans(matC)

pheatmap(matC,
         annotation_col = annotC, annotation_colors = ann_colors,
         cluster_cols = FALSE, show_colnames = FALSE, fontsize_row = 6,
         main = "Size selection: top 50 genes differing among lines")

## ---- PCA plots ----

# Run PCA once (top 500 most variable genes, the DESeq2 default)
pcaData <- plotPCA(vsd, intgroup = c("condition", "type", "rep"),
                   ntop = 500, returnData = TRUE)
percentVar <- round(100 * attr(pcaData, "percentVar"))
xlab_pc1 <- paste0("PC1: ", percentVar[1], "% variance")
ylab_pc2 <- paste0("PC2: ", percentVar[2], "% variance")

cond_cols <- c(Control = "grey50", LPS = "firebrick")
type_cols <- c(CS = "#1b9e77", LS = "#d95f02", SS = "#7570b3")

### PCA 1: Control vs LPS ------------------------------------------------------
pca_cond <- ggplot(pcaData, aes(PC1, PC2, color = condition)) +
  geom_point(size = 3, alpha = 0.8) +
  stat_ellipse(level = 0.95, linetype = 2) +
  scale_color_manual(values = cond_cols) +
  labs(x = xlab_pc1, y = ylab_pc2, title = "Treatment: Control vs LPS") +
  theme_bw()

### PCA 2: SS vs CS vs LS -----------------------------------------------------
pca_type <- ggplot(pcaData, aes(PC1, PC2, color = type)) +
  geom_point(size = 3, alpha = 0.8) +
  stat_ellipse(level = 0.95, linetype = 2) +
  scale_color_manual(values = type_cols) +
  labs(x = xlab_pc1, y = ylab_pc2, title = "Size selection: SS vs CS vs LS") +
  theme_bw()

### PCA 3: Combined -----------------------------------------------------------
pca_both <- ggplot(pcaData, aes(PC1, PC2, color = type, shape = condition)) +
  geom_point(size = 3, alpha = 0.8) +
  scale_color_manual(values = type_cols) +
  scale_shape_manual(values = c(Control = 16, LPS = 17)) +
  labs(x = xlab_pc1, y = ylab_pc2, title = "Combined: line x treatment") +
  theme_bw()

pca_cond
pca_type
pca_both

# All three side by side
ggarrange(pca_cond, pca_type, pca_both, ncol = 3, labels = c("A", "B", "C"))

# Save for your report
# ggsave("PCA_combined.pdf", ggarrange(pca_cond, pca_type, pca_both, ncol = 3),
#         width = 15, height = 5)

## Replicates

pca_rep <- ggplot(pcaData, aes(PC1, PC2, color = type, shape = rep)) +
  geom_point(size = 3) +
  scale_color_manual(values = type_cols) +
  scale_shape_manual(values = c(LS1 = 16, LS2 = 1, RS1 = 17, RS2 = 2, SS1 = 15, SS2 = 0)) +
  facet_wrap(~ condition) +
  labs(x = xlab_pc1, y = ylab_pc2, title = "Replicate lines, split by treatment") +
  theme_bw()
pca_rep


## ---- Significant gene sets ----


# Helper: get significant genes, optionally split by direction
sig <- function(res, alpha = 0.05, dir = c("all", "up", "down")) {
  dir <- match.arg(dir)
  r <- res[!is.na(res$padj) & res$padj < alpha, ]
  if (dir == "up")   r <- r[r$log2FoldChange > 0, ]
  if (dir == "down") r <- r[r$log2FoldChange < 0, ]
  rownames(r)
}

### LPS-responsive genes in each line ------------------------------------------
lps_sets <- list(CS = sig(res_CS), LS = sig(res_LS), SS = sig(res_SS))
lengths(lps_sets)

# Same, split by direction
sapply(list(CS = res_CS, LS = res_LS, SS = res_SS),
       function(r) c(up = length(sig(r, dir = "up")), down = length(sig(r, dir = "down"))))

### Size-selection differences (pairwise line comparisons) ---------------------
sel_sets <- list(`LS vs CS` = sig(res_sel_LSvsCS),
                 `SS vs CS` = sig(res_sel_SSvsCS),
                 `LS vs SS` = sig(res_sel_LSvsSS))
lengths(sel_sets)

## ---- UpSet plots ----
# Bars on top = genes found in exactly that combination of sets (each gene counted once).
# Bars on the left = total DEGs in each set. Rows appear in the order the sets are listed.
make_upset <- function(sets, bar_cols = "grey50") {
  bar_cols <- rep_len(bar_cols, length(sets))
  keep     <- lengths(sets) > 0                      # UpSetR cannot draw an empty set
  if (any(!keep)) message("No DEGs, so not drawn: ", paste(names(sets)[!keep], collapse = ", "))
  sets <- sets[keep]; bar_cols <- bar_cols[keep]
  if (length(sets) < 2) { message("Fewer than 2 sets with DEGs - no UpSet plot"); return(NULL) }
  upset(fromList(sets),
        sets = rev(names(sets)), keep.order = TRUE,  # UpSetR draws from the bottom up
        nintersects = NA, order.by = "freq",
        sets.bar.color = rev(bar_cols), main.bar.color = "grey30", matrix.color = "grey20",
        mainbar.y.label = "Number of DEGs", sets.x.label = "Total DEGs",
        mb.ratio = c(0.65, 0.35), point.size = 2.5, line.size = 0.7,
        text.scale = c(1.4, 1.2, 1.3, 1.1, 1.3, 1.2))
}

### UpSet 1: size-selection differences (pairwise line comparisons)
upset_sel <- make_upset(sel_sets[c("LS vs CS", "SS vs CS", "LS vs SS")])
upset_sel

### UpSet 2: LPS-responsive genes in each line, split by direction (red = up, blue = down)
lps_dir_sets <- list(CS_up   = sig(res_CS, dir = "up"),
                     LS_up   = sig(res_LS, dir = "up"),
                     SS_up   = sig(res_SS, dir = "up"),
                     CS_down = sig(res_CS, dir = "down"),
                     LS_down = sig(res_LS, dir = "down"),
                     SS_down = sig(res_SS, dir = "down"))
upset_lps <- make_upset(lps_dir_sets, bar_cols = rep(c("firebrick", "steelblue"), each = 3))
upset_lps

### Genes significant in each model --------------------------------------------
model_sets <- list(`LPS overall (A)`        = sig(res_LPS_overall),
                   `Line x LPS (B)`         = names(padjInt)[which(padjInt < 0.05)],
                   `Size selection (C)`     = sig(res_sel_any))
lengths(model_sets)

### Pull out the gene lists behind the overlaps --------------------------------
shared_all_lines <- Reduce(intersect, lps_sets)                   # LPS genes in all 3 lines
only_CS <- setdiff(lps_sets$CS, union(lps_sets$LS, lps_sets$SS))  # CS-only
only_LS <- setdiff(lps_sets$LS, union(lps_sets$CS, lps_sets$SS))
only_SS <- setdiff(lps_sets$SS, union(lps_sets$CS, lps_sets$LS))
length(shared_all_lines); length(only_CS); length(only_LS); length(only_SS)

#write.csv(data.frame(gene = shared_all_lines), "LPS_shared_all_lines.csv", row.names = FALSE)

#### PART 5: TopGO Enrichment --------------------------------------------------




# Check what kind of gene IDs you have
head(rownames(dds))
# "ENSDARG00000..."  -> id_type = "ensembl"
# gene names (e.g. "il1b") -> id_type = "symbol"
# numbers           -> id_type = "entrez"

### Function: run topGO on any DESeq2 results object --------------------------
run_topGO <- function(res, alpha = 0.05, dir = c("all", "up", "down"),
                      ontology = "BP", id_type = "ensembl",
                      gene2GO = NULL, nodeSize = 10, topN = 30) {
  dir <- match.arg(dir)
  
  # Universe = all genes that were actually tested (padj not NA)
  res <- res[!is.na(res$padj), ]
  ids <- sub("\\.\\d+$", "", rownames(res))           # strip Ensembl version suffix
  
  sig <- res$padj < alpha
  if (dir == "up")   sig <- sig & res$log2FoldChange > 0
  if (dir == "down") sig <- sig & res$log2FoldChange < 0
  
  geneList <- factor(as.integer(sig), levels = c(0, 1))
  names(geneList) <- ids
  geneList <- geneList[!duplicated(names(geneList))]
  
  if (sum(geneList == 1) < 5) {
    message("Fewer than 5 significant genes - skipping")
    return(NULL)
  }
  
  # Build the topGO object (org.Dr.eg.db by default, or a custom gene2GO file)
  if (is.null(gene2GO)) {
    GOdata <- new("topGOdata", ontology = ontology, allGenes = geneList,
                  nodeSize = nodeSize, annot = annFUN.org,
                  mapping = "org.Dr.eg.db", ID = id_type)
  } else {
    GOdata <- new("topGOdata", ontology = ontology, allGenes = geneList,
                  nodeSize = nodeSize, annot = annFUN.gene2GO, gene2GO = gene2GO)
  }
  
  message("Annotated genes in universe: ", numGenes(GOdata),
          " | significant annotated: ", length(sigGenes(GOdata)))
  
  # Two tests: classic (each term independent) and weight01 (accounts for GO hierarchy)
  fis_classic <- runTest(GOdata, algorithm = "classic",  statistic = "fisher")
  fis_weight  <- runTest(GOdata, algorithm = "weight01", statistic = "fisher")
  
  tab <- GenTable(GOdata, classicFisher = fis_classic, weight01Fisher = fis_weight,
                  orderBy = "weight01Fisher", ranksOf = "classicFisher",
                  topNodes = topN, numChar = 100)
  tab$classicFisher  <- as.numeric(sub("< ", "", tab$classicFisher))
  tab$weight01Fisher <- as.numeric(sub("< ", "", tab$weight01Fisher))
  tab$Enrichment     <- tab$Significant / tab$Expected
  
  list(GOdata = GOdata, table = tab)
}

### Helper: which significant genes are in a given GO term? -------------------
genes_in_term <- function(go_result, GO_ID) {
  intersect(genesInTerm(go_result$GOdata, GO_ID)[[1]], sigGenes(go_result$GOdata))
}

### Helper: dot plot of top terms ---------------------------------------------
plot_GO <- function(go_result, title, n = 20, p_cut = 0.05) {
  if (is.null(go_result)) return(NULL)
  df <- go_result$table %>%
    filter(weight01Fisher < p_cut) %>%
    slice_head(n = n) %>%
    mutate(Term = factor(Term, levels = rev(Term)))
  if (nrow(df) == 0) { message("No terms with p < ", p_cut); return(NULL) }
  
  ggplot(df, aes(x = -log10(weight01Fisher), y = Term,
                 size = Significant, color = Enrichment)) +
    geom_point() +
    scale_color_gradient(low = "steelblue", high = "firebrick") +
    labs(x = "-log10(p, weight01 Fisher)", y = NULL,
         size = "# DEGs", color = "Obs/Exp", title = title) +
    theme_bw(base_size = 12)
}

### Run it ------------------------------------------------------------------

# 1. Genes up-regulated by LPS within LS and within SS (LPS vs Control in that line, Model B)
go_LS_up <- run_topGO(res_LS, dir = "up")
go_SS_up <- run_topGO(res_SS, dir = "up")
go_LS_up$table
go_SS_up$table
plot_GO(go_LS_up, "GO BP: up with LPS in LS")
plot_GO(go_SS_up, "GO BP: up with LPS in SS")

# 2. Size selection: pairwise line comparisons (Model A, controlling for treatment)
# dir = "all" tests up- and down-regulated genes together
go_LSvsSS <- run_topGO(res_sel_LSvsSS, dir = "all")
go_LSvsCS <- run_topGO(res_sel_LSvsCS, dir = "all")
go_SSvsCS <- run_topGO(res_sel_SSvsCS, dir = "all")
plot_GO(go_LSvsSS, "GO BP: LS vs SS")
plot_GO(go_LSvsCS, "GO BP: LS vs CS")
plot_GO(go_SSvsCS, "GO BP: SS vs CS")

# Genes behind a specific term (copy a GO.ID from the table)
# genes_in_term(go_SS_up, "GO:0006954")   # e.g. inflammatory response

setwd(results_dir)

# Save tables
# write.csv(go_LS_up$table,    "GO_LS_LPS_up.csv", row.names = FALSE)
# write.csv(go_SS_up$table,    "GO_SS_LPS_up.csv", row.names = FALSE)
# write.csv(go_LSvsSS$table,   "GO_LS_vs_SS.csv", row.names = FALSE)
# write.csv(go_LSvsCS$table,   "GO_LS_vs_CS.csv", row.names = FALSE)
# write.csv(go_SSvsCS$table,   "GO_SS_vs_CS.csv", row.names = FALSE)





#### PART 6: Save all plots ----------------------------------------------------




## Store plots as objects for saving

### Heatmaps (silent = TRUE builds the plot without drawing it again)
# hm1 <- pheatmap(matA, annotation_col = annot, annotation_colors = ann_colors,
#                  cluster_cols = FALSE, show_colnames = FALSE, fontsize_row = 6,
#                  main = "Model A: top 50 LPS-responsive genes (overall)", silent = TRUE)
# 
# hm2 <- pheatmap(matB, annotation_col = annot, annotation_colors = ann_colors,
#                  cluster_cols = FALSE, show_colnames = FALSE, fontsize_row = 6,
#                  main = "Model B: top 50 genes with line-specific LPS responses", silent = TRUE)
# 
# hm3 <- pheatmap(matC, annotation_col = annotC, annotation_colors = ann_colors,
#                  cluster_cols = FALSE, show_colnames = FALSE, fontsize_row = 6,
#                  main = "Size selection: top 50 genes differing among lines", silent = TRUE)

### PCA panel
# pca_all <- ggarrange(pca_cond, pca_type, pca_both, ncol = 3, labels = c("A", "B", "C"))
# 
# ### GO dot plots
# p_go_LS_up  <- plot_GO(go_LS_up,  "GO BP: up with LPS in LS")
# p_go_SS_up  <- plot_GO(go_SS_up,  "GO BP: up with LPS in SS")
# p_go_LSvsSS <- plot_GO(go_LSvsSS, "GO BP: LS vs SS")
# p_go_LSvsCS <- plot_GO(go_LSvsCS, "GO BP: LS vs CS")
# p_go_SSvsCS <- plot_GO(go_SSvsCS, "GO BP: SS vs CS")

# (results_dir and fig_dir are now set where the outliers are removed)

# Saves any plot type as PDF + PNG:
#   ggplot / ggarrange, pheatmap, grobs, or a function that draws base-R plots
save_fig <- function(x, name, width = 7, height = 6) {
  if (is.null(x)) { message("Skipping ", name, " (no plot)"); return(invisible(NULL)) }
  
  draw <- function() {
    if (is.function(x)) {
      x()
    } else if (inherits(x, "pheatmap")) {
      grid::grid.newpage(); grid::grid.draw(x$gtable)
    } else if (inherits(x, "ggplot")) {
      print(x)
    } else {
      grid::grid.newpage(); grid::grid.draw(x)
    }
  }
  
  pdf(file.path(fig_dir, paste0(name, ".pdf")), width = width, height = height)
  tryCatch(draw(), finally = dev.off())
  
  png(file.path(fig_dir, paste0(name, ".png")), width = width, height = height,
      units = "in", res = 300)
  tryCatch(draw(), finally = dev.off())
  
  message("Saved ", name)
}
#
# ### Part 2: data distributions------------------------------------------------
  # save_fig(function() {
  #   par(mar = c(8, 5, 2, 1))
  #   barplot(colSums(countsTable), names.arg = colnames(countsTable), cex.names = 0.5,
  #           las = 3, ylim = c(0, max(colSums(countsTable)) * 1.05),
  #           ylab = "Total reads")
  #   abline(h = mean(colSums(countsTable)), col = "blue", lwd = 2)
  # }, "01_library_sizes", width = 10, height = 5)
  # 
  # save_fig(function() {
  #   hist(apply(countsTable, 1, mean), xlim = c(0, 1000), ylim = c(0, 25000),
  #        breaks = 10000, main = "Mean counts per gene", xlab = "Mean count")
  # }, "02_gene_mean_histogram")

### Part 4: QC and heatmaps ---------------------------------------------------
# msd <- meanSdPlot(assay(vsd))
# save_fig(msd$gg, "03_meanSdPlot_vst")
# save_fig(hm1, "04_heatmap_ModelA_LPS_overall", width = 8, height = 9)
# save_fig(hm2, "05_heatmap_ModelB_interaction", width = 8, height = 9)
# save_fig(hm3, "06_heatmap_size_selection",     width = 8, height = 9)

# ### PCA ---------------------------------------------------------------------
# save_fig(pca_cond, "08_PCA_treatment")
# save_fig(pca_type, "09_PCA_size_selection")
# save_fig(pca_both, "10_PCA_combined")
# save_fig(pca_all,  "11_PCA_all_panels", width = 18, height = 5)
# save_fig(pca_rep,  "12_PCA_replicate_lines", width = 11, height = 5)
#
# ### UpSet (print() is needed to draw these into a file) ---------------------
# if (!is.null(upset_sel)) save_fig(function() print(upset_sel, newpage = FALSE), "13_upset_size_selection",    width = 8, height = 5)
# if (!is.null(upset_lps)) save_fig(function() print(upset_lps, newpage = FALSE), "14_upset_LPS_by_line_up_down", width = 9, height = 5.5)
#
# ### GO enrichment -----------------------------------------------------------
# save_fig(p_go_LS_up,  "25_GO_LS_LPS_up",     width = 9, height = 7)
# save_fig(p_go_SS_up,  "26_GO_SS_LPS_up",     width = 9, height = 7)
# save_fig(p_go_LSvsSS, "27_GO_LS_vs_SS",      width = 9, height = 7)
# save_fig(p_go_LSvsCS, "28_GO_LS_vs_CS",      width = 9, height = 7)
# save_fig(p_go_SSvsCS, "29_GO_SS_vs_CS",      width = 9, height = 7)

list.files(fig_dir)   # check everything saved




#### PART 7: WGCNA -------------------------------------------------------------




## 7.1 Normalization -----------------------------------------------------------

all(rownames(conds) %in% colnames(dds)) # to see if all samples are present in both
all(rownames(conds) == colnames(dds))   # to see if all samples are in the same order

# perform variance stabilization
dds_norm <- vst(dds)
# dds_norm <- vst(normalized_counts)

# get normalized counts
norm.counts <- assay(dds_norm) %>%
  t()

## 7.2 Network Construction ----------------------------------------------------

# Choose a set of soft-thresholding powers
power <- c(c(1:10), seq(from = 12, to = 50, by = 2))

# Call the network topology analysis function; this step takes a couple minutes,
# so it is cached (runs once, then reloads)
# sft <- cached("sft", pickSoftThreshold(norm.counts,
#                                         powerVector = power,
#                                         networkType = "signed",
#                                         verbose = 5))
# 
# 
# sft.data <- sft$fitIndices

# visualization to pick power
#
# a1 <- ggplot(sft.data, aes(Power, SFT.R.sq, label = Power)) +
#    geom_point() +
#    geom_text(nudge_y = 0.1) +
#    geom_hline(yintercept = 0.8, color = 'red') +
#    labs(x = 'Power', y = 'Scale free topology model fit, signed R^2') +
#    theme_classic()
# 
# 
#  a2 <- ggplot(sft.data, aes(Power, mean.k., label = Power)) +
#    geom_point() +
#    geom_text(nudge_y = 0.1) +
#    labs(x = 'Power', y = 'Mean Connectivity') +
#    theme_classic()
# 
# 
# grid.arrange(a1, a2, nrow = 2)
# going with 12

# convert matrix to numeric
norm.counts[] <- sapply(norm.counts, as.numeric)

soft_power <- 12
temp_cor <- cor
cor <- WGCNA::cor # use the 'cor' function from the WGCNA package

# this step also takes a few minutes; ideally your maxBlockSize is larger than your number of genes to run the memory-intensive network construction all at once.
# FIX: saved under a new name, so the old 37-sample bwnet.rds is neither loaded nor overwritten.
# If you change any setting here, change the name too (or delete the .rds), or the old network reloads.
cache_dir <- "~/projects/eco_genomics_2026/final_project/rds_cache_no_outliers"
stopifnot(nrow(norm.counts) == 33)     # 33 samples = outliers removed

rm(bwnet)                              # so the old network can't be reused
bwnet <- cached("bwnet_power12_signed", blockwiseModules(norm.counts,
                                                         networkType = "signed",
                                                         TOMType = "signed",
                                                         power = 12,
                                                         maxBlockSize = 26000,
                                                         minModuleSize = 30,
                                                         reassignThreshold = 0,
                                                         mergeCutHeight = 0.25,
                                                         numericLabels = FALSE,
                                                         randomSeed = 1234,
                                                         verbose = 3))
cor <- stats::cor

# Check it worked
file.exists(file.path(cache_dir, "bwnet_power12_signed.rds"))   # should be TRUE
table(bwnet$colors)                                             # should differ from black 350, purple 147

# TOMtype (Topological Overlap Matrix type) parameter - unsigned - doesn't consider positive/negative co-expression
# signed - when you want to consider the direction of co-expression interaction, e.g., activating or inhibiting
# WGCNA often uses a dendrogram-based approach to identify modules. The choice of the
# height cut in the dendrogram can determine the number of modules. Selecting a higher
# cut height results in fewer, larger modules, while a lower cut height leads to more,
# smaller modules.

# FIX: removed readRDS("bwnet.rds"), which replaced the new network with the old one
stopifnot(nrow(bwnet$MEs) == nrow(norm.counts),
          setequal(names(bwnet$colors), colnames(norm.counts)))

cor <- temp_cor   # put base R cor() back; WGCNA's version was only needed for blockwiseModules

## 7.3 Module Eigengenes -------------------------------------------------------
module_eigengenes <- orderMEs(bwnet$MEs)   # order modules so similar ones sit together
head(module_eigengenes)

# get number of genes for each module
table(bwnet$colors)

# Plot the dendrogram and the module colors before and after merging underneath
plotDendroAndColors(bwnet$dendrograms[[1]], cbind(bwnet$unmergedColors, bwnet$colors),
                    c("unmerged", "merged"),
                    dendroLabels = FALSE,
                    addGuide = TRUE,
                    hang= 0.03,
                    guideHang = 0.05)

## Module sizes (grey = unassigned genes, so it is left out)
mod_sizes <- table(bwnet$colors)
n_grey    <- sum(bwnet$colors == "grey")
mod_sizes <- mod_sizes[names(mod_sizes) != "grey"]

sort(mod_sizes, decreasing = TRUE)            # genes in each module
c(n_modules = length(mod_sizes),
  mean      = round(mean(mod_sizes), 1),
  median    = median(mod_sizes),
  smallest  = min(mod_sizes),
  largest   = max(mod_sizes),
  unassigned_grey = n_grey)

# grey module = all genes that doesn't fall into other modules were assigned to the grey module
# with higher soft power, more genes fall into the grey module

# Drop grey for the trait analyses (it is "unassigned", not a real module)
MEs <- module_eigengenes[, colnames(module_eigengenes) != "MEgrey", drop = FALSE]
ncol(MEs)   # number of real modules:

## 7.4 Relate modules to traits ------------------------------------------------
# Traits are built from the sample table (conds). Categorical variables are coded 0/1.
#   LPS        : 1 = LPS, 0 = Control (all lines)
#   CS/LS/SS   : 1 = sample is from that line
#   size_sel   : SS = -1, CS = 0, LS = 1 (direction of size selection)
#   LPS_in_XX  : LPS vs Control within one line only (other lines = NA),
#                i.e. the module-level version of res_CS / res_LS / res_SS

meta <- conds[rownames(MEs), ]      # same sample order as the eigengenes
all(rownames(meta) == rownames(MEs))

is_lps <- as.integer(meta$condition == "LPS")
traits <- data.frame(
  LPS       = is_lps,
  CS        = as.integer(meta$type == "CS"),
  LS        = as.integer(meta$type == "LS"),
  SS        = as.integer(meta$type == "SS"),
  size_sel  = unname(c(SS = -1, CS = 0, LS = 1)[as.character(meta$type)]),
  LPS_in_CS = ifelse(meta$type == "CS", is_lps, NA),
  LPS_in_LS = ifelse(meta$type == "LS", is_lps, NA),
  LPS_in_SS = ifelse(meta$type == "SS", is_lps, NA),
  row.names = rownames(meta))
head(traits)

# Define numbers of genes and samples
nSamples <- nrow(norm.counts)
nGenes   <- ncol(norm.counts)

# corAndPvalue uses the right n for each column (the LPS_in_XX traits only use ~12 samples)
mt <- corAndPvalue(MEs, traits, use = "pairwise.complete.obs")
module.trait.corr       <- mt$cor
module.trait.corr.pvals <- mt$p
module.trait.padj       <- matrix(p.adjust(mt$p, method = "BH"), nrow = nrow(mt$p),
                                  dimnames = dimnames(mt$p))   # FDR across all module x trait tests
round(module.trait.corr, 2)
signif(module.trait.padj, 2)

# visualize module-trait association as a heatmap
heatmap.data <- merge(MEs, traits, by = 'row.names')
heatmap.data <- heatmap.data %>%
  tibble::column_to_rownames(var = 'Row.names')
names(heatmap.data)

# Same plot as the pheatmap version below (which is the one that gets saved)
# CorLevelPlot(heatmap.data,
#              x = names(traits),
#              y = names(MEs),
#              corUSE = "pairwise.complete.obs",
#              col = c("blue1", "skyblue", "white", "pink", "red"),
#              main = "Module-trait correlations")

# Same heatmap with pheatmap (easier to save): r in each cell, stars = raw p-value
stars <- ifelse(mt$p < 0.001, "***", ifelse(mt$p < 0.01, "**", ifelse(mt$p < 0.05, "*", "")))
cell_lab <- matrix(paste0(sprintf("%.2f", mt$cor), stars),
                   nrow = nrow(mt$cor), dimnames = dimnames(mt$cor))

hm_wgcna <- pheatmap(mt$cor,
                     color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
                     breaks = seq(-1, 1, length.out = 101),
                     cluster_rows = FALSE, cluster_cols = FALSE,
                     display_numbers = cell_lab, number_color = "black",
                     fontsize_number = 7, gaps_col = c(1, 5),
                     main = "Module-trait correlations (* p<0.05, ** p<0.01, *** p<0.001)",
                     silent = TRUE)
grid::grid.newpage(); grid::grid.draw(hm_wgcna$gtable)

mods <- sub("^ME", "", rownames(mt$cor))
trs  <- colnames(mt$cor)

wgcna_stats <- data.frame(
  module  = rep(mods, times = length(trs)),
  n_genes = rep(as.integer(table(bwnet$colors)[mods]), times = length(trs)),
  trait   = rep(trs, each = length(mods)),
  n_fish  = rep(colSums(!is.na(traits[, trs])), each = length(mods)),
  r       = round(as.vector(mt$cor), 2),
  p       = signif(as.vector(mt$p), 3),
  padj    = signif(as.vector(module.trait.padj), 3))

# the four modules you are reporting
subset(wgcna_stats, module %in% c("red", "midnightblue", "purple", "lightyellow"))

# everything starred on the heatmap, strongest first
starred <- subset(wgcna_stats, p < 0.05)
starred[order(starred$p), ]

# how many hold up after correcting for multiple tests
c(starred = sum(wgcna_stats$p < 0.05), FDR = sum(wgcna_stats$padj < 0.05))

write.csv(wgcna_stats, file.path(results_dir, "WGCNA_module_trait_stats.csv"), row.names = FALSE)

## 7.5 GO enrichment of selected modules ---------------------------------------
# Module genes vs. all genes in the network (run_topGO() and plot_GO() are from Part 5).
# Colors are reassigned whenever the network is rebuilt, so re-check these names
# against the module-trait heatmap each time.
module_colors <- bwnet$colors[colnames(norm.counts)]      # module of each gene

go_mods <- c("red", "midnightblue", "purple", "lightyellow")
if (!all(go_mods %in% module_colors))
  stop("Not a module in this network: ",
       paste(setdiff(go_mods, module_colors), collapse = ", "))
table(module_colors)[go_mods]                             # genes per module

module_GO <- function(mod) {
  # run_topGO() expects DESeq2-style columns: padj 0 marks genes in the module, 1 all others
  # (log2FoldChange is a placeholder, not used when dir = "all")
  in_mod <- data.frame(padj = ifelse(module_colors == mod, 0, 1),
                       log2FoldChange = 0,
                       row.names = names(module_colors))
  run_topGO(in_mod, dir = "all")
}

# Same dot plot as Part 5, but the dots count module genes, not DEGs
plot_module_GO <- function(go_result, title) {
  p_mod <- plot_GO(go_result, title)
  if (is.null(p_mod)) return(NULL)
  p_mod + labs(size = "# module genes")
}

go_red          <- module_GO("red")
go_midnightblue <- module_GO("midnightblue")
go_purple       <- module_GO("purple")
go_lightyellow  <- module_GO("lightyellow")

go_red$table
go_midnightblue$table
go_purple$table
go_lightyellow$table

p_go_red          <- plot_module_GO(go_red,          "GO BP: red module")
p_go_midnightblue <- plot_module_GO(go_midnightblue, "GO BP: midnight blue module")
p_go_purple       <- plot_module_GO(go_purple,       "GO BP: purple module")
p_go_lightyellow  <- plot_module_GO(go_lightyellow,  "GO BP: light yellow module")

p_go_red
p_go_midnightblue
p_go_purple
p_go_lightyellow

# Genes behind a specific term (copy a GO.ID from the table)
# genes_in_term(go_purple, "GO:0006954")

## 7.6 Top 10 genes in the purple and midnight blue modules --------------------
# Ranked by |kME| (module membership = correlation of a gene with its module eigengene),
# so these are the genes that follow the module's overall pattern most closely.
# The ranking does not use LPS or line; those columns are there for context.
kME <- as.matrix(signedKME(norm.counts, module_eigengenes))   # genes x "kME<color>"

top_module_table <- function(mod, n = 10) {
  k   <- kME[names(module_colors)[module_colors == mod], paste0("kME", mod)]
  k   <- head(k[order(-abs(k))], n)
  g   <- names(k)
  ids <- sub("\\.\\d+$", "", g)
  symbol    <- unname(AnnotationDbi::mapIds(org.Dr.eg.db, keys = ids, column = "SYMBOL",
                                            keytype = "ENSEMBL", multiVals = "first"))
  gene_name <- unname(AnnotationDbi::mapIds(org.Dr.eg.db, keys = ids, column = "GENENAME",
                                            keytype = "ENSEMBL", multiVals = "first"))
  data.frame(
    module        = mod,
    rank          = seq_along(g),
    symbol        = ifelse(is.na(symbol), g, symbol),      # Ensembl ID if no symbol
    name          = ifelse(is.na(gene_name), "", gene_name),
    kME           = round(unname(k), 3),
    log2FC_LPS    = round(res_LPS_overall[g, "log2FoldChange"], 2),   # Model A
    padj_LPS      = signif(res_LPS_overall[g, "padj"], 2),
    log2FC_LSvsCS = round(res_sel_LSvsCS[g, "log2FoldChange"], 2),
    log2FC_SSvsCS = round(res_sel_SSvsCS[g, "log2FoldChange"], 2),
    padj_line     = signif(res_sel_any[g, "padj"], 2),     # any difference among lines (Model C)
    ensembl       = g)
}

top10_purple       <- top_module_table("purple")
top10_midnightblue <- top_module_table("midnightblue")
print(top10_purple,       row.names = FALSE)
print(top10_midnightblue, row.names = FALSE)

### Same tables as figures (for Canva) -----------------------------------------
plot_gene_table <- function(tab, title) {
  show <- data.frame(Rank = tab$rank, Gene = tab$symbol,
                     Name = sapply(tab$name, function(x) paste(strwrap(x, 45), collapse = "\n")),
                     kME = tab$kME,
                     `log2FC LPS` = tab$log2FC_LPS, `padj LPS` = tab$padj_LPS,
                     `padj line` = tab$padj_line, check.names = FALSE)
  arrangeGrob(tableGrob(show, rows = NULL, theme = ttheme_minimal(base_size = 10)),
              top = title)
}
tab_purple       <- plot_gene_table(top10_purple,       "Top 10 genes in the purple module")
tab_midnightblue <- plot_gene_table(top10_midnightblue, "Top 10 genes in the midnight blue module")
grid::grid.newpage(); grid::grid.draw(tab_purple)
grid::grid.newpage(); grid::grid.draw(tab_midnightblue)

## 7.7 Save --------------------------------------------------------------------
# write.csv(data.frame(module = rownames(mt$cor), round(mt$cor, 3)),
#           file.path(results_dir, "WGCNA_module_trait_cor.csv"), row.names = FALSE)
# write.csv(data.frame(module = rownames(mt$p), signif(mt$p, 3)),
#           file.path(results_dir, "WGCNA_module_trait_p.csv"), row.names = FALSE)
# write.csv(go_red$table,          file.path(results_dir, "GO_module_red.csv"),          row.names = FALSE)
# write.csv(go_midnightblue$table, file.path(results_dir, "GO_module_midnightblue.csv"), row.names = FALSE)
# write.csv(go_purple$table,       file.path(results_dir, "GO_module_purple.csv"),       row.names = FALSE)
# write.csv(go_lightyellow$table,  file.path(results_dir, "GO_module_lightyellow.csv"),  row.names = FALSE)
# write.csv(rbind(top10_purple, top10_midnightblue),
#           file.path(results_dir, "WGCNA_top10_purple_midnightblue.csv"), row.names = FALSE)
# 
# save_fig(arrangeGrob(a1, a2, nrow = 2), "35_WGCNA_soft_threshold", width = 7, height = 8)
# save_fig(function() plotDendroAndColors(bwnet$dendrograms[[1]],
#                                         cbind(bwnet$unmergedColors, bwnet$colors),
#                                         c("unmerged", "merged"), dendroLabels = FALSE,
#                                         addGuide = TRUE, hang = 0.03, guideHang = 0.05),
#          "36_WGCNA_dendrogram", width = 10, height = 6)
# save_fig(hm_wgcna,          "37_WGCNA_module_trait_heatmap", width = 9, height = 8)
# save_fig(p_go_red,          "38_GO_module_red",              width = 9, height = 7)
# save_fig(p_go_midnightblue, "39_GO_module_midnightblue",     width = 9, height = 7)
# save_fig(p_go_purple,       "40_GO_module_purple",           width = 9, height = 7)
# save_fig(p_go_lightyellow,  "41_GO_module_lightyellow",      width = 9, height = 7)
# save_fig(tab_purple,        "42_top10_purple_table",         width = 10, height = 6)
# save_fig(tab_midnightblue,  "43_top10_midnightblue_table",   width = 10, height = 6)
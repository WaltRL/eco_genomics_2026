--------------------------------------------------------------------------------
###Final Project - Zebra Fish Transcriptomics Analysis
--------------------------------------------------------------------------------

#anva Link for Figures: https://canva.link/u71fid4tng8kdgx
  
  
##Part 1: Creating Counts Matrix
--------------------------------------------------------------------------------
  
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
library(eulerr)
library(gridExtra)
library(UpSetR)
library(dplyr)
library(topGO)
library(org.Dr.eg.db)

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


###########
## Part 2: Starting to look inside and exploring data distributions
###########


##Importing Data

countsTable <- counts(ddsHTSeq)
head(countsTable)
dim(countsTable) #[1] 32520 37

# Let's see how many reads we have from each sample
colSums(countsTable)
mean(colSums(countsTable)) #20936080

barplot(colSums(countsTable), names.arg=colnames(countsTable),cex.names=0.5, las=3,ylim = c(0, max(colSums(countsTable)) * 1.05))
abline(h=mean(colSums(countsTable)), col="blue", lwd=2)

apply(countsTable,2,mean) # 2 in the apply function does the action across columns
apply(countsTable,1,mean) # 1 in the apply function does the action across rows
hist(apply(countsTable,1,mean),xlim=c(0,1000), ylim=c(0,25000),breaks=10000)

##########
## Part 3: Working with DESeq
##########

conds <- as.data.frame(colData(ddsHTSeq))
conds$condition <- factor(conds$condition, levels = c("Control", "LPS"))
conds$type <- factor(conds$type)

dds <- DESeqDataSetFromMatrix(countData = countsTable,
                              colData   = conds,
                              design    = ~ type + condition)

# Filter once, so both models use the same genes
dds <- dds[rowSums(counts(dds) >= 10) >= 6, ]
nrow(dds) #18676

# Model A: overall LPS effect (averaged across lines, controlling for line)
dds_main <- dds
design(dds_main) <- ~ type + condition
dds_main <- DESeq(dds_main)
resultsNames(dds_main)
res_LPS_overall <- results(dds_main, name = "condition_LPS_vs_Control")
summary(res_LPS_overall)

# Model B: line-specific LPS responses (interaction)
dds_int <- dds
design(dds_int) <- ~ type + condition + type:condition
dds_int <- DESeq(dds_int)
resultsNames(dds_int)
#[1] "Intercept"                "type_LS_vs_CS"            "type_SS_vs_CS"           
#[4] "condition_LPS_vs_Control" "typeLS.conditionLPS"      "typeSS.conditionLPS"   

# Model C: size-selection effect on its own ------------------------------------

## C1. Does expression differ among lines at all? (LRT: LS vs CS vs SS together)
dds_sel <- dds
design(dds_sel) <- ~ type + condition
dds_sel <- DESeq(dds_sel, test = "LRT", reduced = ~ condition)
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

##########
## Part 4: Early Visualizations
##########

#mean Sd Plot
vsd <- vst(dds, blind = TRUE)
meanSdPlot(assay(vsd))

## ---- Heatmaps comparing models ----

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

### Heatmap 3: LPS log2 fold-change compared across models --------------------
lfc <- data.frame(Overall = res_LPS_overall$log2FoldChange,
                  CS      = res_CS$log2FoldChange,
                  LS      = res_LS$log2FoldChange,
                  SS      = res_SS$log2FoldChange,
                  row.names = rownames(res_LPS_overall))

genes <- unique(c(topA, topB))
matFC <- as.matrix(lfc[genes, ])

lim   <- min(5, max(abs(matFC), na.rm = TRUE))         # cap extreme values at +/-5
matFC <- pmax(pmin(matFC, lim), -lim)
brks  <- seq(-lim, lim, length.out = 101)

rowAnnot <- data.frame(source = ifelse(genes %in% topA & genes %in% topB, "Both",
                                       ifelse(genes %in% topA, "Model A", "Model B")),
                       row.names = genes)

pheatmap(matFC,
         color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
         breaks = brks,
         cluster_cols = FALSE,
         annotation_row = rowAnnot,
         fontsize_row = 5,
         main = "LPS log2 fold-change: overall vs. each line")

### Heatmap 4: top 50 size-selection genes -------------------------------------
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
#        width = 15, height = 5)

## Replicates

pca_rep <- ggplot(pcaData, aes(PC1, PC2, color = type, shape = rep)) +
  geom_point(size = 3) +
  scale_color_manual(values = type_cols) +
  scale_shape_manual(values = c(LS1 = 16, LS2 = 1, RS1 = 17, RS2 = 2, SS1 = 15, SS2 = 0)) +
  facet_wrap(~ condition) +
  labs(x = xlab_pc1, y = ylab_pc2, title = "Replicate lines, split by treatment") +
  theme_bw()
pca_rep


## ---- Euler plots ----


# Helper: get significant genes, optionally split by direction
sig <- function(res, alpha = 0.05, dir = c("all", "up", "down")) {
  dir <- match.arg(dir)
  r <- res[!is.na(res$padj) & res$padj < alpha, ]
  if (dir == "up")   r <- r[r$log2FoldChange > 0, ]
  if (dir == "down") r <- r[r$log2FoldChange < 0, ]
  rownames(r)
}

type_cols <- c(CS = "#1b9e77", LS = "#d95f02", SS = "#7570b3")

### Euler 1: LPS-responsive genes in each line ---------------------------------
lps_sets <- list(CS = sig(res_CS), LS = sig(res_LS), SS = sig(res_SS))
lengths(lps_sets)

fit1 <- euler(lps_sets, shape = "ellipse")
e1 <- plot(fit1, quantities = TRUE,
           fills = list(fill = unname(type_cols), alpha = 0.6),
           main = "LPS-responsive genes by line")
e1

### Euler 2: same, split into up- and down-regulated ---------------------------
fit_up   <- euler(list(CS = sig(res_CS, dir = "up"),
                       LS = sig(res_LS, dir = "up"),
                       SS = sig(res_SS, dir = "up")), shape = "ellipse")
fit_down <- euler(list(CS = sig(res_CS, dir = "down"),
                       LS = sig(res_LS, dir = "down"),
                       SS = sig(res_SS, dir = "down")), shape = "ellipse")

e_up   <- plot(fit_up,   quantities = TRUE, fills = list(fill = unname(type_cols), alpha = 0.6),
               main = "Up with LPS")
e_down <- plot(fit_down, quantities = TRUE, fills = list(fill = unname(type_cols), alpha = 0.6),
               main = "Down with LPS")
grid.arrange(e_up, e_down, ncol = 2)

### Euler 3: size-selection differences (pairwise line comparisons) ------------
sel_sets <- list(`LS vs CS` = sig(res_sel_LSvsCS),
                 `SS vs CS` = sig(res_sel_SSvsCS),
                 `LS vs SS` = sig(res_sel_LSvsSS))
lengths(sel_sets)

fit3 <- euler(sel_sets, shape = "ellipse")
e3 <- plot(fit3, quantities = TRUE,
           fills = list(fill = c("#d95f02", "#7570b3", "grey60"), alpha = 0.6),
           main = "Genes differing between size-selected lines")
e3

### Euler 4: overlap across models ---------------------------------------------
model_sets <- list(`LPS overall (A)`        = sig(res_LPS_overall),
                   `Line x LPS (B)`         = names(padjInt)[which(padjInt < 0.05)],
                   `Size selection (C)`     = sig(res_sel_any))
lengths(model_sets)

fit4 <- euler(model_sets, shape = "ellipse")
e4 <- plot(fit4, quantities = TRUE,
           fills = list(fill = c("firebrick", "goldenrod", "steelblue"), alpha = 0.5),
           main = "Genes significant in each model")
e4

# Save: e.g.
# pdf("Euler_plots.pdf", width = 12, height = 10)
# grid.arrange(e1, e3, e4, ncol = 2); grid.arrange(e_up, e_down, ncol = 2)
# dev.off()

### Pull out the gene lists behind the overlaps --------------------------------
shared_all_lines <- Reduce(intersect, lps_sets)                   # LPS genes in all 3 lines
only_CS <- setdiff(lps_sets$CS, union(lps_sets$LS, lps_sets$SS))  # CS-only
only_LS <- setdiff(lps_sets$LS, union(lps_sets$CS, lps_sets$SS))
only_SS <- setdiff(lps_sets$SS, union(lps_sets$CS, lps_sets$LS))
length(shared_all_lines); length(only_CS); length(only_LS); length(only_SS)

# write.csv(data.frame(gene = shared_all_lines), "LPS_shared_all_lines.csv", row.names = FALSE)

## ---- UpSet plots ----

# Helper: drop empty sets (UpSetR errors on sets with 0 genes)
nonEmpty <- function(x) x[lengths(x) > 0]

### UpSet 1: LPS-responsive genes by line --------------------------------------
lps_list <- nonEmpty(list(CS = sig(res_CS),
                          LS = sig(res_LS),
                          SS = sig(res_SS)))
lengths(lps_list)

upset(fromList(lps_list),
      sets = rev(names(lps_list)), keep.order = TRUE,   # fixes set order, so colours match
      order.by = "freq",
      main.bar.color = "grey30",
      sets.bar.color = rev(unname(type_cols[names(lps_list)])),
      mainbar.y.label = "Number of LPS DEGs",
      sets.x.label = "Total DEGs per line",
      text.scale = 1.4)

### UpSet 2: up vs down in each line (6 sets) ----------------------------------
dir_list <- nonEmpty(list(CS_up   = sig(res_CS, dir = "up"),
                          LS_up   = sig(res_LS, dir = "up"),
                          SS_up   = sig(res_SS, dir = "up"),
                          CS_down = sig(res_CS, dir = "down"),
                          LS_down = sig(res_LS, dir = "down"),
                          SS_down = sig(res_SS, dir = "down")))
lengths(dir_list)

upset(fromList(dir_list),
      nsets = length(dir_list),
      sets = rev(names(dir_list)), keep.order = TRUE,
      order.by = "freq",
      main.bar.color = "grey30",
      sets.bar.color = rev(ifelse(grepl("_up", names(dir_list)), "firebrick", "steelblue")),
      mainbar.y.label = "Number of DEGs",
      sets.x.label = "Total DEGs",
      text.scale = 1.3)

### UpSet 3: size-selection comparisons ---------------------------------------
sel_list <- nonEmpty(list(`LS vs CS` = sig(res_sel_LSvsCS),
                          `SS vs CS` = sig(res_sel_SSvsCS),
                          `LS vs SS` = sig(res_sel_LSvsSS)))

upset(fromList(sel_list),
      order.by = "freq",
      main.bar.color = "grey30",
      sets.bar.color = "grey50",
      mainbar.y.label = "Number of DEGs",
      sets.x.label = "Total DEGs",
      text.scale = 1.4)

### UpSet 4: overlap across models --------------------------------------------
model_list <- nonEmpty(list(LPS_overall = sig(res_LPS_overall),
                            LinexLPS    = names(padjInt)[which(padjInt < 0.05)],
                            SizeSel     = sig(res_sel_any)))

upset(fromList(model_list),
      sets = rev(names(model_list)), keep.order = TRUE,
      order.by = "freq",
      main.bar.color = "grey30",
      sets.bar.color = rev(c(LPS_overall = "firebrick", LinexLPS = "goldenrod",
                             SizeSel = "steelblue")[names(model_list)]),
      mainbar.y.label = "Number of genes",
      sets.x.label = "Total significant genes",
      text.scale = 1.4)

# Save (UpSetR plots need print() inside pdf())
# pdf("UpSet_LPS_by_line.pdf", width = 8, height = 5)
# print(upset(fromList(lps_list), order.by = "freq"))
# dev.off()

## ---- Scatter Plot ----

lfc_scatter <- function(resX, resY, nameX, nameY, colX, colY, alpha = 0.05) {
  
  # Merge by gene name (safe even if filtering differed)
  df <- merge(
    data.frame(gene = rownames(resX), LFC_X = resX$log2FoldChange, padj_X = resX$padj),
    data.frame(gene = rownames(resY), LFC_Y = resY$log2FoldChange, padj_Y = resY$padj),
    by = "gene") %>%
    filter(!is.na(LFC_X), !is.na(LFC_Y)) %>%
    mutate(SigGroup = case_when(
      padj_X < alpha & padj_Y < alpha ~ "Both",
      padj_X < alpha                  ~ paste(nameX, "only"),
      padj_Y < alpha                  ~ paste(nameY, "only"),
      TRUE                            ~ "Neither"))
  
  # Plot significant genes on top
  levs <- c("Neither", paste(nameX, "only"), paste(nameY, "only"), "Both")
  df$SigGroup <- factor(df$SigGroup, levels = levs)
  df <- arrange(df, SigGroup)
  
  # Correlations: all genes, and only genes significant in at least one line
  r_all <- cor(df$LFC_X, df$LFC_Y)
  sigdf <- filter(df, SigGroup != "Neither")
  r_sig <- if (nrow(sigdf) > 2) cor(sigdf$LFC_X, sigdf$LFC_Y) else NA
  
  cols <- setNames(c("grey80", colX, colY, "purple"), levs)
  lim  <- max(abs(c(df$LFC_X, df$LFC_Y)))   # symmetric axes
  
  p <- ggplot(df, aes(x = LFC_X, y = LFC_Y, color = SigGroup)) +
    geom_hline(yintercept = 0, color = "grey70") +
    geom_vline(xintercept = 0, color = "grey70") +
    geom_point(alpha = 0.6, size = 1.5) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed") +
    annotate("text", x = -lim, y = lim, hjust = 0, vjust = 1,
             label = paste0("r (all genes) = ", round(r_all, 2),
                            "\nr (DEGs) = ", round(r_sig, 2))) +
    scale_color_manual(values = cols, drop = FALSE) +
    coord_fixed(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
    labs(x = paste0("LPS log2FC in ", nameX),
         y = paste0("LPS log2FC in ", nameY),
         color = "", title = paste("LPS response:", nameX, "vs", nameY)) +
    theme_bw(base_size = 14) +
    theme(panel.grid = element_blank())
  
  list(plot = p, data = df)
}

# Make the three comparisons
sc_CS_LS <- lfc_scatter(res_CS, res_LS, "CS", "LS", type_cols[["CS"]], type_cols[["LS"]])
sc_CS_SS <- lfc_scatter(res_CS, res_SS, "CS", "SS", type_cols[["CS"]], type_cols[["SS"]])
sc_SS_LS <- lfc_scatter(res_SS, res_LS, "SS", "LS", type_cols[["SS"]], type_cols[["LS"]])

sc_CS_LS$plot
sc_CS_SS$plot
sc_SS_LS$plot

ggarrange(sc_CS_LS$plot, sc_CS_SS$plot, sc_SS_LS$plot, ncol = 3, labels = c("A", "B", "C"))
# ggsave("LFC_scatter_lines.pdf", width = 18, height = 6)

# How many genes in each category?
table(sc_CS_LS$data$SigGroup)

# Genes significant in both lines but responding in OPPOSITE directions
opp <- sc_CS_LS$data %>% filter(SigGroup == "Both", sign(LFC_X) != sign(LFC_Y))
opp

## #######
## Part 5: TopGO Enrichment
##########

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

# 1. Overall LPS response (Model A), split by direction
go_LPS_up   <- run_topGO(res_LPS_overall, dir = "up")
go_LPS_down <- run_topGO(res_LPS_overall, dir = "down")
go_LPS_up$table
plot_GO(go_LPS_up,   "GO BP: up with LPS (all lines)")
plot_GO(go_LPS_down, "GO BP: down with LPS (all lines)")

# 2. LPS response in each line (Model B)
go_CS_up <- run_topGO(res_CS, dir = "up")
go_LS_up <- run_topGO(res_LS, dir = "up")
go_SS_up <- run_topGO(res_SS, dir = "up")

# 3. Line x LPS interaction genes (Model B)
res_int <- data.frame(padj = padjInt, log2FoldChange = NA, row.names = names(padjInt))
go_int  <- run_topGO(res_int, dir = "all")
plot_GO(go_int, "GO BP: line-specific LPS responses")

# 4. Size-selection genes (Model C)
go_sel <- run_topGO(res_sel_any, dir = "all")
plot_GO(go_sel, "GO BP: genes differing among size-selected lines")

# Genes behind a specific term (copy a GO.ID from the table)
# genes_in_term(go_LPS_up, "GO:0006954")   # e.g. inflammatory response

setwd("~/projects/eco_genomics_2026/final_project/results")

# Save tables
#write.csv(go_LPS_up$table,   "GO_LPS_up.csv",   row.names = FALSE)
#write.csv(go_LPS_down$table, "GO_LPS_down.csv", row.names = FALSE)
#write.csv(go_int$table,      "GO_interaction.csv", row.names = FALSE)
#write.csv(go_sel$table,      "GO_size_selection.csv", row.names = FALSE)

##########
## Part 6: Save all plots
##########

## Store plots as objects for saving

### Heatmaps (silent = TRUE builds the plot without drawing it again)
hm1 <- pheatmap(matA, annotation_col = annot, annotation_colors = ann_colors,
                cluster_cols = FALSE, show_colnames = FALSE, fontsize_row = 6,
                main = "Model A: top 50 LPS-responsive genes (overall)", silent = TRUE)

hm2 <- pheatmap(matB, annotation_col = annot, annotation_colors = ann_colors,
                cluster_cols = FALSE, show_colnames = FALSE, fontsize_row = 6,
                main = "Model B: top 50 genes with line-specific LPS responses", silent = TRUE)

hm3 <- pheatmap(matFC, color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
                breaks = brks, cluster_cols = FALSE, annotation_row = rowAnnot,
                fontsize_row = 5, main = "LPS log2 fold-change: overall vs. each line",
                silent = TRUE)

hm4 <- pheatmap(matC, annotation_col = annotC, annotation_colors = ann_colors,
                cluster_cols = FALSE, show_colnames = FALSE, fontsize_row = 6,
                main = "Size selection: top 50 genes differing among lines", silent = TRUE)

### PCA panel
pca_all <- ggarrange(pca_cond, pca_type, pca_both, ncol = 3, labels = c("A", "B", "C"))

### Euler up/down side by side (arrangeGrob stores it; grid.arrange only draws)
e_updown <- arrangeGrob(e_up, e_down, ncol = 2)

### UpSet plots
up1 <- upset(fromList(lps_list),
             sets = rev(names(lps_list)), keep.order = TRUE, order.by = "freq",
             main.bar.color = "grey30",
             sets.bar.color = rev(unname(type_cols[names(lps_list)])),
             mainbar.y.label = "Number of LPS DEGs", sets.x.label = "Total DEGs per line",
             text.scale = 1.4)

up2 <- upset(fromList(dir_list),
             nsets = length(dir_list), sets = rev(names(dir_list)), keep.order = TRUE,
             order.by = "freq", main.bar.color = "grey30",
             sets.bar.color = rev(ifelse(grepl("_up", names(dir_list)), "firebrick", "steelblue")),
             mainbar.y.label = "Number of DEGs", sets.x.label = "Total DEGs",
             text.scale = 1.3)

up3 <- upset(fromList(sel_list), order.by = "freq",
             main.bar.color = "grey30", sets.bar.color = "grey50",
             mainbar.y.label = "Number of DEGs", sets.x.label = "Total DEGs",
             text.scale = 1.4)

up4 <- upset(fromList(model_list),
             sets = rev(names(model_list)), keep.order = TRUE, order.by = "freq",
             main.bar.color = "grey30",
             sets.bar.color = rev(c(LPS_overall = "firebrick", LinexLPS = "goldenrod",
                                    SizeSel = "steelblue")[names(model_list)]),
             mainbar.y.label = "Number of genes", sets.x.label = "Total significant genes",
             text.scale = 1.4)

### Scatter panel
sc_all <- ggarrange(sc_CS_LS$plot, sc_CS_SS$plot, sc_SS_LS$plot,
                    ncol = 3, labels = c("A", "B", "C"))

### GO dot plots
p_go_up   <- plot_GO(go_LPS_up,   "GO BP: up with LPS (all lines)")
p_go_down <- plot_GO(go_LPS_down, "GO BP: down with LPS (all lines)")
p_go_int  <- plot_GO(go_int,      "GO BP: line-specific LPS responses")
p_go_sel  <- plot_GO(go_sel,      "GO BP: genes differing among size-selected lines")

results_dir <- "~/projects/eco_genomics_2026/final_project/results"
fig_dir     <- file.path(results_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# Saves any plot type as PDF + PNG:
#   ggplot / ggarrange, pheatmap, euler, grobs, UpSet, or a function that draws base-R plots
save_fig <- function(x, name, width = 7, height = 6) {
  if (is.null(x)) { message("Skipping ", name, " (no plot)"); return(invisible(NULL)) }
  
  draw <- function() {
    if (is.function(x)) {
      x()
    } else if (inherits(x, "pheatmap")) {
      grid::grid.newpage(); grid::grid.draw(x$gtable)
    } else if (inherits(x, c("ggplot", "upset"))) {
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

### Part 2: data distributions (base R, so wrapped in functions) --------------
save_fig(function() {
  par(mar = c(8, 5, 2, 1))
  barplot(colSums(countsTable), names.arg = colnames(countsTable), cex.names = 0.5,
          las = 3, ylim = c(0, max(colSums(countsTable)) * 1.05),
          ylab = "Total reads")
  abline(h = mean(colSums(countsTable)), col = "blue", lwd = 2)
}, "01_library_sizes", width = 10, height = 5)

save_fig(function() {
  hist(apply(countsTable, 1, mean), xlim = c(0, 1000), ylim = c(0, 25000),
       breaks = 10000, main = "Mean counts per gene", xlab = "Mean count")
}, "02_gene_mean_histogram")

### Part 4: QC and heatmaps ---------------------------------------------------
msd <- meanSdPlot(assay(vsd))
save_fig(msd$gg, "03_meanSdPlot_vst")
save_fig(hm1, "04_heatmap_ModelA_LPS_overall", width = 8, height = 9)
save_fig(hm2, "05_heatmap_ModelB_interaction", width = 8, height = 9)
save_fig(hm3, "06_heatmap_LFC_by_line",        width = 6, height = 12)
save_fig(hm4, "07_heatmap_size_selection",     width = 8, height = 9)

### PCA ---------------------------------------------------------------------
save_fig(pca_cond, "08_PCA_treatment")
save_fig(pca_type, "09_PCA_size_selection")
save_fig(pca_both, "10_PCA_combined")
save_fig(pca_all,  "11_PCA_all_panels", width = 18, height = 5)
save_fig(pca_rep,  "12_PCA_replicate_lines", width = 11, height = 5)

### Euler -------------------------------------------------------------------
save_fig(e1,       "13_euler_LPS_by_line")
save_fig(e_updown, "14_euler_LPS_up_down", width = 12, height = 6)
save_fig(e3,       "15_euler_size_selection")
save_fig(e4,       "16_euler_models")

### UpSet -------------------------------------------------------------------
save_fig(up1, "17_upset_LPS_by_line",      width = 8,  height = 5)
save_fig(up2, "18_upset_LPS_up_down",      width = 10, height = 6)
save_fig(up3, "19_upset_size_selection",   width = 8,  height = 5)
save_fig(up4, "20_upset_models",           width = 8,  height = 5)

### Scatter plots -----------------------------------------------------------
save_fig(sc_CS_LS$plot, "21_scatter_LFC_CS_vs_LS")
save_fig(sc_CS_SS$plot, "22_scatter_LFC_CS_vs_SS")
save_fig(sc_SS_LS$plot, "23_scatter_LFC_SS_vs_LS")
save_fig(sc_all,        "24_scatter_LFC_all_panels", width = 18, height = 6)

### GO enrichment -----------------------------------------------------------
save_fig(p_go_up,   "25_GO_LPS_up",          width = 9, height = 7)
save_fig(p_go_down, "26_GO_LPS_down",        width = 9, height = 7)
save_fig(p_go_int,  "27_GO_interaction",     width = 9, height = 7)
save_fig(p_go_sel,  "28_GO_size_selection",  width = 9, height = 7)

list.files(fig_dir)   # check everything saved

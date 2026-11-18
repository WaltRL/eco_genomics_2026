library(tidyverse)
library(topGO)

OUTDIR="~/projects/eco_genomics_2026/popoulation_genetics/myresults/homework2"

setwd("~/projects/eco_genomics_2026/popoulation_genetics/mydata")

pops <- readLines("baypass/Lottia.baypass.pops.txt")
npop <- length(pops)

#Omega and o2_mean--------------------------------------------------------------

env <- read_csv("pop_level_biooracle.csv")

setdiff(pops, env$pop)   # should be character(0)
setdiff(env$pop, pops)   # should be character(0)

omega <- as.matrix(read.table("baypass/Lottia_bp_mat_omega.out"))
dimnames(omega) <- list(pops, pops)

omega_cor <- cov2cor(omega)
round(omega_cor, 2)

omega_tree <- hclust(as.dist(1 - omega_cor), method = "average")

png(paste0(OUTDIR,"/baypass_omega_tree.png"), width = 1800, height = 1200, res = 300)
plot(omega_tree, main = "Populations clustered by BayPass Omega", xlab = "", sub = "")
dev.off()

##Omega Matrix - ordered by environmental variables

plot_omega_by <- function(var) {
  ord <- env %>% filter(pop %in% pops) %>% arrange(.data[[var]]) %>% pull(pop)
  
  omega_df <- as.data.frame(as.table(omega_cor)) %>%
    dplyr::rename(pop1 = Var1, pop2 = Var2, correlation = Freq) %>%
    mutate(pop1 = factor(pop1, levels = ord),
           pop2 = factor(pop2, levels = ord))
  
  p <- ggplot(omega_df, aes(pop1, pop2, fill = correlation)) +
    geom_tile(colour = "white") +
    scale_fill_gradient2(low = "cadetblue", mid = "white", high = "red4",
                         midpoint = 0, limits = c(-1, 1)) +
    labs(x = paste("low", var, "→ high"), y = NULL,
         title = paste0("BayPass Omega correlations, ordered by ", var)) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  ggsave(paste0(OUTDIR, "/baypass_omega_", var, ".png"), p, width = 7, height = 6)
  p
}

plot_omega_by("o2_mean")
plot_omega_by("chl_mean")

##XtX*: SNPs that are more differentiated than expected
snps <- read_tsv("baypass/Lottia.baypass.snps.txt")

snps$MRK<-rownames(snps)
snps$MRK<-as.numeric(snps$MRK)

npop <- 19

xtx <- read.table("baypass/Lottia_bp_summary_pi_xtx.out", header = TRUE, check.names = FALSE) %>%
  left_join(snps, by = "MRK") %>%
  mutate(lp_high   = pchisq(XtXst, npop, lower.tail = FALSE, log.p = TRUE),   #
         lp_low    = pchisq(XtXst, npop, lower.tail = TRUE,  log.p = TRUE),   
         direction = if_else(lp_high < lp_low, "high", "low"),
         log10_p   = -(pmin(lp_high, lp_low) + log(2)) / log(10),             
         pval      = 10^(-log10_p),
         qval      = p.adjust(pval, method = "BH"))

#Before trusting the p-values, look at their distribution:
# 
ggplot(xtx, aes(x = pval)) +
  geom_histogram(breaks = seq(0, 1, by = 0.025), fill = "grey60", colour = "white") +
  labs(x = "p-value", y = "no. of SNPs") +
  theme_classic()

#ggsave(paste0(OUTDIR,"/baypass_xtx_pvalues.png"), width = 5, height = 4)

##
##same helper tool as earlier with FST
add_genome_pos <- function(df) {
  scaffolds <- df %>% 
    group_by(CHROM) %>% ##group by CHROM
    summarise(length = max(POS)) %>% ## length = max position within a chromosome
    arrange(match(CHROM, unique(df$CHROM))) %>% ##make sure each is unique, arranged
    mutate(offset = cumsum(as.numeric(length)) - length, ###cumulatively number (helps with labels)
           shade  = factor(row_number() %% 2))    ##value for alternating colour 
  df %>%
    left_join(scaffolds, by = "CHROM") %>% ##join this data by given data with CHROM
    mutate(genome_pos = offset + POS) ###cumalative genome pos 
}

xtx <- xtx %>%
  add_genome_pos()     ##recall above if reloaded R

threshold <- quantile(xtx$qval, 0.001)   # top 0.1% (smallest q)

ggplot(xtx, aes(genome_pos / 1e6, -log10(qval))) +
  geom_point(aes(colour = shade), size = 0.4) +
  geom_hline(yintercept = -log10(threshold), linetype = "dashed", colour = "red") +
  scale_colour_manual(values = c("grey20", "grey80"), guide = "none") +
  labs(x = "Genome pos (Mb)", y = "-log10(q)") +
  theme_classic()

#ggsave(paste0(OUTDIR,"/baypass_xtx_scan.png"), width = 10, height = 5)

xtx_outliers <- xtx %>%
  filter(direction == "high", qval < threshold) %>%
  arrange(qval) %>%
  dplyr::select(MRK, CHROM, POS, M_XtX, XtXst, pval, qval)

head(xtx_outliers, 10)
#write_tsv(xtx_outliers, "baypass/Lottia_bp_xtx_outliers.txt")

nrow(xtx_outliers) #how many outliers?

nrow(xtx)

##Genotype–environment association with O2 and Chlorophyll----------------------
covariates <- c("o2_mean", "chl_mean")   # columns of Lottia_site_env.txt to test

env <- read_csv("pop_level_biooracle.csv")
env <- env[match(pops, env$pop), ]   # put the populations in the same order as the geno file
stopifnot(identical(env$pop, pops))

write.table(t(env[, covariates]), "baypass/Lottia.baypass.env",
            quote = FALSE, row.names = FALSE, col.names = FALSE)
writeLines(covariates, "baypass/Lottia.baypass.covariates.hw.txt")

covariates <- readLines("/gpfs1/home/w/r/wreganlo/projects/eco_genomics_2026/popoulation_genetics/mydata/baypass/Lottia.baypass.covariates.hw.txt")

head(covariates)

bf <- read.table("baypass/Lottia_bp_summary_betai_reg.out", header = TRUE, check.names = FALSE) %>%
  dplyr::rename(BF_dB = `BF(dB)`) %>%
  mutate(covariate = covariates[COVARIABLE]) %>%
  left_join(snps, by = "MRK") %>%
  add_genome_pos()

bf %>%
  group_by(covariate) %>%
  summarise(n_decisive = sum(BF_dB > 20))

ggplot(bf, aes(x = genome_pos / 1e6, y = BF_dB)) +
  geom_point(aes(colour = shade), size = 0.6) +
  geom_point(data = filter(bf, BF_dB > 20), colour = "red", size = 1) +
  geom_hline(yintercept = 20, linetype = "dashed") +
  facet_wrap(~ covariate, ncol = 1) +
  scale_colour_manual(values = c("grey35", "grey70"), guide = "none") +
  labs(x = "Genome pos (Mb)",
       y = "Bayes factor (dB)") +
  theme_classic()

#ggsave(paste0(OUTDIR,"/baypass_bf_scan.png"), width = 10, height = 6)

#What does an association actually look like? Let’s plot the allele frequencies of the SNP with the strongest association with o2_mean:

geno <- as.matrix(read.table("baypass/Lottia.baypass.geno"))

top_snp <- bf %>%
  filter(covariate == "o2_mean") %>%
  slice_max(BF_dB, n = 1, with_ties = FALSE)
top_snp

counts <- geno[top_snp$MRK, ]
ref <- counts[seq(1, length(counts), by = 2)]
alt <- counts[seq(2, length(counts), by = 2)]

top_freq <- tibble(pop = pops, alt_freq = alt / (ref + alt)) %>%
  left_join(env, by = "pop")

ggplot(top_freq, aes(x = o2_mean, y = alt_freq, label = pop)) +
  geom_point(size = 3) +
  geom_text(vjust = -1, size = 3) +
  ylim(0, 1) +
  labs(x = "O2 Mean (mmol/m^3)", y = "Allele Frequency",
       title = paste0("Top O2 SNP: ", top_snp$CHROM, ":", top_snp$POS)) +
  theme_classic()

#ggsave(paste0(OUTDIR,"/baypass_top_o2_mean_snp.png"), width = 5, height = 4)

##Repeat with Chlorophyll Mean

top_snp <- bf %>%
  filter(covariate == "chl_mean") %>%
  slice_max(BF_dB, n = 1, with_ties = FALSE)
top_snp

counts <- geno[top_snp$MRK, ]
ref <- counts[seq(1, length(counts), by = 2)]
alt <- counts[seq(2, length(counts), by = 2)]

top_freq <- tibble(pop = pops, alt_freq = alt / (ref + alt)) %>%
  left_join(env, by = "pop")

ggplot(top_freq, aes(x = chl_mean, y = alt_freq, label = pop)) +
  geom_point(size = 3) +
  geom_text(vjust = -1, size = 3) +
  ylim(0, 1) +
  labs(x = "Chlorophyll Mean (mg/m^2)", y = "Allele Frequency",
       title = paste0("Top Chlorophyll Mean SNP: ", top_snp$CHROM, ":", top_snp$POS)) +
  theme_classic()

#ggsave(paste0(OUTDIR,"/baypass_top_chl_mean_snp.png"), width = 5, height = 4)

##Gene Ontology enrichment with topGO-------------------------------------------

summary(xtx_outliers$qval)

#outliers detected by XtX scan 
outlier_file <- "Lottia_bp_xtx_outliers.txt"  

##map gene to GO terms
map_file      <- "lottia_gene2GO.map"         
###region of genes 
snp2gene_file <- "lottia_snp2gene_genic.tsv" 

###read in GO terms 
gene2GO <- readMappings(map_file)
length(gene2GO)          # how many genes have at least one GO term?
gene2GO[1:2]             # what does an entry look like?

#Gene Universe------------------------------------------------------------------

##creating the gene universe - all genes in experiment 
snp2gene <- read.delim(snp2gene_file, header = FALSE,
                       col.names = c("CHROM", "POS", "GeneId"))
universe <- unique(snp2gene$GeneId)
length(universe)

mean(universe %in% names(gene2GO))    # proportion of universe genes with GO terms

#GO enrichment for environment-associated SNPs----------------------------------

run_go_env <- function(cov, bf_cut = 20) {
  ## candidate SNPs: strong association with this covariate
  env_snps <- bf %>% filter(covariate == cov, BF_dB > bf_cut)
  hits     <- merge(env_snps[, c("CHROM", "POS")], snp2gene, by = c("CHROM", "POS"))
  cands    <- unique(hits$GeneId)
  n_go     <- sum(cands %in% names(gene2GO))
  
  cat(cov, "| SNPs with BF >", bf_cut, ":", nrow(env_snps),
      "| inside genes:", nrow(unique(hits[, c("CHROM", "POS")])),
      "| candidate genes:", length(cands),
      "| candidates with GO terms:", n_go, "\n")
  
  if (n_go < 2) {
    message("Too few candidate genes with GO terms for ", cov,
            " - try a lower bf_cut (e.g. 10).")
    return(invisible(NULL))
  }
  
  ## same topGO steps as the XtX analysis
  gl <- factor(as.integer(universe %in% cands), levels = c(0, 1))
  names(gl) <- universe
  
  god <- new("topGOdata", ontology = "BP", allGenes = gl,
             annot = annFUN.gene2GO, gene2GO = gene2GO, nodeSize = 10)
  
  w01 <- runTest(god, algorithm = "weight01", statistic = "fisher")
  cls <- runTest(god, algorithm = "classic",  statistic = "fisher")
  
  tab <- GenTable(god, weight01 = w01, classic = cls, orderBy = "weight01",
                  topNodes = min(30, length(score(w01))), numChar = 1000)
  tab$p <- as.numeric(sub("< ", "", tab$weight01))
  
  ## which candidate genes are behind each term
  tab$Genes <- sapply(tab$GO.ID, function(go)
    paste(intersect(genesInTerm(god, go)[[1]], sigGenes(god)), collapse = ";"))
  
  write.csv(tab, paste0(OUTDIR, "/topGO_BP_", cov, "_BF", bf_cut, ".csv"),
            row.names = FALSE)
  list(GOdata = god, res = tab)
}

go_o2  <- run_go_env("o2_mean")
go_chl <- run_go_env("chl_mean")

head(go_o2$res, 10)
head(go_chl$res, 10)

plot_go <- function(go_out, cov) {
  res <- go_out$res
  plot_df <- subset(res, p < 0.05)
  if (nrow(plot_df) == 0) {
    message("No terms with p < 0.05 for ", cov, " - plotting the top 15 anyway")
    plot_df <- head(res, 15)
  }
  plot_df <- head(plot_df, 20)
  plot_df$GeneRatio <- plot_df$Significant / numSigGenes(go_out$GOdata)
  plot_df$logP      <- -log10(plot_df$p)
  plot_df$Label <- vapply(plot_df$Term, function(t)
    paste(strwrap(t, width = 40), collapse = "\n"), character(1))
  plot_df$Label <- reorder(plot_df$Label, plot_df$GeneRatio)
  
  p <- ggplot(plot_df, aes(x = Label, y = GeneRatio, size = Significant, fill = logP)) +
    geom_segment(aes(y = 0, yend = GeneRatio, x = Label, xend = Label),
                 colour = "lightblue", linewidth = 1.5, alpha = 0.5) +
    geom_point(shape = 21, alpha = 0.8, colour = "black") +
    coord_flip() +
    scale_y_continuous(breaks = scales::pretty_breaks(n = 4)) +
    theme_bw(base_size = 12) +
    theme(axis.text.y = element_text(colour = "black", lineheight = 0.9),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank()) +
    scale_fill_gradientn(colours = c("#2b83ba", "#fdae61", "#d7191c"),
                         name = "-log10(p value)") +
    scale_size(range = c(3, 10), name = "Count") +
    labs(x = "", y = "Gene Ratio", title = paste("GO BP enrichment:", cov))
  
  ggsave(paste0(OUTDIR, "/topGO_BP_", cov, ".png"), p,
         width = 9, height = max(4, 1 + 0.42 * nrow(plot_df)), dpi = 300)
  p
}


if (!is.null(go_o2))  plot_go(go_o2,  "o2_mean")
if (!is.null(go_chl)) plot_go(go_chl, "chl_mean")

## SnpEff and Gene Types --------------------------------------------------------

# Outlier SNPs for o2_mean and chl_mean, taken from this analysis
env_outliers <- bf %>%
  filter(BF_dB > 20) %>%
  dplyr::select(CHROM, POS, covariate, BF_dB)

count(env_outliers, covariate)   # should match your n_decisive numbers

geneanno <- read.table("outlier_gene_effects.tsv")
names(geneanno) <- c("CHROM", "POS", "GeneID", "Annotation")

## keep the most severe annotation per SNP (most severe first)
severity <- c("stop_gained", "stop_lost", "start_lost",
              "splice_acceptor_variant", "splice_donor_variant",
              "missense_variant", "splice_region_variant", "synonymous_variant",
              "5_prime_UTR_variant", "3_prime_UTR_variant",
              "upstream_gene_variant", "downstream_gene_variant",
              "intron_variant", "intergenic_region")

geneanno <- geneanno %>%
  mutate(sev = sapply(Annotation, function(a) {
    m <- which(sapply(severity, function(s) grepl(s, a, fixed = TRUE)))
    if (length(m)) min(m) else length(severity) + 1   # unknown types go last
  })) %>%
  arrange(CHROM, POS, sev) %>%
  distinct(CHROM, POS, .keep_all = TRUE) %>%
  dplyr::select(-sev)

envanno <- env_outliers %>%
  left_join(geneanno, by = c("CHROM", "POS"))

# How many of the new outliers have a SnpEff annotation?
envanno %>% group_by(covariate) %>% summarise(n = n(), annotated = sum(!is.na(Annotation)))

envanno <- envanno %>% filter(!is.na(Annotation))

ggplot(envanno, aes(x = Annotation, fill = Annotation)) +
  geom_bar() +
  coord_flip() +
  facet_wrap(~ covariate) +
  scale_fill_brewer(palette = "Set3") +
  theme_classic() +
  theme(legend.position = "none")

ggsave(paste0(OUTDIR, "/annocount.png"), width = 8, height = 6)

envanno %>% count(covariate, Annotation) %>% arrange(covariate, desc(n))

## Stop-gained SNP associated with o2_mean --------------------------------------

stop_o2 <- envanno %>%
  filter(covariate == "o2_mean",
         grepl("stop_gained", Annotation)) %>%          # also catches e.g. "stop_gained&splice_region_variant"
  left_join(bf %>% dplyr::select(CHROM, POS, covariate, MRK,
                                 any_of(c("Beta_is", "M_Pearson"))),
            by = c("CHROM", "POS", "covariate"))

stop_o2
write_tsv(stop_o2, paste0(OUTDIR, "/stop_gained_o2_mean.tsv"))

if (nrow(stop_o2) == 0) {
  message("No stop_gained SNPs among the o2_mean outliers - check unique(envanno$Annotation)")
} else {
  for (i in seq_len(nrow(stop_o2))) {
    s <- stop_o2[i, ]
    
    # GO terms for the gene, if it has any
    print(gene2GO[[s$GeneID]])
    
    # allele frequencies in each population
    counts <- geno[s$MRK, ]
    ref <- counts[seq(1, length(counts), by = 2)]
    alt <- counts[seq(2, length(counts), by = 2)]
    
    stop_freq <- tibble(pop = pops, alt_freq = alt / (ref + alt)) %>%
      left_join(env, by = "pop")
    
    p <- ggplot(stop_freq, aes(x = o2_mean, y = alt_freq, label = pop)) +
      geom_point(size = 3) +
      geom_text(vjust = -1, size = 3) +
      ylim(0, 1) +
      labs(x = "O2 Mean (mmol/m^3)", y = "Allele Frequency",
           title = paste0("Stop-gained SNP: ", s$CHROM, ":", s$POS),
           subtitle = paste0("Gene: ", s$GeneID, " | BF = ", round(s$BF_dB, 1), " dB")) +
      theme_classic()
    
    print(p)
    ggsave(paste0(OUTDIR, "/stop_gained_o2_", s$CHROM, "_", s$POS, ".png"),
           p, width = 5, height = 4)
  }
}
#!/usr/bin/env Rscript

#===============================================================================
## DESCRIPTION -----------------------------------------------------------------
#===============================================================================
# Differential miRNA expression analysis in glioblastoma (GEO: GSE90603)
#
# Load data using GEOquery
# Check sample distribution to identify potential outliers
# Perform differential expression analysis using limma
# Draw volcano plot, MA plot and heatmap
# Retrieve validated targets (miRTarBase) and run GO / KEGG enrichment
# Optional Kaplan-Meier analysis using an external survival table
#
# Run from the root folder of the repository

#===============================================================================
## SETUP -----------------------------------------------------------------------
#===============================================================================

################################################################################
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ PROJECT INFO ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
################################################################################

GSE_ID    <- 'GSE90603'
PATH_FIG  <- 'Figures'
PATH_SAVE <- 'Saves'
SURV_FILE <- 'Data/survival.csv'   # optional
LFC_CUT   <- 1
FDR_CUT   <- 0.05
NORMALIZE <- FALSE   # TRUE only if the data are not already normalized

################################################################################

# Install once:
# install.packages(c('BiocManager','ggplot2','ggrepel','pheatmap','survival'))
# BiocManager::install(c('GEOquery','limma','multiMiR','clusterProfiler',
#                        'org.Hs.eg.db','enrichplot'))
suppressPackageStartupMessages({
  library(GEOquery); library(limma); library(ggplot2); library(ggrepel)
  library(pheatmap); library(multiMiR); library(clusterProfiler)
  library(org.Hs.eg.db); library(enrichplot); library(survival)
})

dir.create(PATH_FIG,  showWarnings = FALSE)
dir.create(PATH_SAVE, showWarnings = FALSE)

#===============================================================================
## READING FILES ---------------------------------------------------------------
#===============================================================================

GSE <- getGEO(GSE_ID, GSEMatrix = TRUE, getGPL = TRUE)

# Find the miRNA platform and the column holding human mature miRNA names
pattern  <- '^hsa-(miR|let)-[0-9A-Za-z-]+$'
count_id <- function(col) sum(grepl(pattern, col))
score    <- sapply(GSE, function(e) max(0, sapply(fData(e), count_id)))
stopifnot(max(score) > 100)
ESET     <- GSE[[which.max(score)]]
id_col   <- which.max(sapply(fData(ESET), count_id))

ids   <- as.character(fData(ESET)[[id_col]])
human <- grepl(pattern, ids)
Table <- exprs(ESET)[human, ]
if (max(Table, na.rm = TRUE) > 100) Table <- log2(pmax(Table, 0) + 1)

# Sample groups
pheno <- pData(ESET)
cols  <- grep('^title$|source_name|characteristics', colnames(pheno), value = TRUE)
info  <- apply(pheno[, cols, drop = FALSE], 1, paste, collapse = ' ')
# Cell lines (astrocytes) are checked first so they are excluded
group <- ifelse(grepl('astrocyte', info, ignore.case = TRUE), NA,
         ifelse(grepl('healthy|normal', info, ignore.case = TRUE), 'Normal',
         ifelse(grepl('glioblastoma|GBM', info, ignore.case = TRUE), 'Tumor', NA)))

# CHECK THIS TABLE BY EYE before trusting the results
METADATA <- data.frame(Sample = colnames(Table), Title = pheno$title, Group = group)
print(METADATA)
write.csv(METADATA, file.path(PATH_SAVE, 'SampleSheet.csv'), row.names = FALSE)

keep  <- !is.na(group)
Table <- Table[, keep]
group <- factor(group[keep], levels = c('Normal', 'Tumor'))
print(table(group))
# Expected from the GEO record: 7 normal and 16 tumor tissues
stopifnot(sum(group == 'Normal') == 7, sum(group == 'Tumor') == 16)

#===============================================================================
## NORMALIZATION & SAMPLE DISTRIBUTION -----------------------------------------
#===============================================================================

png(file.path(PATH_FIG, 'Distrib_Raw.png'), width = 900, height = 700)
boxplot(Table, las = 2, outline = FALSE, main = 'Data as downloaded')
dev.off()

# No automatic guessing: read the processing description and the raw boxplot,
# then set NORMALIZE at the top of the script
cat(unique(unlist(pheno[, grep('data_processing', colnames(pheno))])), sep = '\n')
if (NORMALIZE) Table <- normalizeBetweenArrays(Table, method = 'quantile')
Table <- avereps(Table, ID = ids[human])

png(file.path(PATH_FIG, 'Distrib_Norm.png'), width = 900, height = 700)
boxplot(Table, las = 2, outline = FALSE, main = 'Data used for analysis')
dev.off()

png(file.path(PATH_FIG, 'Dendrogram.png'), width = 900, height = 700)
plot(hclust(dist(t(Table))), main = 'Samples', xlab = '', sub = '')
dev.off()

pca <- prcomp(t(Table))
var <- round(100 * summary(pca)$importance[2, 1:2])
ggplot(data.frame(pca$x, Group = group), aes(PC1, PC2, color = Group)) +
  geom_point(size = 4) + theme_classic() +
  labs(x = paste0('PC1 (', var[1], '%)'), y = paste0('PC2 (', var[2], '%)'))
ggsave(file.path(PATH_FIG, 'PCA_plot.png'), width = 7, height = 6)

write.table(Table, file.path(PATH_SAVE, 'Table_Norm.txt'), quote = FALSE, sep = '\t')

#===============================================================================
## FITTING MODEL ---------------------------------------------------------------
#===============================================================================

fit    <- eBayes(lmFit(Table, model.matrix(~ group)))
result <- topTable(fit, coef = 2, number = Inf, sort.by = 'P')

result$Status <- 'NS'
result$Status[result$adj.P.Val < FDR_CUT & result$logFC >  LFC_CUT] <- 'Up'
result$Status[result$adj.P.Val < FDR_CUT & result$logFC < -LFC_CUT] <- 'Down'
result$miRNA <- rownames(result)
write.csv(result, file.path(PATH_SAVE, 'LimmaStats_Tumor_vs_Normal.csv'), row.names = FALSE)
print(table(result$Status))

#===============================================================================
## PLOTS -----------------------------------------------------------------------
#===============================================================================

colors <- c(Up = 'red', Down = 'royalblue', NS = 'grey70')
labels <- head(result[result$Status != 'NS', ], 20)

# Volcano plot
ggplot(result, aes(logFC, -log10(adj.P.Val), color = Status)) +
  geom_point() +
  geom_text_repel(data = labels, aes(label = miRNA), size = 3, show.legend = FALSE) +
  geom_vline(xintercept = c(-LFC_CUT, LFC_CUT), linetype = 'dashed') +
  geom_hline(yintercept = -log10(FDR_CUT), linetype = 'dashed') +
  scale_color_manual(values = colors) + theme_classic()
ggsave(file.path(PATH_FIG, 'Volcano.png'), width = 8, height = 7)

# MA plot
ggplot(result, aes(AveExpr, logFC, color = Status)) +
  geom_point() + scale_color_manual(values = colors) + theme_classic()
ggsave(file.path(PATH_FIG, 'MAplot.png'), width = 8, height = 6)

# Heatmap of top significant miRNAs
top <- head(result$miRNA[result$Status != 'NS'], 50)
if (length(top) >= 2) {
  pheatmap(Table[top, ], scale = 'row', show_colnames = TRUE,
           annotation_col = data.frame(Group = group, row.names = colnames(Table)),
           color = colorRampPalette(c('blue', 'white', 'red'))(50),
           filename = file.path(PATH_FIG, 'Heatmap_Top50.png'), width = 9, height = 11)
}

#===============================================================================
## TARGET GENES, GO & KEGG -----------------------------------------------------
#===============================================================================

save_enrich <- function(e, name) {
  if (is.null(e) || nrow(as.data.frame(e)) == 0) return(message('No terms: ', name))
  write.csv(as.data.frame(e), file.path(PATH_SAVE, paste0(name, '.csv')), row.names = FALSE)
  ggsave(file.path(PATH_FIG, paste0(name, '.png')), dotplot(e, showCategory = 15),
         width = 8, height = 9)
}

# Background: validated targets of all miRNAs tested on the array
chunks <- split(result$miRNA, ceiling(seq_along(result$miRNA) / 100))
background <- do.call(rbind, lapply(chunks, function(m) {
  d <- get_multimir(mirna = m, table = 'mirtarbase')@data
  d[d$support_type == 'Functional MTI', c('target_symbol', 'target_entrez')]
}))
universe_symbol <- unique(background$target_symbol)
universe_entrez <- setdiff(unique(na.omit(background$target_entrez)), '')

for (direction in c('Up', 'Down')) {
  mirs <- head(result$miRNA[result$Status == direction], 10)
  if (length(mirs) == 0) next
  targets <- get_multimir(mirna = mirs, table = 'mirtarbase')@data
  targets <- subset(targets, support_type == 'Functional MTI')
  if (nrow(targets) == 0) next
  write.csv(targets, file.path(PATH_SAVE, paste0('Targets_', direction, '.csv')),
            row.names = FALSE)

  genes <- unique(targets$target_symbol)
  for (ont in c('BP', 'CC', 'MF')) {
    save_enrich(enrichGO(genes, OrgDb = org.Hs.eg.db, keyType = 'SYMBOL', ont = ont,
                         universe = universe_symbol),
                paste0('GO_', ont, '_', direction))
  }
  entrez <- unique(targets$target_entrez)
  entrez <- entrez[!is.na(entrez) & entrez != '']
  save_enrich(enrichKEGG(entrez, organism = 'hsa', universe = universe_entrez), paste0('KEGG_', direction))
}

#===============================================================================
## KAPLAN-MEIER (OPTIONAL) -----------------------------------------------------
#===============================================================================
# GSE90603 is used here without survival data. Provide an independent cohort:
# columns: sample, time, event (1 = death), then one column per miRNA

if (file.exists(SURV_FILE)) {
  surv <- read.csv(SURV_FILE, check.names = FALSE)
  mirs <- intersect(result$miRNA[result$Status != 'NS'], colnames(surv))
  pval <- c()
  for (m in mirs) {
    surv$g <- ifelse(surv[[m]] > median(surv[[m]], na.rm = TRUE), 'High', 'Low')
    sdf <- survdiff(Surv(time, event) ~ g, data = surv)
    pval[m] <- 1 - pchisq(sdf$chisq, df = 1)
    png(file.path(PATH_FIG, paste0('KM_', m, '.png')), width = 800, height = 700)
    plot(survfit(Surv(time, event) ~ g, data = surv), col = c('red', 'royalblue'),
         main = paste0(m, ' (log-rank p = ', signif(pval[m], 3), ')'),
         xlab = 'Time', ylab = 'Survival probability')
    legend('topright', c('High', 'Low'), col = c('red', 'royalblue'), lty = 1)
    dev.off()
  }
  if (length(pval) > 0) {
    write.csv(data.frame(miRNA = names(pval), p = pval, FDR = p.adjust(pval, 'BH')),
              file.path(PATH_SAVE, 'Survival_stats.csv'), row.names = FALSE)
  }
}

writeLines(capture.output(sessionInfo()), file.path(PATH_SAVE, 'sessionInfo.txt'))

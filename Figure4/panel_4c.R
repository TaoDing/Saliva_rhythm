# Panel 4c: Differential expression
# Run from the package root: python3 run_panel.py --run 4c
# Source provenance and input mappings: manifest.json.

# Run: Rscript RNAseq/replot_R/replot_PCA_volcano.R
# Restyle the supplied workflow; do not silently substitute VST PCA.
suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
})
args <- commandArgs(trailingOnly=FALSE)
# Decode Rscript's escaped spaces in the script path.
args <- gsub('~+~', ' ', args, fixed=TRUE)
script <- normalizePath(sub('^--file=', '', args[grepl('^--file=', args)][1]))
out <- dirname(script)
src <- file.path(dirname(out), 'source')
pdfout <- file.path(out, 'output', 'pdf')
dir.create(pdfout, recursive=TRUE, showWarnings=FALSE)
set.seed(20260921)
inputs <- file.path(src, c('pgResult.csv', 'pgGroup.txt', 'control_treat.DESeq2.select.txt'))
input_md5 <- tools::md5sum(inputs)
raw <- read.table(inputs[1], header=TRUE, row.names=1, sep='\t', check.names=FALSE)
cnt <- as.matrix(raw[, -(1:5)])
stopifnot(!anyNA(cnt), all(cnt >= 0), all(cnt == round(cnt)), !anyDuplicated(rownames(cnt)))
keep <- rowSums(cnt) > 0
cnt <- cnt[keep,,drop=FALSE]
metadata <- read.table(inputs[2], header=TRUE, row.names=1, sep='\t')
stopifnot(setequal(rownames(metadata), colnames(cnt)))
metadata <- metadata[colnames(cnt),,drop=FALSE]
metadata$group <- factor(metadata$group, levels=c('Control','Histatin5'))
stopifnot(!anyNA(metadata$group), identical(rownames(metadata), colnames(cnt)))

# Reproduce DESeq2 settings in the notebook to recover ALL genes, not just DEGs.
dds <- DESeqDataSetFromMatrix(countData=cnt, colData=metadata, design=~group)
dds <- estimateSizeFactors(dds)
dds <- DESeq(dds, fitType='mean', minReplicatesForReplace=7, parallel=FALSE)
# Original notebook used the inverse contrast. Treatment/control agrees with
# the supplied selected-gene table. This only reverses FC/stat signs.
res <- as.data.frame(results(dds, contrast=c('group','Histatin5','Control')))
res$Geneid <- rownames(res)
res$Status <- 'Not significant'
valid <- is.finite(res$padj) & is.finite(res$log2FoldChange)
res$Status[!valid] <- 'Not tested'
res$Status[valid & res$padj < 0.01 & res$log2FoldChange > 0.25] <- 'Up in Hst5'
res$Status[valid & res$padj < 0.01 & res$log2FoldChange < -0.25] <- 'Down in Hst5'
res$minus_log10_padj <- -log10(pmax(res$padj, .Machine$double.xmin))
write.csv(res, file.path(out, 'DESeq2_all_genes_Hst5_vs_Control.csv'), row.names=FALSE)
old <- read.table(inputs[3], header=TRUE, row.names=1, sep='\t', check.names=FALSE)
shared <- intersect(rownames(old), rownames(res))
comparison <- data.frame(Geneid=shared, supplied_log2FC=old[shared,'log2FoldChange'],
                         rerun_log2FC=res[shared,'log2FoldChange'],
                         supplied_padj=old[shared,'padj'], rerun_padj=res[shared,'padj'])
write.csv(comparison, file.path(out, 'supplied_results_comparison.csv'), row.names=FALSE)

blue <- '#2874C5'; yellow <- '#EABF00'; grey <- '#C5CAD0'; ink <- '#222222'
base_theme <- theme_classic(base_size=10, base_family='Helvetica') +
  theme(axis.title=element_text(size=10, colour=ink),
        axis.text=element_text(size=8.5, colour=ink),
        axis.line=element_blank(), panel.border=element_rect(fill=NA, colour=ink, linewidth=.45),
        axis.ticks=element_line(colour=ink, linewidth=.35),
        axis.ticks.length=grid::unit(1.1,'mm'),
        legend.position='top', legend.title=element_blank(),
        legend.text=element_text(size=8), legend.key.width=grid::unit(3,'mm'),
        legend.key.height=grid::unit(3,'mm'), legend.spacing.x=grid::unit(1,'mm'),
        legend.margin=margin(0,0,3,0),
        plot.title=element_text(size=11, face='bold', hjust=.5),
        plot.subtitle=element_text(size=8, hjust=.5, colour='#555555'),
        plot.margin=margin(6,7,6,6))

plotres <- res[valid,]
lev <- c('Down in Hst5','Not significant','Up in Hst5')
plotres$Status <- factor(plotres$Status, levels=lev)
nstatus <- table(plotres$Status)
legend_labels <- c(sprintf('Down (%d)',nstatus[1]), sprintf('NS (%d)',nstatus[2]), sprintf('Up (%d)',nstatus[3]))
# Draw grey first so significant genes remain visible. Do not clip extreme FCs.
plotres <- plotres[order(plotres$Status != 'Not significant'),]
xmax <- max(4, ceiling(max(abs(plotres$log2FoldChange))))
p2 <- ggplot(plotres, aes(log2FoldChange,minus_log10_padj)) +
  geom_vline(xintercept=c(-.25,.25), linetype='dashed', colour='#8D969E', linewidth=.35) +
  geom_hline(yintercept=2, linetype='dashed', colour='#8D969E', linewidth=.35) +
  geom_point(aes(colour=Status), size=1.15, alpha=.82) +
  scale_colour_manual(values=setNames(c(blue,grey,yellow),lev), breaks=lev, labels=legend_labels, drop=FALSE) +
  guides(colour=guide_legend(override.aes=list(size=2.2,alpha=1), nrow=1)) +
  scale_x_continuous(limits=c(-xmax,xmax), breaks=scales::breaks_pretty(5)) +
  scale_y_continuous(expand=expansion(mult=c(.015,.06))) +
  labs(title='Differential gene expression',
       x=expression(log[2]*' fold change (Hst5 / Control)'), y=expression(-log[10]*' adjusted P')) +
  base_theme

# Export this panel only; no sibling panel is generated.
ggsave(file.path(pdfout, 'panel_4c.pdf'), p2, device=cairo_pdf,
       width=105, height=95, units='mm', family='Helvetica', bg='white')
saveRDS(p2, file.path(out, 'panel_4c_plot.rds'))
capture.output(sessionInfo(), file=file.path(out, 'sessionInfo.txt'))

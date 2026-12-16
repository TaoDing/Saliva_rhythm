# Panel 4b: RNA-seq PCA
# Run from the package root: python3 run_panel.py --run 4b
# Source provenance and input mappings: manifest.json.

# Run: Rscript RNAseq/replot_R/replot_PCA_volcano.R
# Restyle the supplied workflow; do not silently substitute VST PCA.
suppressPackageStartupMessages({
  library(FactoMineR)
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

# Exact PCA convention of the original notebook: centered/unit-variance genes,
# raw counts, all expressed genes, FactoMineR population-variance scaling.
pca <- FactoMineR::PCA(t(cnt), scale.unit=TRUE, graph=FALSE)
scores <- data.frame(Sample=rownames(pca$ind$coord), pca$ind$coord[,1:2],
                     Group=metadata[rownames(pca$ind$coord),'group'], check.names=FALSE)
colnames(scores)[2:3] <- c('PC1','PC2')
write.csv(scores, file.path(out, 'PCA_sample_coordinates.csv'), row.names=FALSE)
write.csv(pca$eig, file.path(out, 'PCA_variance_explained.csv'))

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

p1 <- ggplot(scores, aes(PC1, PC2)) +
  geom_hline(yintercept=0, colour='#B2B7BD', linetype='dotted', linewidth=.35) +
  geom_vline(xintercept=0, colour='#B2B7BD', linetype='dotted', linewidth=.35) +
  stat_ellipse(aes(fill=Group, colour=Group), type='t', level=.9,
               geom='polygon', alpha=.07, linewidth=.65, show.legend=FALSE) +
  geom_point(aes(fill=Group), shape=21, colour='white', stroke=.35, size=3) +
  scale_fill_manual(values=c(Control=blue, Histatin5=yellow),
                    labels=c('Control','Hst5')) +
  scale_colour_manual(values=c(Control=blue, Histatin5=yellow), guide='none') +
  labs(title='Transcriptome PCA',
       x=sprintf('PC1 (%.2f%%)',pca$eig[1,2]), y=sprintf('PC2 (%.2f%%)',pca$eig[2,2])) +
  base_theme
# Square panel with identical units on both axes; include full ellipses.
ellipse_xy <- as.matrix(ggplot_build(p1)$data[[3]][,c('x','y')])
extent <- ceiling(max(abs(ellipse_xy),na.rm=TRUE)/10)*10
p1 <- p1 + coord_fixed(xlim=c(-extent,extent),ylim=c(-extent,extent),expand=FALSE)

# Export this panel only; no sibling panel is generated.
ggsave(file.path(pdfout, 'panel_4b.pdf'), p1, device=cairo_pdf,
       width=95, height=95, units='mm', family='Helvetica', bg='white')
saveRDS(p1, file.path(out, 'panel_4b_plot.rds'))
capture.output(sessionInfo(), file=file.path(out, 'sessionInfo.txt'))

# Panel 4e: T9SS expression heat map
# Run from the package root: python3 run_panel.py --run 4e
# Source provenance and input mappings: manifest.json.

# Native vector R/grid heatmap; unchanged original custom sets and DEG thresholds.
suppressPackageStartupMessages({library(DESeq2);library(grid)})
args <- commandArgs(FALSE)
# Decode Rscript's escaped spaces in the script path.
args <- gsub('~+~', ' ', args, fixed=TRUE)
here <- dirname(normalizePath(sub('^--file=','',args[grepl('^--file=',args)][1])))
src <- file.path(dirname(here),'source')
out <- file.path(here,'T9SS_heatmap')
dir.create(file.path(out,'output','pdf'),recursive=TRUE,showWarnings=FALSE)
a <- readRDS(file.path(here,'enrichment_current','enrichment_analysis.rds'))
de <- readRDS(file.path(here,'plot_objects.rds'))$volcano_plot$data
component <- intersect(a$custom_original[['T9SS component']],a$DEGs)
cargo <- intersect(a$custom_original[['T9SS Cargo Protein']],a$DEGs)
both <- intersect(component,cargo)
raw <- read.table(file.path(src,'pgResult.csv'),header=TRUE,row.names=1,sep='\t',check.names=FALSE)
count <- as.matrix(raw[,-(1:5)])
count <- count[rowSums(count)>0,,drop=FALSE]
meta <- read.table(file.path(src,'pgGroup.txt'),header=TRUE,row.names=1,sep='\t')
meta <- meta[colnames(count),,drop=FALSE]
meta$group <- factor(meta$group,levels=c('Control','Histatin5'))
dds <- DESeqDataSetFromMatrix(count,meta,~group)
dds <- estimateSizeFactors(dds)
norm <- counts(dds,normalized=TRUE)
logmat <- log2(norm+1)
samples <- rownames(meta)[order(meta$group,rownames(meta))]
component <- component[order(de$log2FoldChange[match(component,de$Geneid)],decreasing=TRUE)]
cargo_only <- setdiff(cargo,component)
cargo_only <- cargo_only[order(de$log2FoldChange[match(cargo_only,de$Geneid)],decreasing=TRUE)]
ids <- c(component,cargo_only)
stopifnot(length(component)==12,length(cargo)==13,length(ids)==24,!anyDuplicated(ids),length(both)==1)
z <- t(scale(t(logmat[ids,samples,drop=FALSE])))
stopifnot(all(is.finite(z)),max(abs(rowMeans(z)))<1e-10)
gtf <- read.delim(file.path(src,'pgGenomic.gtf'),header=FALSE,comment.char='#',quote='',stringsAsFactors=FALSE)
attr <- function(x,key) {
 p <- paste0('(?:^|; )',key,' "([^"]+)"')
 ifelse(grepl(p,x,perl=TRUE),sub(paste0('.*',p,'.*'),'\\1',x,perl=TRUE),'')
}
genes <- gtf[gtf$V3=='gene',]
ann <- data.frame(Geneid=attr(genes$V9,'gene_id'),symbol=attr(genes$V9,'gene'),old=attr(genes$V9,'old_locus_tag'))
ann <- ann[match(ids,ann$Geneid),]
stopifnot(!anyNA(ann$Geneid))
# Names confirmed from prior literature-to-local old-locus mapping.
known <- c(PGN_RS00105='porU',PGN_RS00110='porV',PGN_RS01435='omp17',PGN_RS03080='porQ',
 PGN_RS03710='porT',PGN_RS03970='sov',PGN_RS04880='porX',PGN_RS06850='porF',
 PGN_RS07965='porM',PGN_RS07970='porL',PGN_RS07975='porK',PGN_RS07980='porP',
 PGN_RS00585='porA',PGN_RS00715='tapA',PGN_RS01610='cpg70',PGN_RS06765='pepK',PGN_RS09325='rgpA')
hit <- ann$Geneid %in% names(known)
ann$symbol[hit] <- known[ann$Geneid[hit]]
ann$label <- ifelse(nchar(ann$symbol)>0,paste0(ann$symbol,'  (',ann$Geneid,')'),ann$Geneid)
ann$label[ann$Geneid %in% both] <- paste0(ann$label[ann$Geneid %in% both],' *')
ann$Membership <- ifelse(ann$Geneid %in% both,'Component + cargo',ifelse(ann$Geneid %in% component,'Component','Cargo'))
ann$log2FC <- de$log2FoldChange[match(ids,de$Geneid)]
ann$padj <- de$padj[match(ids,de$Geneid)]
saveRDS(list(annotation=ann,normalized_counts=norm[ids,samples],log2_normalized=logmat[ids,samples],
 row_zscore=z,sample_metadata=meta[samples,,drop=FALSE],size_factors=sizeFactors(dds),
 component_genes=component,cargo_genes=cargo,shared_genes=both),file.path(out,'heatmap_data.rds'))

colours <- colorRampPalette(c('#3A91B2','#FFFFFF','#FF9061'))(257)
limit <- 2
getcol <- function(v)colours[pmax(1,pmin(257,round((v+limit)/(2*limit)*256)+1))]
pdf <- file.path(out,'output','pdf','RNAseq_T9SS_components_cargo_heatmap_square_recolored.pdf')
cairo_pdf(pdf,width=190/25.4,height=200/25.4,family='Helvetica',bg='white')
grid.newpage()
txt <- function(x,y,t,size=9,col='#222222',face='plain',just='centre',rot=0) grid.text(t,x,y,just=just,rot=rot,gp=gpar(fontsize=size,col=col,fontface=face,fontfamily='Helvetica'))
box <- function(x,y,w,h,fill,border=NA,lwd=.4) grid.rect(x,y,w,h,gp=gpar(fill=fill,col=border,lwd=lwd))
txt(.51,.963,'Differential T9SS-related gene expression',13,face='bold')
txt(.51,.932,'DESeq2-normalized counts; log2(count + 1); row Z-score',8.5,col='#666666')
x0 <- .432; rh <- .026; cw <- rh*200/190; gap <- .025
stopifnot(abs(cw*190-rh*200)<1e-12) # Exactly 5.2 x 5.2 mm cells.
xs <- x0+(seq_along(samples)-1)*cw+ifelse(seq_along(samples)>6,gap,0)
for(g in 1:2) {
 j <- if(g==1) 1:6 else 7:12
 mid <- mean(xs[j])
 txt(mid,.902,if(g==1)'Control' else 'Hst5',11,face='bold')
 box(mid,.875,6*cw,.018,if(g==1)'#2874C5' else '#EABF00')
}
y <- .827-(seq_along(ids)-1)*rh-ifelse(seq_along(ids)>12,.038,0)
for(i in seq_along(ids)) {
 comp <- i<=12
 box(.207,y[i],.388,rh,if(comp)'#EDE5F3' else '#E5EEDD')
 box(.412,y[i],.014,rh,if(comp)'#8C6AA8' else '#76945E')
 txt(.397,y[i],ann$label[i],8.1,face=if(ids[i] %in% both)'bold' else 'plain',just='right')
 for(j in seq_along(samples)) box(xs[j],y[i],cw,rh,getcol(z[i,j]),'#FFFFFF',.6)
}
txt(.017,.851,'T9SS components (12)',9,face='bold',just='left')
txt(.017,y[13]+rh*.95,'T9SS cargo proteins (12 additional genes)',9,face='bold',just='left')
short <- sub('.*hst5[ np]*([np])_','',samples)
short <- sub('^Unaligned_pg_hst5[ np]*[np]_','',samples)
short <- sub('Aligned.*','',short)
# Preserve original culture/library suffix, with unambiguous condition prefix.
short <- paste0(ifelse(meta[samples,'group']=='Control','C','H'),'_',short)
for(j in seq_along(samples)) txt(xs[j],y[24]-.030,short[j],7.2,rot=90,just='right')
txt(.86,.846,'Z-score',8.5,face='bold')
ly <- seq(.56,.81,length.out=257)
for(k in seq_along(ly))box(.85,ly[k],.017,.251/257,colours[k])
for(v in -2:2)txt(.87,.56+(v+limit)/(2*limit)*.25,format(v,trim=TRUE),8,just='left')
txt(.017,.082,'24 unique genes: 12 components and 13 cargos; porU belongs to both sets.',8,just='left')
txt(.017,.061,'* porU is shown once in the component block. Memberships follow the original custom sets.',7.5,just='left')
txt(.017,.040,'Selection: adjusted P < 0.01 and |log2FC| > 0.25. Within-block order: Hst5/Control log2FC.',7.5,just='left')
txt(.017,.020,'Colour scale: -2 to +2; values outside this range use endpoint colours.',7,just='left')
dev.off()
writeLines(c('Heatmap uses original custom component and cargo sets from current enrichment RDS.',
 'Selection: current volcano padj < .01 and abs(log2FC) > .25. Twelve component and thirteen cargo genes; porU shared; twenty-four unique rows.',
 'Shared porU appears once in component section, starred. No nonsignificant genes added. PorZ fails current DEG criterion and is absent.',
 'Expression: DESeq2 default median-ratio size factors estimated on all 2054 nonzero genes; log2(normalized count+1); sample-SD row Z-scores across all twelve columns.',
 paste('Colour scale symmetric at +/-',limit,'; endpoint colours used for',sum(abs(z)>limit),'cells; underlying Z values unchanged. Cells 5.2 x 5.2 mm; white 0.6-point borders.'),
 'Rows sorted within membership blocks by descending Hst5/Control log2FC, not clustered. Samples retain source group and original ID suffixes; no group averaging.',
 'Z-scores compare within-gene expression patterns, not absolute abundance across genes.',
 'Original sample columns retained. Whether suffix pairs are independent biological or technical replicates remains unconfirmed.',
 'Local symbols used where available; confirmed earlier old-locus mappings retained; unidentified cargo rows show locus IDs, not invented names.',
 paste(capture.output(print(ann[,c('Geneid','symbol','Membership','log2FC','padj')],row.names=FALSE)),collapse='\n')),
 file.path(out,'README_square_methods.txt'))
cat('Saved:',pdf,'\nZ range:',range(z),'\nSamples:',short,'\n')

# Panel 4d: Functional enrichment
# Run from the package root: python3 run_panel.py --run 4d
# Source provenance and input mappings: manifest.json.

# Restyle SAVED enrichment results. Does not silently rerun with new DEG settings.
suppressPackageStartupMessages({library(jsonlite);library(xml2);library(rvest);library(ggplot2);library(ggtext)})
args <- commandArgs(FALSE)
# Decode Rscript's escaped spaces in the script path.
args <- gsub('~+~', ' ', args, fixed=TRUE)
out <- dirname(normalizePath(sub('^--file=','',args[grepl('^--file=',args)][1])))
src <- file.path(dirname(out),'source')
nbfile <- list.files(src,pattern='KO.*ipynb$',full.names=TRUE)
stopifnot(length(nbfile)==1)
nb <- fromJSON(nbfile,simplifyVector=FALSE)
html <- paste(unlist(nb$cells[[15]]$outputs[[1]]$data[['text/html']]),collapse='')
d <- html_table(read_html(html),fill=TRUE)[[1]]
stopifnot(nrow(d)==13, all(c('Term','Overlap','P-value','Adjusted P-value','Combined Score','pathName') %in% names(d)))
# Restore full GO term names from matching annotation, since notebook displays can truncate.
gtf <- readLines(file.path(src,'pgGenomic.gtf'),warn=FALSE)
for(i in seq_len(nrow(d))) {
 if(grepl('^GO:',d$Term[i])) {
  id <- sub('GO:','',d$Term[i])
  for(cat in c('function','component','process')) {
   pat <- paste0('go_',cat,' "([^"]*)"')
   hits <- gtf[grepl(paste0('\\|',id,'\\|'),gtf) & grepl(pat,gtf)]
   if(!length(hits)) next
   val <- sub(paste0('.*',pat,'.*'),'\\1',hits[1])
   desc <- strsplit(val,'|',fixed=TRUE)[[1]]
   j <- match(id,desc)
   if(!is.na(j) && j>1) {
    d$pathName[i] <- paste0(setNames(c('MF','CC','BP'),c('function','component','process'))[[cat]],': ',desc[j-1])
    break
   }
  }
 }
}
nums <- strsplit(d$Overlap,'/',fixed=TRUE)
d$Hit <- as.integer(sapply(nums,'[',1));d$SetSize <- as.integer(sapply(nums,'[',2))
d$PercentInSet <- 100*d$Hit/d$SetSize
d$neglogP <- -log10(d[['P-value']])
stopifnot(all(d[['P-value']]<.05),all(is.finite(d$neglogP)),all(d$Hit<=d$SetSize))
d <- d[order(d[['Combined Score']]),]
d$y <- seq_len(nrow(d))
d$Label <- vapply(d$pathName,function(s) paste(strwrap(s,width=41),collapse='<br>'),character(1))
t9 <- grepl('^T9SS',d$Term)
d$Label[t9] <- paste0('<span style="color:#A51C30"><b>',d$Label[t9],'</b></span>')
# GO:0016655 is often long; use a compact but accurate display label.
d$Label[d$Term=='GO:0016655'] <- 'MF: NAD(P)H/quinone<br>oxidoreductase activity'
p <- ggplot(d,aes(x=`Combined Score`,y=y)) +
 geom_segment(aes(x=0,xend=75,yend=y),colour='#E1E5E8',linewidth=.35) +
 geom_point(aes(size=PercentInSet,colour=neglogP),alpha=.95) +
 scale_colour_viridis_c(option='viridis',direction=-1,name=expression(-log[10]*italic(P))) +
 scale_size_area(max_size=5.8,limits=c(0,100),breaks=c(70,85,100),name='Genes in set (%)') +
 scale_y_continuous(breaks=d$y,labels=d$Label,expand=expansion(add=.6)) +
 scale_x_continuous(limits=c(0,75),breaks=c(0,25,50,75),expand=expansion(add=c(1.5,2))) +
 labs(x='Combined score',y=NULL,title='Functional enrichment',
      subtitle='Saved GO and custom T9SS gene-set results',
      caption='Displayed terms: raw P < 0.05. T9SS: P = 0.0175; adjusted P = 0.590.\nSize: overlap / gene-set size. Combined score: -ln(P) x odds ratio.') +
 theme_classic(base_size=10,base_family='Helvetica') +
 theme(axis.text.y=element_markdown(size=9.5,colour='#222222',lineheight=1.05),
       axis.text.x=element_text(size=9,colour='#222222'),
       axis.title.x=element_text(size=10),axis.line=element_blank(),
       axis.ticks.y=element_blank(),panel.border=element_rect(fill=NA,colour='#333333',linewidth=.45),
       plot.title=element_text(size=12,face='bold',hjust=.5),
       plot.subtitle=element_text(size=8.5,hjust=.5,colour='#555555'),
       plot.caption=element_text(size=7,hjust=0,margin=margin(t=10)),
       legend.title=element_text(size=8),legend.text=element_text(size=8),
       legend.key.height=grid::unit(5,'mm'),plot.margin=margin(9,10,9,9)) +
 guides(size=guide_legend(order=1,override.aes=list(colour='#777777')),colour=guide_colourbar(order=2,barheight=grid::unit(32,'mm')))
ggsave(file.path(out,'output','pdf','RNAseq_enrichment_saved_results.pdf'),p,device=cairo_pdf,
       width=180,height=160,units='mm',family='Helvetica',bg='white')
saveRDS(list(data=d,plot=p),file.path(out,'enrichment_saved_plot.rds'))
writeLines(c('This figure restyles notebook cell 14 saved output; not a new enrichment analysis.',
 'Source: RNAseq/source/pg_KO_enrichment.ipynb',
 'Original workflow: selected-DEG input table; additional raw P <= .05 and |log2FC| >= .28; background count 2091.',
 'Annotations: GO + five user-defined T9SS sets. Code removes first result row using iloc[1:,1:]; not repaired in this saved-result reproduction.',
 'Original saved values rounded to six digits by notebook HTML display; plot does not imply additional numerical precision.',
 'Current volcano uses |log2FC| > .25 and padj < .01; this historical enrichment is not a reanalysis of that exact selection.',
 'Only 13 raw-P significant terms appear in saved cell 14. Of these, 3 have adjusted P < .05.',
 'T9SS outer membrane/surface: overlap 8/10, raw P .01747915 approximately, adjusted P .590036; not FDR significant.',
 'Combined score values preserved; verified approximately as -ln(P) x saved odds ratio.',
 'Bubble-size values are percentages (100 * overlap / set size), not fractions mislabeled as percentages.'),
 file.path(out,'enrichment_saved_notes.txt'))
print(d[,c('Term','Overlap','P-value','Adjusted P-value','Combined Score')])

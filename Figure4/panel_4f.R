# Panel 4f: Proteolysis and RgpA ELISA
# Run from the package root: python3 run_panel.py --run 4f
# Source provenance and input mappings: manifest.json.

# Raw-reading replot. Plate coordinates verified against the source workbooks.
# Independent cultures confirmed by user; no unvalidated concentration conversion.
library(ggplot2)
library(patchwork)
out <- 'assay_replot/output'
dir.create(file.path(out,'pdf'),recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(out,'png'),recursive=TRUE,showWarnings=FALSE)
fluor <- data.frame(group=rep(c('PBS','Histatin5'),each=5),
  well=c(paste0(LETTERS[1:5],3),paste0(LETTERS[1:5],4)),
  value=c(318472,335778,330674,329380,340625,236554,246757,248046,247860,251505))
# Source: proteolytic assay workbook, plate 1 worksheet, cells E29:F33.
elisa <- data.frame(group=rep(c('PBS','Histatin5'),each=3),
  well=c('A4','A5','A6','B4','B5','B6'), value=c(1.87,1.90,1.89,1.60,1.60,1.67))
# Source: RgpA_ELISA/ELISA_OD450.xlsx,
# Absorbance-results worksheet, E8:G9. Raw OD, without blank subtraction.
palette <- c(PBS='#2874C5',Histatin5='#EABF00')
make_plot <- function(d,title,ylab,limits,breaks,labels=waiver()) {
 d$group <- factor(d$group,levels=names(palette))
 s <- do.call(rbind,lapply(split(d,d$group),function(z)
   data.frame(group=z$group[1],mean=mean(z$value),sd=sd(z$value))))
 pval <- t.test(value~group,data=d,var.equal=FALSE)$p.value
 bracket <- limits[2]*.91
 ggplot(s,aes(group,mean,fill=group))+
   geom_col(width=.64,colour='black',linewidth=.5)+
   geom_errorbar(aes(ymin=mean-sd,ymax=mean+sd),width=.15,linewidth=.55)+
   geom_point(data=d,aes(group,value),inherit.aes=FALSE,
     position=position_jitter(width=.065,height=0,seed=42),size=1.8,alpha=.85)+
   annotate('segment',x=1,xend=2,y=bracket,yend=bracket,linewidth=.45)+
   annotate('segment',x=c(1,2),xend=c(1,2),y=bracket,yend=bracket-limits[2]*.018,linewidth=.45)+
   annotate('text',x=1.5,y=bracket+limits[2]*.04,label=paste0('Welch p = ',formatC(pval,format='g',digits=3)),size=2.8,family='Helvetica')+
   scale_fill_manual(values=palette)+
   scale_y_continuous(limits=limits,breaks=breaks,labels=labels,expand=expansion(mult=c(0,0)))+
   labs(title=title,x=NULL,y=ylab,subtitle=paste0('Mean ± SD; n = ',nrow(d)/2,' independent cultures/group'))+
   theme_classic(base_size=10,base_family='Helvetica')+
   theme(legend.position='none',axis.text=element_text(colour='black',size=9),
     axis.line=element_line(linewidth=.55),axis.ticks=element_line(linewidth=.5),
     plot.title=element_text(size=11,face='bold'),plot.subtitle=element_text(size=7.5,colour='#555555'),
     plot.margin=margin(8,10,8,8))
}
p1 <- make_plot(fluor,'Proteolytic assay','Fluorescence (RFU)',c(0,400000),seq(0,400000,100000),
   c('0','100,000','200,000','300,000','400,000'))
p2 <- make_plot(elisa,'RgpA ELISA','Absorbance at 450 nm',c(0,2.2),seq(0,2,.5))
combined <- p1+p2+plot_layout(ncol=2)+plot_annotation(tag_levels='a',
  caption='Two-sided Welch t-tests on raw readings. Quantitative calibration requires confirmation.',
  theme=theme(plot.caption=element_text(size=7,hjust=0),plot.tag=element_text(size=13,face='bold')))
plots <- list(assays_combined_raw=combined,proteolytic_assay_raw=p1,RgpA_ELISA_raw=p2)
for(n in names(plots)) {
 w <- if(n=='assays_combined_raw') 6.6 else 3.3
 ggsave(file.path(out,'pdf',paste0(n,'.pdf')),plots[[n]],device=pdf,width=w,height=3.5,useDingbats=FALSE)
 ggsave(file.path(out,'png',paste0(n,'.png')),plots[[n]],width=w,height=3.5,dpi=300,bg='white')
}
write.csv(fluor,file.path(out,'fluorescence_verified.csv'),row.names=FALSE)
write.csv(elisa,file.path(out,'ELISA_verified.csv'),row.names=FALSE)
stats <- do.call(rbind,lapply(list(Fluorescence=fluor,ELISA_OD450=elisa),function(d) {
 t <- t.test(value~group,data=d,var.equal=FALSE)
 data.frame(test='Two-sided unpaired Welch t-test',p_value=t$p.value,statistic=unname(t$statistic),df=unname(t$parameter))
}))
write.csv(stats,file.path(out,'statistics.csv'),row.names=TRUE)
print(stats)
print(aggregate(value~group,fluor,mean)); print(aggregate(value~group,elisa,mean))

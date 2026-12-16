# Panel 2b: Three-state PCoA
# Run from the package root: python3 run_panel.py --run 2b
# Source provenance and input mappings: manifest.json.

suppressPackageStartupMessages({library(vegan);library(ggplot2);library(dplyr)})
out <- 'Metagenomic/pcoa_three_periods'
dir.create(file.path(out,'figures'),recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(out,'tables'),recursive=TRUE,showWarnings=FALSE)
save_table<-function(x,name) write.csv(x,file.path(out,'tables',name),row.names=FALSE,na='')
meta<-read.delim('Metagenomic/metatable.txt',row.names=1,check.names=FALSE,stringsAsFactors=FALSE)
ab<-read.delim('Metagenomic/Species_table.txt',check.names=FALSE,stringsAsFactors=FALSE)
meta<-meta[meta$Day %in% paste0('Day',1:6)&meta$Time %in% LETTERS[1:7],]
ids<-names(ab)[names(ab) %in% rownames(meta)]
meta<-meta[ids,];meta$ID<-ids
stopifnot(nrow(meta)==126,length(unique(meta$index))==3,!anyDuplicated(ids),!anyDuplicated(ab$Species))
x<-t(as.matrix(ab[,ids]));storage.mode(x)<-'double';colnames(x)<-ab$Species
stopifnot(all(is.finite(x)),all(x>=0),all(rowSums(x)>0))
x<-x/rowSums(x)
d<-vegdist(x,method='bray')
# Same Cailliez-corrected PCoA as the preceding seven-timepoint figure.
ord<-cmdscale(d,k=2,eig=TRUE,add=TRUE)
variance<-100*ord$eig[1:2]/sum(ord$eig[ord$eig>0])
coords<-data.frame(ID=rownames(ord$points),PCoA1=ord$points[,1],PCoA2=ord$points[,2]) %>%
  left_join(meta %>% select(ID,index,Day,Time,Site),by='ID')
coords$Period<-factor(ifelse(coords$Time %in% c('A','B'),'Night',
  ifelse(coords$Time %in% c('C','D','E'),'Day','Presleep')),levels=c('Night','Day','Presleep'))
# An eigenvector's sign is arbitrary: align to the previous plot without
# rotating, rescaling or otherwise changing the sample geometry.
previous<-read.csv('Metagenomic/pcoa_results/tables/metagenomic_species_bray_pcoa_coordinates.csv')
previous<-previous[match(coords$ID,previous$ID),]
stopifnot(!anyNA(previous$ID))
for(axis in c('PCoA1','PCoA2')) {
  if(cor(coords[[axis]],previous[[axis]])<0) coords[[axis]]<- -coords[[axis]]
}
delta<-max(abs(as.matrix(coords[,c('PCoA1','PCoA2')])-as.matrix(previous[,c('PCoA1','PCoA2')])))
stopifnot(delta<1e-8,all(table(coords$Period)==c(36,54,36)))
colors<-c(Night='#619CFF',Day='#F8766D',Presleep='#F6C85F')
labels<-data.frame(Period=factor(c('Night','Day','Presleep'),levels=levels(coords$Period)),
  PCoA1=c(.29,-.65,-.43),PCoA2=c(.74,.19,.46))
p<-ggplot(coords,aes(PCoA1,PCoA2,colour=Period))+
  geom_hline(yintercept=0,colour='grey55',linetype=3,linewidth=.55)+
  geom_vline(xintercept=0,colour='grey55',linetype=3,linewidth=.55)+
  geom_point(shape=16,size=2.6,alpha=.82)+
  stat_ellipse(aes(group=Period),type='t',level=.68,linewidth=1.35,segments=180)+
  geom_text(data=labels,aes(label=Period),fontface='bold',size=5.5,show.legend=FALSE)+
  scale_colour_manual(values=colors,guide='none')+
  scale_x_continuous(breaks=round(seq(-.6,.6,.2),1),labels=scales::label_number(accuracy=.1))+
  scale_y_continuous(breaks=round(seq(-.4,.6,.2),1),labels=scales::label_number(accuracy=.1))+
  coord_fixed(xlim=c(-.76,.65),ylim=c(-.48,.80),expand=FALSE)+
  labs(x=sprintf('PCoA1 (%.1f%%)',variance[1]),y=sprintf('PCoA2 (%.1f%%)',variance[2]))+
  theme_classic(base_size=13,base_family='Arial')+
  theme(panel.border=element_rect(colour='grey30',fill=NA,linewidth=.8),
    axis.line=element_blank(),axis.text=element_text(colour='grey20',size=11),
    axis.title=element_text(size=13),axis.ticks=element_line(colour='grey30',linewidth=.5),
    legend.position='none',plot.margin=margin(12,14,12,12))
# Verify ellipse paths and all samples fall inside the displayed bounds.
ell<-ggplot_build(p)$data[[4]]
stopifnot(all(is.finite(ell$x)),all(is.finite(ell$y)),
  min(c(coords$PCoA1,ell$x))>=-.76,max(c(coords$PCoA1,ell$x))<=.65,
  min(c(coords$PCoA2,ell$y))>=-.48,max(c(coords$PCoA2,ell$y))<=.80)
for(ext in c('png','pdf','svg')) ggsave(file.path(out,'figures',paste0('metagenomic_species_pcoa_three_periods.',ext)),
  p,width=6.6,height=6.4,dpi=350,bg='white',device=if(ext=='svg')grDevices::svg else if(ext=='pdf')grDevices::cairo_pdf else 'png')
save_table(coords,'sample_pcoa_coordinates_three_periods.csv')
save_table(data.frame(Axis=c('PCoA1','PCoA2'),Explained_variance_percent=variance),'axis_variance.csv')
save_table(data.frame(Time=LETTERS[1:7],Period=c('Night','Night','Day','Day','Day','Presleep','Presleep')),'period_mapping.csv')
save_table(coords %>% count(Period,name='N_samples'),'period_sample_counts.csv')
save_table(coords %>% count(index,Period,name='N_samples'),'period_counts_by_participant.csv')
save_table(data.frame(Period=names(colors),Color=unname(colors)),'period_palette.csv')
inputs<-c('Metagenomic/Species_table.txt','Metagenomic/metatable.txt')
save_table(data.frame(File=inputs,MD5=as.character(tools::md5sum(inputs))),'input_checksums.csv')
save_table(data.frame(Metric=c('Samples','Species','Participants','Max_coordinate_change','Cailliez_constant','Ellipse_level'),
  Value=c(nrow(x),ncol(x),length(unique(meta$index)),delta,ord$ac,.68)),'validation.csv')
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
print(table(coords$Period));cat('Maximum change from previous coordinates:',delta,'\n')

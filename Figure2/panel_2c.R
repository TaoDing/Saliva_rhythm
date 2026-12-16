# Panel 2c: Night-versus-Day LEfSe
# Run from the package root: python3 run_panel.py --run 2c
# Source provenance and input mappings: manifest.json.

suppressPackageStartupMessages({library(dplyr);library(ggplot2)})
out<-'Metagenomic/lefse_day_vs_night'
raw<-read.delim(file.path(out,'tables/lefse_results.res'),header=FALSE,sep='\t',quote='',
  col.names=c('Taxon_ID','Log10_max_mean','LEfSe_enriched_group','LDA_score','LEfSe_KW_P'),
  colClasses=c('character','numeric','character','numeric','character'),na.strings=c('','-'),check.names=FALSE)
stats<-read.csv(file.path(out,'tables/all_species_screening_statistics.csv'))
stopifnot(nrow(raw)==236,!anyDuplicated(raw$Taxon_ID),setequal(raw$Taxon_ID,stats$Taxon_ID))
all<-left_join(stats,raw,by='Taxon_ID')
all$LEfSe_KW_P<-as.numeric(all$LEfSe_KW_P)
all$Selected<-!is.na(all$LEfSe_enriched_group)&!is.na(all$LDA_score)&abs(all$LDA_score)>2
selected<-all[all$Selected,]
stopifnot(all(selected$KW_P<.05),all(selected$Subject_consistency_pass),
  all(selected$LEfSe_enriched_group==selected$Mean_enriched_group),
  max(abs(selected$KW_P-selected$LEfSe_KW_P))<1e-10,
  sum(!is.na(all$LEfSe_KW_P))==sum(all$KW_P<.05&all$Subject_consistency_pass))
selected$Signed_LDA<-ifelse(selected$LEfSe_enriched_group=='Day',abs(selected$LDA_score),-abs(selected$LDA_score))
selected<-selected[order(selected$Signed_LDA),]
selected$Taxon<-factor(selected$Taxon,levels=selected$Taxon)
write.csv(all,file.path(out,'tables/all_species_LEfSe_results.csv'),row.names=FALSE,na='')
write.csv(selected,file.path(out,'tables/LEfSe_selected_species.csv'),row.names=FALSE,na='')
colors<-c(Day='#F8766D',Night='#619CFF')
if(nrow(selected)) {
  p<-ggplot(selected,aes(Signed_LDA,Taxon,fill=LEfSe_enriched_group))+
    geom_vline(xintercept=0,colour='grey25',linewidth=.5)+
    geom_vline(xintercept=c(-2,2),colour='grey65',linewidth=.4,linetype=3)+
    geom_col(width=.72)+scale_fill_manual(values=colors,breaks=c('Day','Night'),name=NULL)+
    scale_x_continuous(labels=function(z)format(abs(z),trim=TRUE),expand=expansion(mult=c(.06,.06)))+
    labs(x='LDA score (log10)',y=NULL,title='Day versus Night',
      subtitle='Metagenomic species; LEfSe with participant subclasses',
      caption='Night: A-B; Day: C-D-E. Daily-period means: 18 per group from 3 participants.\nKW P < 0.05; matched-subject subclass consistency; LDA > 2. Exploratory repeated-measures analysis.')+
    theme_classic(base_size=11,base_family='Arial')+
    theme(axis.text.y=element_text(face='italic',colour='black',size=10.5),
      axis.text.x=element_text(colour='black'),axis.ticks.y=element_blank(),axis.line.y=element_blank(),
      legend.position='top',plot.title=element_text(face='bold',size=15),
      plot.subtitle=element_text(size=10.5),plot.caption=element_text(size=8.5,hjust=0,colour='grey30'),
      plot.margin=margin(12,20,12,12))
} else {
  p<-ggplot()+annotate('text',x=0,y=0,label='No species met the prespecified LEfSe thresholds.')+theme_void()
}
for(ext in c('png','pdf','svg')) ggsave(file.path(out,'figures',paste0('Day_vs_Night_LEfSe_LDA.',ext)),
  p,width=10,height=max(5.5,nrow(selected)*.235+2.1),dpi=320,bg='white',
  device=if(ext=='svg')grDevices::svg else if(ext=='pdf')grDevices::cairo_pdf else 'png')
summary<-data.frame(Metric=c('Input_species','Raw_Day_samples','Raw_Night_samples','Daily_profiles_per_group',
  'Participants','KW_P_lt_005','KW_Q_BH_lt_005','KW_and_subject_consistency','LDA_selected','Day_enriched','Night_enriched',
  'Selected_with_KW_Q_BH_lt_005','Selected_with_subject_exact_P_lt_005'),
  Value=c(nrow(all),54,36,18,3,sum(all$KW_P<.05),sum(all$KW_Q_BH<.05),
    sum(all$KW_P<.05&all$Subject_consistency_pass),nrow(selected),
    sum(selected$LEfSe_enriched_group=='Day'),sum(selected$LEfSe_enriched_group=='Night'),
    sum(selected$KW_Q_BH<.05),sum(selected$Subject_exact_P<.05)))
write.csv(summary,file.path(out,'tables/analysis_summary.csv'),row.names=FALSE)
capture.output(sessionInfo(),file=file.path(out,'logs/R_sessionInfo.txt'))
print(summary)
print(selected %>% arrange(desc(abs(LDA_score))) %>% select(Taxon,LEfSe_enriched_group,LDA_score,KW_P,KW_Q_BH) %>% head(10))

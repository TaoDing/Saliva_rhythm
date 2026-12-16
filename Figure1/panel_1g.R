# Panel 1g: Ten rhythmic-species trajectories
# Run from the package root: python3 run_panel.py --run 1g
# Source provenance and input mappings: manifest.json.

suppressPackageStartupMessages({library(dplyr);library(tidyr);library(ggplot2)})
base<-'Metagenomic/rhythm_day1_day6_updated'
out<-file.path(base,'top10_trajectories')
dir.create(file.path(out,'figures'),recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(out,'tables'),recursive=TRUE,showWarnings=FALSE)
checks<-read.csv(file.path(base,'tables/input_checksums.csv'))
stopifnot(all(as.character(tools::md5sum(checks$File))==checks$MD5))
meta<-read.csv(file.path(base,'tables/Metagenomic_species_sample_metadata.csv'))
ab<-read.csv(file.path(base,'tables/Metagenomic_species_relative_abundance_percent.csv'),check.names=FALSE)
stopifnot(nrow(meta)==126,length(unique(meta$index))==3,all(table(meta$Site)==3),setequal(meta$Site,1:42))

# Read the actual previous genus palette, without executing its analysis script.
old_script<-readLines('16s/run_day1_day6_alpha_analysis.R')
start<-which(startsWith(old_script,'reference_genus_colors <- c('))
end<-start+which(trimws(old_script[(start+1):length(old_script)])==')')[1]
palette_env<-new.env(parent=baseenv())
eval(parse(text=old_script[start:end]),envir=palette_env)
genus_colors<-palette_env$reference_genus_colors
genus_colors<-c(genus_colors,Haemophilus='#C08040')

save_table<-function(x,name)write.csv(x,file.path(out,'tables',name),row.names=FALSE,na='')
shades<-data.frame(xmin=seq(7,42,7)-.5,xmax=pmin(seq(7,42,7)+1.5,42.5))
all_selected<-list()
for(method in c('Cosinor')){
  selected<-read.csv(file.path(base,'tables',paste0('Metagenomic_species_',method,'_top10_labelled_taxa.csv')))
  selected<-selected[order(selected$Label_rank),]
  stopifnot(nrow(selected)==10,!anyDuplicated(selected$Taxon_ID),
    all(selected$Taxon_ID %in% ab$Taxon_ID),all(selected$Genus %in% names(genus_colors)))
  selected$Color<-unname(genus_colors[selected$Genus])
  selected$Color_source<-ifelse(selected$Genus=='Haemophilus','Supplementary color; absent from legacy palette','Legacy genus palette')
  all_selected[[method]]<-selected %>% transmute(Method=method,Rank=Label_rank,Taxon_ID,Taxon,Genus,Color,Color_source)
  raw<-ab[match(selected$Taxon_ID,ab$Taxon_ID),c('Taxon_ID',meta$ID)] %>%
    pivot_longer(-Taxon_ID,names_to='ID',values_to='RA_percent') %>%
    left_join(meta %>% select(ID,index,Day,Time,Site),by='ID') %>%
    left_join(selected %>% select(Taxon_ID,Taxon,Genus,Label_rank,Color),by='Taxon_ID')
  stopifnot(nrow(raw)==1260,!anyNA(raw$RA_percent),!anyNA(raw$Site),all(raw$RA_percent>=0))
  summary<-raw %>% group_by(Taxon_ID,Taxon,Genus,Label_rank,Color,Site,Day,Time) %>%
    summarise(n=n(),mean=mean(RA_percent),SD=sd(RA_percent),SE=SD/sqrt(n),.groups='drop') %>%
    mutate(lower=pmax(0,mean-SE),upper=mean+SE) %>% arrange(Label_rank,Site)
  stopifnot(nrow(summary)==420,all(summary$n==3),all(is.finite(summary$SE)))
  summary$Taxon<-factor(summary$Taxon,levels=selected$Taxon)
  save_table(raw,paste0(method,'_top10_sample_abundance.csv'))
  save_table(summary,paste0(method,'_top10_42point_mean_SE.csv'))
  save_table(all_selected[[method]],paste0(method,'_top10_species_palette.csv'))
  p<-ggplot(summary,aes(x=Site,y=mean,colour=Genus,group=Taxon))+
    geom_rect(data=shades,aes(xmin=xmin,xmax=xmax,ymin=-Inf,ymax=Inf),inherit.aes=FALSE,
      fill='#E3E3E3',colour=NA)+
    geom_errorbar(aes(ymin=lower,ymax=upper),width=.16,linewidth=.55,alpha=.9)+
    geom_line(linewidth=.85)+geom_point(size=1.8)+
    facet_wrap(~Taxon,ncol=2,scales='free_y',strip.position='top')+
    scale_colour_manual(values=genus_colors)+
    scale_x_continuous(breaks=seq(0,42,7),limits=c(0,42.7),expand=c(0,0))+
    scale_y_continuous(limits=c(0,NA),breaks=scales::breaks_pretty(n=4),expand=expansion(mult=c(.01,.12)))+
    labs(x='Sampling Site',y='Relative Abundance (%)',tag='g',
      caption=paste0(method,' top 10 by amplitude among FDR-significant species; mean +/- SE, n = 3 participants; Day1-Day6'))+
    theme_classic(base_size=12)+
    theme(legend.position='none',strip.background=element_blank(),
      strip.text=element_text(face='bold.italic',size=12,margin=margin(t=4,b=4)),
      axis.text=element_text(colour='black',size=10),axis.title=element_text(face='bold',size=12),
      axis.line=element_line(linewidth=.65),axis.ticks=element_line(linewidth=.55),
      axis.ticks.length=grid::unit(.12,'cm'),panel.spacing.y=grid::unit(.16,'cm'),
      plot.tag=element_text(face='bold',size=25),plot.tag.position=c(.005,.997),
      plot.caption=element_text(size=8.3,colour='grey30',hjust=.5,margin=margin(t=10)),
      plot.margin=margin(15,18,12,15))
  for(ext in c('png','pdf','svg'))ggsave(file.path(out,'figures',paste0('metagenomic_',method,'_top10_species_42point_trajectories.',ext)),
    p,device=if(ext=='svg')grDevices::svg else ext,width=10,height=17.2,dpi=350,bg='white',limitsize=FALSE)
  cat(method,':',nrow(summary),'mean/SE points; 10 species; saved\n')
}
save_table(bind_rows(all_selected),'all_top10_selection_and_palette.csv')
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))

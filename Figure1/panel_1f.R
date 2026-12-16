# Panel 1f: Species rhythmicity
# Run from the package root: python3 run_panel.py --run 1f
# Source provenance and input mappings: manifest.json.

suppressPackageStartupMessages({
  library(rhdf5); library(Matrix); library(readxl); library(dplyr)
  library(lme4); library(MetaCycle); library(ggplot2); library(ggrepel); library(patchwork)
})
set.seed(20260907)
args<-commandArgs(trailingOnly=TRUE)
metagenomic_only<-'--metagenomic-only' %in% args
logp_only<-'--logp-only' %in% args
label_arg<-args[startsWith(args,'--top-labels=')]
n_labels<-if(length(label_arg))as.integer(sub('--top-labels=','',label_arg[1],fixed=TRUE))else 5L
stopifnot(is.finite(n_labels),n_labels>=1)
out <- if(metagenomic_only)'Metagenomic/rhythm_day1_day6_updated'else'taxon_rhythm_day1_day6'
dir.create(file.path(out,'tables'),recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(out,'figures'),recursive=TRUE,showWarnings=FALSE)
save_table <- function(x,name)write.csv(x,file.path(out,'tables',name),row.names=FALSE,na='')
hours <- c(A=8,B=8.5,C=9.5,D=12.5,E=18.5,F=21.5,G=22.5)
annotate_meta <- function(m){
  m$Day_num <- as.integer(sub('Day','',m$Day))
  m$Time_num <- match(m$Time,LETTERS[1:7])
  m$Site <- (m$Day_num-1)*7+m$Time_num
  m$time_hour <- unname(hours[as.character(m$Time)])
  m$elapsed_hour <- 24*(m$Day_num-1)+m$time_hour
  m$Subject <- factor(m$index)
  m$DayF <- factor(m$Day_num)
  m$SubjectDay <- interaction(m$Subject,m$DayF,drop=TRUE)
  m$sin24 <- sin(2*pi*m$time_hour/24)
  m$cos24 <- cos(2*pi*m$time_hour/24)
  stopifnot(!anyDuplicated(m$ID),!anyDuplicated(m[c('index','Site')]),
    setequal(unique(m$Site),1:42),all(is.finite(m$time_hour)))
  m
}

# Metagenomics: every supplied species, no prevalence/significance/Top20 filter.
meta_m <- read.delim('Metagenomic/metatable.txt',row.names=1,check.names=FALSE)
species <- read.delim('Metagenomic/Species_table.txt',check.names=FALSE)
tax_m <- read.delim('Metagenomic/Tax_table.txt',check.names=FALSE)
meta_m <- meta_m[meta_m$Day %in% paste0('Day',1:6)&meta_m$Time %in% LETTERS[1:7],]
ids_m <- names(species)[names(species) %in% rownames(meta_m)]
meta_m <- annotate_meta(meta_m[ids_m,])
ra_m <- as.matrix(species[,ids_m,drop=FALSE]); storage.mode(ra_m)<-'double'
rownames(ra_m)<-species$Species
stopifnot(!anyDuplicated(rownames(ra_m)),all(is.finite(ra_m)),all(ra_m>=0),
  all(abs(colSums(ra_m)-100)<.01))
ra_m <- sweep(ra_m,2,colSums(ra_m),'/')*100
tax_m <- tax_m[match(rownames(ra_m),tax_m$OTU_ID),]
info_m <- data.frame(Taxon_ID=rownames(ra_m),Taxon=gsub('_',' ',rownames(ra_m)),
  Phylum=tax_m$Phylum,Genus=tax_m$Genus,Unresolved_genus=FALSE)
stopifnot(length(ids_m)==nrow(meta_m),!anyNA(tax_m$OTU_ID))
sets<-list(Metagenomic_species=list(ra=ra_m,meta=meta_m,info=info_m))

# 16S: reproduce the earlier Day1–Day6 ASV filtering, then aggregate all genera.
if(!metagenomic_only){
biom <- '16s/feature-table.10000.biom'
sid <- as.character(h5read(biom,'sample/ids'))
oid <- as.character(h5read(biom,'observation/ids'))
otu <- sparseMatrix(i=as.integer(h5read(biom,'sample/matrix/indices'))+1L,
  p=as.integer(h5read(biom,'sample/matrix/indptr')),
  x=as.numeric(h5read(biom,'sample/matrix/data')),dims=c(length(oid),length(sid)))
dimnames(otu)<-list(oid,sid)
meta_s <- as.data.frame(read_excel('16s/saliva_metadata.xlsx'))
meta_s <- meta_s[match(sid,meta_s$ID),]
stopifnot(!anyNA(meta_s$ID))
otu <- otu[Matrix::rowSums(otu)>100,,drop=FALSE]
keep <- meta_s$cohort=='long' & !meta_s$index %in% c('LH','WW') &
  meta_s$Day %in% paste0('Day',1:6) & meta_s$Time %in% LETTERS[1:7]
coverage <- meta_s[keep,] %>% distinct(index,Day) %>% count(index)
keep <- keep & meta_s$index %in% coverage$index[coverage$n==6]
meta_s <- annotate_meta(meta_s[keep,c('ID','index','Day','Time')])
otu <- otu[,keep,drop=FALSE]
otu <- otu[Matrix::rowSums(otu)>1000,,drop=FALSE]
previous <- read.csv('16s/day1_day6_alpha_results/tables/alpha_diversity_per_sample.csv')
stopifnot(setequal(meta_s$ID,previous$ID),nrow(otu)==424)
tax_s <- read.delim('16s/silva.taxonomy.txt',check.names=FALSE)
tax_s <- tax_s[match(rownames(otu),tax_s$OTU_ID),]
stopifnot(!anyNA(tax_s$OTU_ID))
g<-trimws(tax_s$Genus); ph<-trimws(tax_s$Phylum); fam<-trimws(tax_s$Family)
bad<-is.na(g)|g==''|g %in% c('Unclassified','uncultured','unknown','NA')
ph[is.na(ph)|ph=='']<-'Unclassified'
fam[is.na(fam)|fam=='']<-ph[is.na(fam)|fam=='']
g[bad]<-paste0('Unclassified_',fam[bad])
keys<-paste(ph,g,sep='|||')
gc<-rowsum(as.matrix(otu),group=keys,reorder=FALSE)
ra_s<-sweep(gc,2,Matrix::colSums(otu),'/')*100
parts<-strsplit(rownames(ra_s),'|||',fixed=TRUE)
info_s<-data.frame(Taxon_ID=rownames(ra_s),Taxon=vapply(parts,`[`,character(1),2),
  Phylum=vapply(parts,`[`,character(1),1),Genus=vapply(parts,`[`,character(1),2))
info_s$Unresolved_genus<-grepl('^Unclassified_',info_s$Taxon)
save_table(data.frame(ASV=rownames(otu),Taxon_ID=keys,Original_genus=tax_s$Genus),
  '16s_asv_to_genus_mapping.csv')
stopifnot(all(abs(colSums(ra_s)-100)<1e-8))
sets[['16S_genus']]<-list(ra=ra_s,meta=meta_s,info=info_s)
}

# Both datasets use the same model: fixed subject and day effects, plus a
# subject-day random intercept. Fixed subject effects avoid estimating a population
# subject variance from only three metagenomic participants. Abundance is in %.
# Scaling by taxon SD is numerical conditioning only; amplitudes are returned to %.
fit_cosinor <- function(y,meta){
  base<-data.frame(Cosinor_p=NA_real_,Cosinor_amplitude=0,Cosinor_peak_clock_hour=NA_real_,
    Cosinor_statistic=NA_real_,Cosinor_model='',Cosinor_status='',Cosinor_warning='',
    Cosinor_negative_prediction_fraction=NA_real_)
  if(!all(is.finite(y))||sd(y)==0){base$Cosinor_status<-'constant_or_nonfinite';return(base)}
  scale_y<-sd(y); d<-meta; d$Value<-y/scale_y
  captured<-character()
  ans<-tryCatch(withCallingHandlers({
    full<-suppressMessages(lmer(Value~Subject+DayF+sin24+cos24+(1|SubjectDay),
      data=d,REML=FALSE,control=lmerControl(optimizer='bobyqa',optCtrl=list(maxfun=50000))))
    model<-'ML mixed cosinor: subject + day + (1|subject_day)'
    if(isSingular(full)){
      # Same fixed-effects Gaussian ML comparison with the unsupported random term removed.
      full<-lm(Value~Subject+DayF+sin24+cos24,data=d)
      null<-lm(Value~Subject+DayF,data=d)
      model<-'ML fixed cosinor: subject + day; random variance zero'
      co<-coef(full); conv<-character()
    }else{
      null<-suppressMessages(lmer(Value~Subject+DayF+(1|SubjectDay),data=d,REML=FALSE,
        control=lmerControl(optimizer='bobyqa',optCtrl=list(maxfun=50000))))
      co<-fixef(full); conv<-full@optinfo$conv$lme4$messages
    }
    stat<-max(0,2*(as.numeric(logLik(full))-as.numeric(logLik(null))))
    p<-pchisq(stat,df=2,lower.tail=FALSE)
    status<-if(length(conv))'convergence_warning' else 'ok'
    data.frame(Cosinor_p=p,
      Cosinor_amplitude=sqrt(co['sin24']^2+co['cos24']^2)*scale_y,
      Cosinor_peak_clock_hour=(atan2(co['sin24'],co['cos24'])*24/(2*pi))%%24,
      Cosinor_statistic=stat,Cosinor_model=model,Cosinor_status=status,
      Cosinor_warning=paste(unique(c(captured,conv)),collapse=';'),
      Cosinor_negative_prediction_fraction=mean(fitted(full)<0),row.names=NULL)
  },warning=function(w){captured<<-c(captured,conditionMessage(w));invokeRestart('muffleWarning')}),
  error=function(e){base$Cosinor_status<-'fit_failed';base$Cosinor_warning<-conditionMessage(e);base})
  ans
}
all_results<-list(); summaries<-list()
for(dataset in names(sets)){
  input<-sets[[dataset]]; ra<-input$ra; meta<-input$meta; info<-input$info
  cat(dataset,':',nrow(ra),'taxa,',ncol(ra),'samples,',nlevels(meta$Subject),'subjects\n')
  save_table(meta,paste0(dataset,'_sample_metadata.csv'))
  save_table(data.frame(Taxon_ID=rownames(ra),ra,check.names=FALSE),paste0(dataset,'_relative_abundance_percent.csv'))
  means<-sapply(1:42,function(site)rowMeans(ra[,meta$Site==site,drop=FALSE]))
  colnames(means)<-paste0('Site',1:42)
  save_table(data.frame(Taxon_ID=rownames(means),means),paste0(dataset,'_42point_means.csv'))
  jinput<-data.frame(CycID=rownames(means),means,check.names=FALSE)
  j<-meta2d(infile=paste0(dataset,'.csv'),inDF=jinput,filestyle='csv',timepoints=0:41,
    minper=7,maxper=7,cycMethod='JTK',outputFile=FALSE,outIntegration='noIntegration',releaseNote=FALSE)$JTK
  save_table(j,paste0(dataset,'_JTK_raw_output.csv'))
  fits<-lapply(seq_len(nrow(ra)),function(k){
    if(k%%50==0)cat(dataset,'Cosinor',k,'/',nrow(ra),'\n')
    fit_cosinor(ra[k,],meta)
  })
  r<-cbind(info,bind_rows(fits))
  r$Dataset<-dataset
  r$N_samples<-ncol(ra); r$N_subjects<-nlevels(meta$Subject)
  r$Mean_RA_percent<-rowMeans(ra)
  r$Prevalence<-rowMeans(ra>0)
  r$Low_prevalence_flag<-r$Prevalence<.1
  r$Cosinor_FDR<-p.adjust(r$Cosinor_p,method='BH',n=nrow(r))
  ji<-match(r$Taxon_ID,j$CycID)
  r$JTK_p<-as.numeric(j$ADJ.P[ji]);r$JTK_FDR<-p.adjust(r$JTK_p,'BH',n=nrow(r))
  r$JTK_amplitude<-as.numeric(j$AMP[ji])
  r$JTK_reported_period_index<-as.numeric(j$PER[ji])
  r$JTK_phase_index<-as.numeric(j$LAG[ji])
  r$JTK_status<-ifelse(apply(means,1,sd)==0,'constant_series',
    ifelse(r$JTK_amplitude==0,'zero_amplitude_returned','ok'))
  r$Cosinor_log2_amplitude<-ifelse(r$Cosinor_amplitude>0,log2(r$Cosinor_amplitude),-Inf)
  r$JTK_log2_amplitude<-ifelse(r$JTK_amplitude>0,log2(r$JTK_amplitude),-Inf)
  r$Both_FDR_significant<-r$Cosinor_FDR<.05&r$JTK_FDR<.05
  r$Cosinor_FDR_significant<-r$Cosinor_FDR<.05
  r$JTK_FDR_significant<-r$JTK_FDR<.05
  save_table(r,paste0(dataset,'_all_taxa_tests.csv'))
  all_results[[dataset]]<-r
  summaries[[dataset]]<-data.frame(Dataset=dataset,Taxa=nrow(r),Samples=ncol(ra),
    Subjects=nlevels(meta$Subject),Unresolved_genus=sum(r$Unresolved_genus),
    Cosinor_p_lt_005=sum(r$Cosinor_p<.05,na.rm=TRUE),
    Cosinor_FDR_lt_005=sum(r$Cosinor_FDR<.05,na.rm=TRUE),
    JTK_p_lt_005=sum(r$JTK_p<.05,na.rm=TRUE),JTK_FDR_lt_005=sum(r$JTK_FDR<.05,na.rm=TRUE),
    Both_FDR_lt_005=sum(r$Both_FDR_significant,na.rm=TRUE),
    JTK_zero_amplitude=sum(r$JTK_amplitude==0),
    Cosinor_failed=sum(r$Cosinor_status!='ok'))
}
rall<-bind_rows(all_results); save_table(rall,'all_datasets_taxon_tests.csv')
summary_table<-bind_rows(summaries);save_table(summary_table,'analysis_summary.csv')

# Every taxon stays in the plot. A zero amplitude has log2=-Inf and uses a
# separately labelled left-hand column, not an invented positive pseudocount.
plot_taxa<-function(r,method,tag,logp=FALSE){
  d<-r
  d$P<-d[[paste0(method,'_p')]];d$FDR<-d[[paste0(method,'_FDR')]]
  d$Amp<-d[[paste0(method,'_amplitude')]]
  d$Zero_amp<-d$Amp<=0 | !is.finite(d$Amp)
  finite_x<-log2(d$Amp[!d$Zero_amp])
  zero_x<-floor(min(c(finite_x,-1)))-3
  d$X<-ifelse(d$Zero_amp,zero_x,log2(d$Amp))
  d$Significance<-factor(ifelse(!is.na(d$FDR)&d$FDR<.05,'FDR < 0.05','FDR >= 0.05'),
    levels=c('FDR < 0.05','FDR >= 0.05'))
  d$Y<-if(logp)-log10(pmax(d$P,.Machine$double.xmin)) else d$P
  d$No_test<-!is.finite(d$P)
  if(any(d$No_test)) d$Y[d$No_test]<-if(logp)-.5 else -.05
  # Label the requested number of largest amplitudes among FDR hits, then remaining
  # largest-amplitude taxa. Selection affects labels only, never inclusion.
  label_ids<-c(d %>% filter(FDR<.05,!Zero_amp) %>% arrange(desc(Amp),Taxon_ID) %>% head(n_labels) %>% pull(Taxon_ID))
  if(length(label_ids)<n_labels)label_ids<-c(label_ids,d %>% filter(!Taxon_ID %in% label_ids,!Zero_amp) %>%
    arrange(desc(Amp),Taxon_ID) %>% head(n_labels-length(label_ids)) %>% pull(Taxon_ID))
  d$Labelled<-d$Taxon_ID %in% label_ids
  labelled_table<-d[match(label_ids,d$Taxon_ID),]
  labelled_table$Label_rank<-seq_len(nrow(labelled_table))
  save_table(labelled_table,paste0(r$Dataset[1],'_',method,'_top',n_labels,'_labelled_taxa.csv'))
  labels<-d[d$Taxon_ID %in% label_ids,]
  labels<-labels[order(labels$X),]
  label_nudge<-if(logp)rep(0,nrow(labels))else seq(.12,.40,length.out=nrow(labels))-labels$Y
  ttl<-paste(if(r$Dataset[1]=='Metagenomic_species')'Metagenomics: species' else '16S: genus',
    if(method=='JTK')'JTK (sample index)' else 'Cosinor (24 h)',sep=' | ')
  subtitle<-sprintf('All %d taxa; %d FDR < 0.05; %d zero-amplitude',nrow(d),sum(d$FDR<.05,na.rm=TRUE),sum(d$Zero_amp))
  xbreaks<-pretty(range(finite_x),n=5)
  if(any(d$Zero_amp)){xbreaks<-c(zero_x,xbreaks[xbreaks>zero_x+1]);xlabels<-c('amp = 0',as.character(xbreaks[-1]))}
  else xlabels<-as.character(xbreaks)
  p<-ggplot(d,aes(X,Y))+
    geom_hline(yintercept=if(logp)-log10(.05) else .05,linetype='dashed',colour='grey60',linewidth=.45)+
    geom_point(aes(colour=Significance,shape=Zero_amp),size=2.25,alpha=.82)+
    geom_text_repel(data=labels,aes(label=Taxon),fontface='italic',size=if(n_labels>5)3.1 else 3.25,
      seed=20260907,max.overlaps=Inf,min.segment.length=0,box.padding=.55,point.padding=.45,
      segment.colour='grey50',segment.size=.35,max.iter=50000,max.time=3,
      nudge_y=label_nudge)+
    scale_colour_manual(values=c('FDR < 0.05'='#D7191C','FDR >= 0.05'='#111111'),drop=FALSE)+
    scale_shape_manual(values=c(`FALSE`=16,`TRUE`=17),guide='none')+
    scale_x_continuous(breaks=xbreaks,labels=xlabels,expand=expansion(mult=c(.06,.15)))+
    labs(title=ttl,subtitle=subtitle,tag=tag,
      x=paste0('log2(',method,' amplitude [percentage points])'),
      y=if(logp)paste0('-log10(',method,' p-value)')else paste0(method,' p-value'),colour=NULL)+
    theme_classic(base_size=12)+
    theme(plot.title=element_text(size=12,face='bold',hjust=.5),
      plot.subtitle=element_text(size=10,hjust=.5,colour='grey30'),
      axis.line=element_line(linewidth=.85),axis.ticks=element_line(linewidth=.65),
      axis.text=element_text(colour='black'),axis.title=element_text(size=11),
      legend.position='bottom',legend.text=element_text(size=10),
      plot.tag=element_text(size=22,face='bold'),plot.tag.position=c(.01,.99),
      plot.margin=margin(12,15,10,15))
  if(!logp)p<-p+scale_y_continuous(breaks=c(0,.05,.25,.5,.75,1),limits=c(if(any(d$No_test))-.08 else -.025,1.06),expand=c(0,0))
  save_table(d,paste0(r$Dataset[1],'_',method,if(logp)'_logp'else'_rawp','_plotted_points.csv'))
  p
}
save_plot<-function(p,name,w,h){
  for(ext in c('png','pdf','svg'))ggsave(file.path(out,'figures',paste0(name,'.',ext)),p,
    device=if(ext=='svg')grDevices::svg else ext,width=w,height=h,dpi=350,bg='white',limitsize=FALSE)
}
rawplots<-list();logplots<-list();k<-0
for(dataset in names(all_results))for(method in c('Cosinor','JTK')){
  k<-k+1;tag<-letters[k]
  if(!logp_only){
    p<-plot_taxa(all_results[[dataset]],method,tag,FALSE)
    rawplots[[k]]<-p
    save_plot(p,paste0(dataset,'_',method,'_all_taxa'),7.6,6)
  }
  pl<-plot_taxa(all_results[[dataset]],method,tag,TRUE)
  logplots[[k]]<-pl
  save_plot(pl,paste0(dataset,'_',method,'_all_taxa_logp'),if(n_labels>5)8.5 else 7.6,if(n_labels>5)6.5 else 6)
}
if(!logp_only)save_plot(wrap_plots(rawplots,ncol=2,guides='collect')&theme(legend.position='bottom'),
  'all_taxa_cosinor_JTK_amplitude_pvalue',15.2,11)
save_plot(wrap_plots(logplots,ncol=2,guides='collect')&theme(legend.position='bottom'),
  if(metagenomic_only)paste0('metagenomic_species_Cosinor_JTK_logp_top',n_labels)else'all_taxa_cosinor_JTK_amplitude_logp',
  if(n_labels>5)17 else 15.2,if(metagenomic_only)6.8 else 11)
save_table(rall %>% filter(Both_FDR_significant) %>% arrange(Dataset,desc(Cosinor_amplitude)),
  'both_methods_FDR_significant_taxa.csv')
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
input_files<-c(if(!metagenomic_only)c(biom,'16s/saliva_metadata.xlsx','16s/silva.taxonomy.txt'),
  'Metagenomic/Species_table.txt','Metagenomic/Tax_table.txt','Metagenomic/metatable.txt')
save_table(data.frame(File=input_files,MD5=as.character(tools::md5sum(input_files))),
  'input_checksums.csv')
stopifnot(nrow(rall)==sum(vapply(sets,function(s)nrow(s$ra),integer(1))),
  all(rall$JTK_p>=0&rall$JTK_p<=1),all(rall$Cosinor_p>=0&rall$Cosinor_p<=1,na.rm=TRUE))
print(summary_table);cat('Completed:',out,'\n')

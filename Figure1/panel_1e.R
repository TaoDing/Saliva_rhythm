# Panel 1e: Bacterial load
# Run from the package root: python3 run_panel.py --run 1e
# Source provenance and input mappings: manifest.json.

suppressPackageStartupMessages({
  library(rhdf5); library(Matrix); library(readxl); library(dplyr)
  library(ggplot2); library(patchwork); library(lme4); library(tseries)
  library(MetaCycle)
})
set.seed(20260906)
refined <- '--refined' %in% commandArgs(trailingOnly=TRUE)
out <- if(refined) '16s/alpha_qpcr_day1_day6_refined' else '16s/alpha_qpcr_day1_day6_results'
dir.create(file.path(out,'figures'),recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(out,'tables'),recursive=TRUE,showWarnings=FALSE)
save_table <- function(x,name) write.csv(x,file.path(out,'tables',name),row.names=FALSE,na='')
palette <- c(A='#D73027',B='#4575B4',C='#91BFDB',D='#FFFFBF',E='#FEE090',F='#FC8D59',G='#4A1486')
hours <- c(A=8,B=8.5,C=9.5,D=12.5,E=18.5,F=21.5,G=22.5)

# Recompute Shannon from ASVs with the same filtering as the existing Day1–Day6 analysis.
biom <- '16s/feature-table.10000.biom'
samples <- as.character(h5read(biom,'sample/ids'))
obs <- as.character(h5read(biom,'observation/ids'))
otu <- sparseMatrix(i=as.integer(h5read(biom,'sample/matrix/indices'))+1L,
  p=as.integer(h5read(biom,'sample/matrix/indptr')),
  x=as.numeric(h5read(biom,'sample/matrix/data')),dims=c(length(obs),length(samples)))
colnames(otu) <- samples
metadata <- as.data.frame(read_excel('16s/saliva_metadata.xlsx'))
metadata <- metadata[match(samples,metadata$ID),]
stopifnot(!anyNA(metadata$ID))
otu <- otu[Matrix::rowSums(otu)>100,,drop=FALSE]
candidate <- metadata$cohort=='long' & !metadata$index %in% c('LH','WW') &
  metadata$Day %in% paste0('Day',1:6) & metadata$Time %in% LETTERS[1:7]
coverage <- metadata[candidate,] %>% distinct(index,Day) %>% count(index)
subjects <- coverage$index[coverage$n==6]
keep <- candidate & metadata$index %in% subjects
a <- metadata[keep,c('ID','index','Day','Time')]
otu <- otu[,keep,drop=FALSE]
otu <- otu[Matrix::rowSums(otu)>1000,,drop=FALSE]
depth <- Matrix::colSums(otu)
stopifnot(all(depth>0))
entropy <- otu
prob <- otu@x / rep(depth,diff(otu@p))
entropy@x <- -prob*log(prob)
a$Shannon <- as.numeric(Matrix::colSums(entropy))
a$Day_num <- as.integer(sub('Day','',a$Day))
a$Time_num <- match(a$Time,LETTERS[1:7])
a$Site <- (a$Day_num-1)*7+a$Time_num
a$time_hour <- unname(hours[a$Time])
a$elapsed_hour <- (a$Day_num-1)*24+a$time_hour
a <- a[order(a$index,a$Site),]
stopifnot(!anyDuplicated(a$ID),!anyDuplicated(a[c('index','Site')]),identical(sort(unique(a$Site)),as.numeric(1:42)))
previous <- read.csv('16s/day1_day6_alpha_results/tables/alpha_diversity_per_sample.csv')
stopifnot(setequal(a$ID,previous$ID),max(abs(a$Shannon-previous$Shannon[match(a$ID,previous$ID)]))<1e-10)

# Match literal IDs; use the curated 16S Day and Time fields for BOTH panels.
# Do not infer WXR D1/D2 aliases or derive analysis day from the sample name.
q <- read.delim('20211228_qpcr_results.txt',check.names=FALSE)
stopifnot(all(is.finite(q$Copy)),all(q$Copy>0))
q$Source_row <- seq_len(nrow(q))+1L
q_relevant <- q[q$ID %in% a$ID,]
duplicates <- q_relevant %>% group_by(ID) %>% filter(n()>1) %>% ungroup()
save_table(duplicates,'qpcr_duplicate_records.csv')
q_agg <- q_relevant %>% group_by(ID) %>% summarise(Copy=mean(Copy),n_qpcr=n(),
  Copy_min=min(Copy),Copy_max=max(Copy),replicate_fold=Copy_max/Copy_min,
  Panel=paste(Panel,collapse=';'),qpcr_Day=paste(unique(Day),collapse=';'),
  qpcr_Time=paste(unique(Time),collapse=';'),.groups='drop')
joined <- left_join(a,q_agg,by='ID')
joined$log10_Copy <- log10(joined$Copy)
joined$Included_in_qpcr <- is.finite(joined$log10_Copy) & (!refined | joined$ID!='LYM_Day2_E')
joined$Exclusion_reason <- ifelse(refined & joined$ID=='LYM_Day2_E',
  'User-requested exclusion of anomalous qPCR value (Copy=917)',
  ifelse(!is.finite(joined$log10_Copy),'No matched qPCR result',''))
save_table(joined,'sample_data_with_alpha_and_qpcr.csv')
save_table(joined[is.na(joined$Copy),],'samples_missing_qpcr.csv')
save_table(joined[!is.na(joined$Copy)&(joined$Day!=joined$qpcr_Day|joined$Time!=joined$qpcr_Time),],
  'metadata_day_time_alignment_audit.csv')
save_table(q[!q$ID %in% a$ID,],'qpcr_records_outside_16s_analysis.csv')
b <- joined[joined$Included_in_qpcr,]
if(refined){
  save_table(joined[joined$ID=='LYM_Day2_E',],'excluded_qpcr_sample.csv')
  stopifnot(!'LYM_Day2_E' %in% b$ID,nrow(b)==293,nrow(a)==305)
}
dat <- bind_rows(a %>% mutate(Metric='Shannon',Value=Shannon),
  b %>% mutate(Metric='BacterialLoad',Value=log10_Copy))
save_table(dat %>% count(Metric,index,name='n_samples'),'sample_counts_by_subject.csv')
means <- dat %>% group_by(Metric,Site,Day_num,Time,time_hour,elapsed_hour) %>%
  summarise(n=n(),mean=mean(Value),sd=sd(Value),.groups='drop') %>% arrange(Metric,Site)
stopifnot(all(table(means$Metric)==42))
save_table(means,'timepoint_summary.csv')

# 24h mixed cosinor at true clock times, adjusted for day and repeated subject/day.
cosinor <- function(d,label){
  d <- d %>% mutate(DayF=factor(Day_num),index=factor(index),
    subject_day=interaction(index,DayF,drop=TRUE),
    sin24=sin(2*pi*time_hour/24),cos24=cos(2*pi*time_hour/24))
  control <- lmerControl(optimizer='bobyqa')
  null <- lmer(Value~DayF+(1|index)+(1|subject_day),d,REML=FALSE,control=control)
  full <- lmer(Value~DayF+sin24+cos24+(1|index)+(1|subject_day),d,REML=FALSE,control=control)
  random_structure <- 'subject + subject_day'
  variance <- as.data.frame(VarCorr(full))
  if(isSingular(full) && variance$vcov[variance$grp=='subject_day']<1e-8){
    # Remove an unsupported zero-variance subject-day term from BOTH nested models.
    null <- lmer(Value~DayF+(1|index),d,REML=FALSE,control=control)
    full <- lmer(Value~DayF+sin24+cos24+(1|index),d,REML=FALSE,control=control)
    random_structure <- 'subject; zero-variance subject_day removed'
  }
  test <- anova(null,full)
  co <- fixef(full)
  saveRDS(full,file.path(out,'tables',paste0('model_',label,'.rds')))
  data.frame(Analysis=label,N=nrow(d),N_subjects=nlevels(d$index),P=test$`Pr(>Chisq)`[2],
    Chisq=test$Chisq[2],Df=2,Amplitude=sqrt(co['sin24']^2+co['cos24']^2),
    Peak_clock_hour=(atan2(co['sin24'],co['cos24'])*24/(2*pi))%%24,
    Random_structure=random_structure,Singular=isSingular(full),Convergence=paste(full@optinfo$conv$lme4$messages,collapse=';'),row.names=NULL)
}
cos <- bind_rows(lapply(c('Shannon','BacterialLoad'),function(m)cosinor(filter(dat,Metric==m),m)))
cos$FDR_BH <- p.adjust(cos$P,'BH')
save_table(cos,'cosinor_24h_tests.csv')
sensitivity <- bind_rows(cosinor(filter(dat,Metric=='BacterialLoad',n_qpcr==1),'BacterialLoad_without_duplicate_IDs'),
  cosinor(filter(dat,Metric=='Shannon',ID %in% b$ID),'Shannon_qpcr_matched_samples'),
  if(refined)cosinor(joined %>% filter(is.finite(log10_Copy)) %>% mutate(Value=log10_Copy),
    'BacterialLoad_original_including_LYM_Day2_E') else
    cosinor(filter(dat,Metric=='BacterialLoad',ID!='LYM_Day2_E'),'BacterialLoad_without_LYM_Day2_E'))
save_table(sensitivity,'cosinor_sensitivity_tests.csv')

# ADF is an index-series stationarity test, NOT a test of circadian rhythmicity.
adf <- bind_rows(lapply(c('Shannon','BacterialLoad'),function(m){
  d<-filter(means,Metric==m); warnings<-character()
  fit<-withCallingHandlers(adf.test(d$mean,k=3,alternative='stationary'),
    warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')})
  data.frame(Metric=m,N=42,Lag=3,Statistic=unname(fit$statistic),P=fit$p.value,
    P_bound=ifelse(any(grepl('smaller',warnings)),'<',ifelse(any(grepl('greater',warnings)),'>','=')),
    Warning=paste(warnings,collapse=';'))
}))
adf$FDR_BH <- p.adjust(adf$P,'BH')
save_table(adf,'adf_42point_mean_tests.csv')

# Supplemental JTK: 7 sample-index units per day, not a real-time 24h test.
jtk_input <- data.frame(CycID=c('Shannon','BacterialLoad'))
for(site in 1:42) jtk_input[[paste0('T',site-1)]] <- sapply(jtk_input$CycID,function(m)means$mean[means$Metric==m&means$Site==site])
save_table(jtk_input,'jtk_input_42point_means.csv')
jtk <- meta2d(infile='index_series.csv',inDF=jtk_input,filestyle='csv',timepoints=0:41,
  minper=7,maxper=7,cycMethod='JTK',outputFile=FALSE,outIntegration='noIntegration',releaseNote=FALSE)
save_table(jtk$JTK,'jtk_sample_index_exploratory_tests.csv')

# Original mode uses reference LOESS spans. Refined mode uses a cubic smoothing
# spline with fixed effective df=18 across 42 points, retaining more local peaks
# while providing smooth joins. df is a display choice, never fitted to test p-values.
# Subject-level bootstrap keeps each individual's trajectory together.
# This interval describes uncertainty in the pooled smooth, not individual prediction.
smooths <- list()
B <- 1000L
for(m in c('Shannon','BacterialLoad')){
  d<-filter(dat,Metric==m); span<-if(m=='Shannon')0.3 else 0.2
  grid<-data.frame(Site=seq(1,42,length.out=1200))
  fit_curve<-function(dd){
    if(refined){
      mm<-dd %>% group_by(Site) %>% summarise(Value=mean(Value),n=n(),.groups='drop')
      f<-smooth.spline(mm$Site,mm$Value,w=mm$n,df=18)
      as.numeric(predict(f,grid$Site)$y)
    } else {
      f<-suppressWarnings(loess(Value~Site,dd,span=span,control=loess.control(surface='direct')))
      as.numeric(predict(f,grid))
    }
  }
  pred<-fit_curve(d)
  ids<-unique(d$index)
  boot<-replicate(B,{
    chosen<-sample(ids,length(ids),replace=TRUE)
    dd<-bind_rows(lapply(chosen,function(id)d[d$index==id,]))
    fit_curve(dd)
  })
  stopifnot(all(is.finite(boot)))
  smooths[[m]]<-data.frame(Metric=m,grid,fit=pred,
    lower=apply(boot,1,quantile,probs=.025),upper=apply(boot,1,quantile,probs=.975))
}
sm<-bind_rows(smooths)
save_table(sm,if(refined)'spline_subject_bootstrap_95CI.csv' else 'loess_subject_bootstrap_95CI.csv')
p_format<-function(p)if(p<.001)sprintf('%.2e',p)else sprintf('%.3f',p)
shade<-data.frame(xmin=seq(7,42,7)-.5,xmax=pmin(seq(7,42,7)+1.5,42.5))
make_plot<-function(m,tag,jtk_only=FALSE){
  d<-filter(dat,Metric==m); s<-filter(sm,Metric==m)
  c<-filter(cos,Analysis==m); a<-filter(adf,Metric==m)
  ylim<-range(c(d$Value,s$lower,s$upper)); delta<-diff(ylim)
  top<-ylim[2]+.14*delta
  adf_label<-paste0('ADF (index) p ',a$P_bound,' ',if(a$P_bound=='=')p_format(a$P)else format(a$P,nsmall=2))
  main_label<-paste0('Cosinor (24 h) p = ',p_format(c$P),'    ',adf_label)
  if(jtk_only){
    jr<-jtk$JTK[jtk$JTK$CycID==m,,drop=FALSE]
    main_label<-paste0('JTK (index) p = ',p_format(jr$ADJ.P),'    ',adf_label)
  }
  ggplot(d,aes(Site,Value))+
    geom_rect(data=shade,aes(xmin=xmin,xmax=xmax,ymin=-Inf,ymax=Inf),inherit.aes=FALSE,fill='grey70',alpha=.30)+
    geom_ribbon(data=s,aes(x=Site,ymin=lower,ymax=upper),inherit.aes=FALSE,fill='grey60',alpha=.45)+
    geom_point(aes(colour=Time),size=1.65,alpha=.60)+
    geom_line(data=s,aes(Site,fit),inherit.aes=FALSE,colour='darkgoldenrod1',linewidth=1.55)+
    annotate('text',x=.65,y=top,label=main_label,hjust=0,vjust=1,size=3.35)+
    scale_colour_manual(values=palette)+
    scale_x_continuous(breaks=seq(0,42,7),minor_breaks=seq(0,42,1),limits=c(0,43),expand=c(0,0))+
    coord_cartesian(ylim=c(ylim[1]-.035*delta,top+.03*delta))+
    labs(title=if(m=='Shannon')'Shannon Index' else 'Bacterial Load',tag=tag,
      x='Sampling Point',y=if(m=='Shannon')'Shannon' else 'log10(Copy)')+
    theme_bw(base_size=12,base_family='sans')+
    theme(legend.position='none',plot.title=element_text(face='bold',hjust=.5,size=13),
      panel.grid.major=element_line(colour='#E6E6E6',linewidth=.35),
      panel.grid.minor=element_line(colour='#F2F2F2',linewidth=.25),
      panel.border=element_rect(colour='#888888',linewidth=.65),
      axis.text=element_text(colour='#333333'),axis.title=element_text(size=12),
      plot.tag=element_text(face='bold',size=23),plot.tag.position=c(.01,.99),
      plot.margin=margin(9,12,8,12))
}
save_plot<-function(p,name,width,height){
  for(ext in c('png','pdf','svg'))ggsave(file.path(out,'figures',paste0(name,'.',ext)),
    p,device=if(ext=='svg')grDevices::svg else ext,
    width=width,height=height,dpi=400,bg='white',limitsize=FALSE)
}
# Calculate both metrics above to retain the original bootstrap RNG sequence.
# Export only the requested manuscript panel.
p <- make_plot('BacterialLoad', 'e')
save_plot(p, 'panel_1e', 7, 3.8)
write.csv(subset(dat, Metric == 'BacterialLoad'), file.path(out, 'panel_1e_values.csv'), row.names=FALSE)
write.csv(subset(sm, Metric == 'BacterialLoad'), file.path(out, 'panel_1e_fitted_trend.csv'), row.names=FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, 'sessionInfo.txt'))

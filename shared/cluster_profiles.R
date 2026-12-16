suppressPackageStartupMessages({library(cluster);library(jsonlite);library(vegan)})
set.seed(20260920)
base <- 'Metagenomic'
out <- file.path(base,'seven_timepoint_trajectory_clusters')
dir.create(file.path(out,'tables'),recursive=TRUE,showWarnings=FALSE)
meta <- read.delim(file.path(base,'metatable.txt'),row.names=1,check.names=FALSE)
raw <- read.delim(file.path(base,'Species_table.txt'),row.names=1,check.names=FALSE)
meta <- meta[meta$Day %in% paste0('Day',1:6) & meta$Time %in% LETTERS[1:7],,drop=FALSE]
ids <- rownames(meta); a <- as.matrix(raw[,ids,drop=FALSE]); storage.mode(a)<-'double'
stopifnot(!anyDuplicated(ids),!anyDuplicated(rownames(a)),all(is.finite(a)),all(a>=0),all(colSums(a)>0))
stopifnot(all(table(meta$index,meta$Day,meta$Time)==1))
ra <- sweep(a,2,colSums(a),'/')*100
times<-LETTERS[1:7]; people<-sort(unique(meta$index))
mean_profile<-function(mask=rep(TRUE,nrow(meta))){
  ps<-unique(meta$index[mask]); mats<-lapply(ps,function(p)sapply(times,function(t)rowMeans(ra[,mask & meta$index==p & meta$Time==t,drop=FALSE])))
  Reduce('+',mats)/length(mats)
}
standardize<-function(x){ sdv<-apply(x,1,sd); list(z=t(scale(t(x[sdv>0,,drop=FALSE]))),excluded=rownames(x)[sdv==0]) }
means <- mean_profile(); colnames(means)<-times
zz<-standardize(means); z<-zz$z; stopifnot(nrow(z)==nrow(ra))
ds<-dist(z); hs<-hclust(ds,method='ward.D2')
species_k<-data.frame(k=2:8,silhouette=sapply(2:8,function(k)mean(silhouette(cutree(hs,k),ds)[,3])))
ks<-species_k$k[which.max(species_k$silhouette)]; cl<-cutree(hs,ks)
cent<-t(sapply(seq_len(ks),function(k)colMeans(z[cl==k,,drop=FALSE])))
ranked<-order(max.col(cent,ties.method='first')); mapping<-match(seq_len(ks),ranked); cl<-mapping[cl]
names(cl)<-rownames(z)
cent<-t(sapply(seq_len(ks),function(k)colMeans(z[cl==k,,drop=FALSE])))
leaf_order<-hs$order
row_order<-unlist(lapply(seq_len(ks),function(k)leaf_order[cl[leaf_order]==k]))
dt<-dist(t(z)); ht<-hclust(dt,method='ward.D2'); time_cl<-cutree(ht,3)
time_k<-data.frame(k=2:5,silhouette=sapply(2:5,function(k)mean(silhouette(cutree(ht,k),dt)[,3])))
expected<-c(1,1,2,2,2,3,3)
same_partition<-function(x)all(outer(x,x,'==')==outer(expected,expected,'=='))
partition_text<-function(x){paste(vapply(split(times,x),paste,collapse='',FUN.VALUE=''),collapse=' | ')}
sens<-list()
check<-function(label,x,metric='standardized Euclidean',link='ward.D2'){
  if(metric=='Bray-Curtis') {xx<-x;dd<-vegdist(t(x),method='bray')} else{ss<-standardize(x);xx<-ss$z;dd<-dist(t(xx))}
  hh<-hclust(dd,method=link); cc<-cutree(hh,3)
  data.frame(analysis=label,species_used=nrow(xx),metric=metric,linkage=link,partition_k3=partition_text(cc),matches_AB_CDE_FG=same_partition(cc))
}
sens[[1]]<-check('Primary: all participants, days 1-6',means)
for(p in people)sens[[length(sens)+1]]<-check(paste('Leave out participant',p),mean_profile(meta$index!=p))
for(d in paste0('Day',1:6))sens[[length(sens)+1]]<-check(paste('Leave out',d),mean_profile(meta$Day!=d))
for(p in people)sens[[length(sens)+1]]<-check(paste('Participant only',p),mean_profile(meta$index==p))
sens[[length(sens)+1]]<-check('Sensitivity: log1p(percent) profile',log1p(means))
sens[[length(sens)+1]]<-check('Sensitivity: abundance-weighted profile',means,'Bray-Curtis','average')
sensitivity<-do.call(rbind,sens)
tab<-data.frame(Species=rownames(z),Cluster=paste0('C',cl),Mean_relative_abundance_percent=rowMeans(means),Prevalence_fraction=rowMeans(ra>0),Peak_time=times[max.col(z,ties.method='first')],means,z,check.names=FALSE)
names(tab)[6:12]<-paste0(times,'_mean_percent');names(tab)[13:19]<-paste0(times,'_Z')
tab<-tab[row_order,]
write.csv(tab,file.path(out,'tables','all_species_clusters_and_profiles.csv'),row.names=FALSE)
write.csv(species_k,file.path(out,'tables','species_cluster_number_selection.csv'),row.names=FALSE)
write.csv(time_k,file.path(out,'tables','timepoint_cluster_number_selection.csv'),row.names=FALSE)
write.csv(sensitivity,file.path(out,'tables','timepoint_grouping_sensitivity.csv'),row.names=FALSE)
write.csv(data.frame(Time=times,Cluster_k3=time_cl,Period=c('Night','Night','Day','Day','Day','Presleep','Presleep')),file.path(out,'tables','timepoint_clusters.csv'),row.names=FALSE)
write.csv(data.frame(Sample=ids,meta,check.names=FALSE),file.path(out,'tables','included_samples.csv'),row.names=FALSE)
write.csv(as.data.frame(as.matrix(dt)),file.path(out,'tables','timepoint_distance_matrix.csv'))
summary<-data.frame(Cluster=paste0('C',seq_len(ks)),Species_count=as.vector(table(cl)),Peak_time=times[max.col(cent,ties.method='first')],cent)
write.csv(summary,file.path(out,'tables','cluster_mean_trajectories.csv'),row.names=FALSE)
checksums<-tools::md5sum(file.path(base,c('Species_table.txt','metatable.txt','Tax_table.txt')))
write.csv(data.frame(File=names(checksums),MD5=unname(checksums)),file.path(out,'tables','input_checksums.csv'),row.names=FALSE)
payload<-list(samples=ncol(ra),participants=people,days=6,species=nrow(z),times=times,k_species=ks,
  z=z,means=means,species_names=rownames(z),clusters=unname(cl),centroids=cent,row_order=row_order-1,
  time_merge=ht$merge,time_heights=ht$height,time_partition=unname(time_cl),species_merge=hs$merge,species_heights=hs$height,
  species_k=species_k,time_k=time_k,sensitivity=sensitivity,cluster_summary=summary,
  included_samples=ids,source_total_range=range(colSums(a)),excluded_constant_species=zz$excluded)
write_json(payload,file.path(out,'analysis.json'),pretty=TRUE,auto_unbox=TRUE,digits=12)
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
print(summary);print(time_k);print(sensitivity)

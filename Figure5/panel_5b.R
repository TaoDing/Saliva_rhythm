# Panel 5b: Hst5 gel densitometry
# Run from the package root: python3 run_panel.py --run 5b
# Source provenance and input mappings: manifest.json.

# Coomassie image densitometry and plotting, performed in R.
# The author supplied lane labels in the annotated reference image.
# This is single-image, uncalibrated semiquantification, not concentration measurement.
suppressPackageStartupMessages({library(png);library(ggplot2);library(jsonlite)})
arg <- grep('^--file=', commandArgs(FALSE), value=TRUE)
out <- if(length(arg)) dirname(normalizePath(gsub('~+~',' ',sub('^--file=','',arg[1]),fixed=TRUE))) else getwd()
src <- dirname(out)
dir.create(file.path(out,'output','pdf'),recursive=TRUE,showWarnings=FALSE)
labels <- c('Ctrl','<1','5','10','20','30','40','60')
settings <- list(
 WT=list(file='pg.png',centers=c(31,82,133,186,239,292,345,400),half=17,offset=25,ycenter=16),
 delta_porU=list(file='delta_pg.png',centers=c(19,66,111,157,202,248,293,337),half=13,offset=20,ycenter=15))
images <- lapply(settings,function(s){
 a<-readPNG(file.path(src,s$file))
 # Files are grayscale stored in RGB(A); alpha is not used as a signal channel.
 stopifnot(max(abs(a[,,1]-a[,,2]))<1/255+1e-9,max(abs(a[,,1]-a[,,3]))<1/255+1e-9)
 (a[,,1]+a[,,2]+a[,,3])/3
})

measure <- function(group,height=11,shift=0) {
 s<-settings[[group]];im<-images[[group]];h<-nrow(im);w<-ncol(im)
 ys<-(s$ycenter+shift-(height-1)/2):(s$ycenter+shift+(height-1)/2)
 stopifnot(all(ys>=1 & ys<=h))
 result<-lapply(seq_along(s$centers),function(i){
  cx<-s$centers[i];xs<-(cx-s$half):(cx+s$half)
  left<-unique(pmax(1,cx-s$offset+(-1:1)))
  right<-unique(pmin(w,cx+s$offset+(-1:1)))
  stopifnot(max(left)<min(xs),min(right)>max(xs))
  # Local flanks at the same vertical migration coordinate, with horizontal interpolation.
  lp<-rowMeans(im[,left,drop=FALSE]);rp<-rowMeans(im[,right,drop=FALSE])
  weight<-(xs-mean(left))/(mean(right)-mean(left))
  bg<-outer(lp,1-weight)+outer(rp,weight)
  corrected<-bg[ys,,drop=FALSE]-im[ys,xs,drop=FALSE]
  data.frame(group=group,lane=i,time_label=labels[i],
   time_min=if(i<=2) NA_real_ else as.numeric(labels[i]),
   plot_min=c(NA,.5,5,10,20,30,40,60)[i],
   x_min=min(xs),x_max=max(xs),y_min=min(ys),y_max=max(ys),
   bg_left_min=min(left),bg_left_max=max(left),bg_right_min=min(right),bg_right_max=max(right),
   roi_area=length(xs)*length(ys),mean_gray=mean(im[ys,xs]),mean_bg=mean(bg[ys,]),
   net_integrated_density=sum(corrected),below_background=sum(corrected)<0,
   source_file=s$file,biological_replicates_available=1L)
 })
 z<-do.call(rbind,result)
 stopifnot(z$net_integrated_density[1]>0)
 # No clipping to 0/100 and no monotonization. Preserve observed fluctuations.
 z$relative_band_intensity_pct<-100*z$net_integrated_density/z$net_integrated_density[1]
 z
}
dat<-do.call(rbind,lapply(names(settings),measure))
rownames(dat)<-NULL
saveRDS(dat,file.path(out,'Hst5_densitometry.rds'))
write_json(dat,file.path(out,'Hst5_densitometry.json'),pretty=TRUE,digits=8,na='null')

# Sensitivity to geometry is not a confidence interval or an experimental replicate.
sens<-do.call(rbind,lapply(c(9,11,13),function(height)do.call(rbind,lapply(c(-1,0,1),function(shift){
 z<-do.call(rbind,lapply(names(settings),measure,height=height,shift=shift))
 z$roi_height<-height;z$roi_shift<-shift;z
}))))
saveRDS(sens,file.path(out,'ROI_sensitivity.rds'))
write_json(sens,file.path(out,'ROI_sensitivity.json'),pretty=TRUE,digits=8,na='null')

cols<-c(WT='#2874C5',delta_porU='#D79B00')
legend_labs<-expression(WT,Delta*italic(porU))
p<-ggplot(subset(dat,lane>1),aes(plot_min,relative_band_intensity_pct,color=group,shape=group))+
 geom_hline(yintercept=100,color='#B3BAC1',linetype='dashed',linewidth=.35)+
 geom_line(linewidth=.8)+geom_point(size=2.5,stroke=.65)+
 scale_color_manual(values=cols,breaks=names(cols),labels=legend_labs)+
 scale_shape_manual(values=c(WT=16,delta_porU=17),breaks=names(cols),labels=legend_labs)+
 scale_x_continuous(breaks=c(.5,5,10,20,30,40,60),labels=labels[-1],expand=expansion(mult=c(.03,.025)))+
 scale_y_continuous(breaks=seq(0,160,25),limits=c(min(0,floor(min(dat$relative_band_intensity_pct)/10)*10),max(125,ceiling(max(dat$relative_band_intensity_pct)/25)*25)),expand=expansion(mult=c(0,.035)))+
 labs(x='Incubation time (min)',y='Relative Hst5 band intensity\n(% of Ctrl)',color=NULL,shape=NULL,
      title='Hst5 degradation',caption='Single gel image per strain; Ctrl = 100%.')+
 theme_classic(base_size=11,base_family='Arial')+
 theme(plot.title=element_text(size=12,face='bold',hjust=.5),
  axis.text=element_text(color='#263746'),axis.title=element_text(color='#263746'),
  axis.line=element_line(linewidth=.5),axis.ticks=element_line(linewidth=.45),
  legend.position='top',legend.direction='horizontal',legend.text=element_text(size=10),
  legend.key.width=grid::unit(1.2,'lines'),legend.margin=margin(0,0,0,0),
  plot.caption=element_text(size=8,color='#657381',hjust=0),plot.margin=margin(9,12,7,8))
ggsave(file.path(out,'output/pdf/WT_delta_porU_Hst5_degradation.pdf'),p,device=cairo_pdf,width=5.3,height=4)
ggsave(file.path(out,'WT_delta_porU_Hst5_degradation.png'),p,width=5.3,height=4,dpi=450,bg='white')

draw_rois<-function() {
 par(mfrow=c(2,1),mar=c(1.5,2.5,3.8,1),family='sans')
 for(g in names(settings)){
  im<-images[[g]];z<-subset(dat,group==g);h<-nrow(im);w<-ncol(im)
  plot(0,0,type='n',xlim=c(.5,w+.5),ylim=c(h+4,-8),axes=FALSE,xlab='',ylab='',xaxs='i',yaxs='i')
  rasterImage(as.raster(im),.5,h+.5,w+.5,.5,interpolate=FALSE)
  for(i in 1:8){
   d<-z[i,];rect(d$x_min-.5,d$y_min-.5,d$x_max+.5,d$y_max+.5,border='#00A06D',lwd=1.4)
   for(side in c('left','right'))rect(d[[paste0('bg_',side,'_min')]]-.5,d$y_min-.5,d[[paste0('bg_',side,'_max')]]+.5,d$y_max+.5,border='#0075C9',lwd=1)
   text(settings[[g]]$centers[i],-3,labels[i],cex=.8,col='#263746')
  }
  title(main=if(g=='WT') 'WT: pg.png' else 'Delta porU: delta_pg.png',line=1.5,cex.main=1)
 }
 mtext('Green: Hst5 migration window. Blue: local background flanks. Lower-migrating smear excluded.',outer=TRUE,line=-1,cex=.75)
}
cairo_pdf(file.path(out,'output/pdf/Densitometry_ROI_audit.pdf'),width=10,height=5.8)
draw_rois()
# Additional page: all vertical profiles and selected integration windows.
par(mfrow=c(2,8),mar=c(3,2.3,2,0.5),oma=c(2,1,2,1))
for(g in names(settings))for(i in 1:8){
 s<-settings[[g]];im<-images[[g]];d<-subset(dat,group==g & lane==i);xs<-d$x_min:d$x_max
 l<-rowMeans(im[,d$bg_left_min:d$bg_left_max,drop=FALSE]);rr<-rowMeans(im[,d$bg_right_min:d$bg_right_max,drop=FALSE])
 wgt<-(xs-mean(d$bg_left_min:d$bg_left_max))/(mean(d$bg_right_min:d$bg_right_max)-mean(d$bg_left_min:d$bg_left_max))
 prof<-rowMeans(outer(l,1-wgt)+outer(rr,wgt)-im[,xs,drop=FALSE])
 plot(seq_along(prof),prof,type='n',main=paste(if(g=='WT') 'WT' else 'Mut',labels[i]),xlab='Image row',ylab='',cex.main=.8)
 rect(d$y_min-.5,par('usr')[3],d$y_max+.5,par('usr')[4],col='#00A06D25',border=NA)
 abline(h=0,col='gray70',lty=2);lines(prof,col=cols[g],lwd=1.2)
}
mtext('Background-corrected lane profiles; shaded area is the intact-Hst5 migration window',outer=TRUE,line=.4,cex=.85)
dev.off()
png(file.path(out,'ROI_audit.png'),width=1800,height=900,res=160);draw_rois();dev.off()
writeLines(capture.output(sessionInfo()),file.path(out,'R_sessionInfo.txt'))
table_lines<-c('| Time (min) | WT (% Ctrl) | Delta porU (% Ctrl) |','|---|---:|---:|',sapply(1:8,function(i)sprintf('| %s | %.1f | %.1f |',labels[i],dat$relative_band_intensity_pct[dat$group=='WT'][i],dat$relative_band_intensity_pct[dat$group=='delta_porU'][i])))
sensitivity_note <- paste(sapply(names(settings), function(g) {
 rr <- range(subset(sens, group==g & time_label=='60')$relative_band_intensity_pct)
 sprintf('%s: ROI sensitivity at 60 min ranges from %.1f to %.1f%% of Ctrl.', g, rr[1], rr[2])
}), collapse='; ')
note <- c('# Hst5 gel-band semiquantification', '',
 '## Input and lane order',
 'Measurements use grayscale pixels from pg.png and delta_pg.png. Lane order: Ctrl, <1, 5, 10, 20, 30, 40 and 60 min. One image is available per strain.',
 '## Method and limitations',
 'Equal-area rectangular ROIs within each strain use the migration window of the Ctrl/early main band. WT uses rows 11-21; the mutant uses rows 10-20. Diffuse lower signal is not identified as intact Hst5.',
 'Background is interpolated horizontally between adjacent left and right strips at the same height. Net integrated signal is sum(background minus observed gray), normalized to the strain-specific Ctrl and multiplied by 100.',
 'Values above 100% are retained. No monotonic constraint or smoothing is applied. Ctrl is a normalization reference, not an assumed zero-minute measurement. The <1 min lane is placed at 0.5 min for display only.',
 'Low-resolution cropped images support uncalibrated semiquantification. Acquisition/staining linearity and equal loading have not been verified. Whole-gel TIFF files were not substituted without lane registration.',
 'ROI heights of 9, 11 and 13 pixels and vertical shifts of -1, 0 and +1 pixels assess geometry sensitivity. They are not independent replicates or confidence intervals.',
 sensitivity_note,
 'No significance test, precise half-life, absolute peptide concentration or direct PorU cleavage conclusion follows from these single images.',
 '', '## Relative band intensities', table_lines)
writeLines(note, file.path(out, 'RESULTS.md'), useBytes=TRUE)
print(dat[,c('group','time_label','net_integrated_density','relative_band_intensity_pct')],row.names=FALSE)

# Panel 5d: WT and delta_porU proteolysis
# Run from the package root: python3 run_panel.py --run 5d
# Source provenance and input mappings: manifest.json.

# Redraw Figure 5 c-g from local source data; originals are never modified.
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(readxl)})
arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)
out <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", arg[1]), fixed=TRUE)))
root <- normalizePath(file.path(out, "../.."))
pdfdir <- file.path(out, "output/pdf")
dir.create(pdfdir, recursive=TRUE, showWarnings=FALSE)
cols <- c(PBS="#2874C5", Histatin5="#EABF00")
theme_set(theme_classic(base_size=11, base_family="Arial") + theme(
  axis.text=element_text(color="black"), axis.line=element_line(linewidth=.55),
  axis.ticks=element_line(linewidth=.5), axis.title=element_text(size=11),
  plot.title=element_text(size=12,face="bold",hjust=.5),
  plot.subtitle=element_text(size=10,hjust=.5),
  legend.position="top", legend.title=element_blank(),
  plot.tag=element_text(face="bold",size=18),
  plot.margin=margin(10,12,10,10)))
sig <- function(p) ifelse(p<=.0001,"****",ifelse(p<=.001,"***",ifelse(p<=.01,"**",ifelse(p<=.05,"*","ns"))))
tests <- list()
test <- function(d, id) {
  tt <- t.test(value~treatment, data=d, var.equal=FALSE)
  tests[[id]] <<- data.frame(comparison=id, p=tt$p.value, label=sig(tt$p.value), method="Two-sided unpaired Welch t-test; unadjusted")
  sig(tt$p.value)
}
summ <- function(d, mult=1) {
  do.call(rbind,lapply(split(d,d$x),function(z) data.frame(x=z$x[1], treatment=z$treatment[1],
    mean=mean(z$value),sd=sd(z$value),n=nrow(z),low=mean(z$value)-mult*sd(z$value),high=mean(z$value)+mult*sd(z$value))))
}
bracket <- function(p,x1,x2,y,label,step) p +
  annotate("segment",x=x1,xend=x2,y=y,yend=y,linewidth=.5) +
  annotate("segment",x=c(x1,x2),xend=c(x1,x2),y=y,yend=y-step,linewidth=.5) +
  annotate("text",x=(x1+x2)/2,y=y+step*.7,label=label,vjust=0,size=4,family="Arial")

# Enzyme: numeric vectors reproduced from plot_WT.R and plot_delta.R.
# Source scripts divide RFU by absorbance used as protein concentration.
enzyme <- data.frame(group=rep(c("g+","g-","d+","d-"),each=5),
  RFU=c(236554,246757,248046,247860,251505,318470,335778,330674,329380,340625,
        174855,178991,174557,172347,174844,162444,174432,168904,172706,172281))
enzyme$normalizer <- unname(c("g+"=1.086,"g-"=1.044,"d+"=1.023,"d-"=.962)[enzyme$group])
enzyme$value <- enzyme$RFU/enzyme$normalizer
enzyme$treatment <- ifelse(grepl("+",enzyme$group,fixed=TRUE),"Histatin5","PBS")
enzyme$x <- ifelse(enzyme$treatment=="PBS",1,2)
enzyme_plot <- function(prefix,tag,subtitle,top,by) {
  d<-enzyme[startsWith(enzyme$group,prefix),]; s<-summ(d)
  p<-ggplot(d,aes(x,value)) +
    geom_col(data=s,aes(x=x,y=mean,fill=treatment),inherit.aes=FALSE,width=.68,color="black",linewidth=.55) +
    geom_errorbar(data=s,aes(x=x,y=mean,ymin=low,ymax=high),inherit.aes=FALSE,width=.18,linewidth=.6) +
    geom_point(position=position_jitter(width=.07,height=0,seed=12),size=1.9) +
    scale_fill_manual(values=cols,guide="none") +
    scale_x_continuous(breaks=1:2,labels=c("PBS","Histatin5"),limits=c(.4,2.6)) +
    scale_y_continuous(limits=c(0,top),breaks=seq(0,top,by),labels=scales::label_number(big.mark=","),expand=expansion(mult=c(0,0))) +
    labs(x=NULL,y="Proteolytic activity (RFU / mg)",title=expression(italic(P.~gingivalis)),subtitle=subtitle,tag=tag)
  bracket(p,1,2,top*.89,test(d,paste0(tag,"_enzyme")),top*.012)
}
pd<-enzyme_plot("g","d","ATCC 33277",4e5,1e5)
pe<-enzyme_plot("d","e","ΔporU::ErmF-AM",2.3e5,5e4)

# The two original enzyme charts form one current manuscript panel.
pd <- pd + labs(tag='d')
pe <- pe + labs(tag=NULL)
p <- (pd + pe) + plot_layout(ncol=2)
ggsave(file.path(pdfdir, 'panel_5d.pdf'), p, device=cairo_pdf,
       width=7.4, height=4.25, bg='white')
write.csv(enzyme, file.path(out, 'panel_5d_values.csv'), row.names=FALSE)
result <- list(values=enzyme, tests=do.call(rbind, tests), error_bars='SD')
saveRDS(result, file.path(out, 'panel_5d_data_and_statistics.rds'))
jsonlite::write_json(result, file.path(out, 'panel_5d_data_and_statistics.json'), pretty=TRUE, digits=12)
capture.output(sessionInfo(), file=file.path(out, 'sessionInfo.txt'))

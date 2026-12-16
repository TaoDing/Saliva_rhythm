# Panel 4g: IL1B and TNFA qPCR
# Run from the package root: python3 run_panel.py --run 4g
# Source provenance and input mappings: manifest.json.

# Publication-style reproduction of supplied Fc results, not a new Ct analysis.
library(ggplot2)
library(patchwork)
d <- read.csv('qPCR/Fc_pg_delta.csv',fileEncoding='GB18030',check.names=FALSE)
d <- d[d$Group %in% c('G-','G+'),]
stopifnot(nrow(d)==12,all(is.finite(d$Fc)),all(d$Fc>0))
d$Group <- factor(d$Group,levels=c('G-','G+'))
out <- 'qPCR/replot/output'
dir.create(file.path(out,'pdf'),recursive=TRUE,showWarnings=FALSE)
results <- list()
panel <- function(g,title,upper,breaks) {
 z <- d[d$Gene==g,]
 stopifnot(all(table(z$Group)==3))
 s <- do.call(rbind,lapply(split(z,z$Group),function(x)
   data.frame(Group=x$Group[1],mean=mean(x$Fc),sd=sd(x$Fc))))
 test <- t.test(Fc~Group,data=z,var.equal=FALSE)
 results[[g]] <<- list(summary=s,test=test)
 stars <- if(test$p.value<.0001) '****' else if(test$p.value<.001) '***' else if(test$p.value<.01) '**' else if(test$p.value<.05) '*' else 'ns'
 ggplot(s,aes(Group,mean,fill=Group))+
  geom_col(width=.64,colour='black',linewidth=.5)+
  geom_errorbar(aes(ymin=mean-sd,ymax=mean+sd),width=.16,linewidth=.55)+
  geom_point(data=z,aes(Group,Fc),inherit.aes=FALSE,size=2,
   position=position_jitter(width=.065,height=0,seed=24))+
  annotate('segment',x=1,xend=2,y=upper*.88,yend=upper*.88,linewidth=.5)+
  annotate('segment',x=c(1,2),xend=c(1,2),y=upper*.88,yend=upper*.86,linewidth=.5)+
  annotate('text',x=1.5,y=upper*.94,label=stars,size=4)+
  scale_fill_manual(values=c('G-'='#2874C5','G+'='#EABF00'))+
  scale_x_discrete(labels=c('G-'='PBS','G+'='Histatin5'))+
  scale_y_continuous(limits=c(0,upper),breaks=breaks,expand=expansion(mult=c(0,0)))+
  labs(title=title,x=NULL,y='Relative mRNA expression (fold change)')+
  theme_classic(base_size=10,base_family='Helvetica')+
  theme(legend.position='none',plot.title=element_text(hjust=.5,size=12,face='bold'),
    axis.text=element_text(size=9,colour='black'),axis.line=element_line(linewidth=.55),
    plot.margin=margin(8,12,8,8))
}
p <- panel('IL1',expression(bold('IL-1')*bold(beta)),80,seq(0,80,20))+
 panel('TNFα',expression(bold('TNF-')*bold(alpha)),130,seq(0,120,30))+
 plot_annotation(caption='Mean ± SD; n = 3 records/group. Two-sided Welch t-test on supplied fold changes.',
  theme=theme(plot.caption=element_text(size=7,hjust=0)))
ggsave(file.path(out,'pdf','Pg_IL1_TNFa_combined.pdf'),p,device=pdf,width=6.4,height=3.6,useDingbats=FALSE)
ggsave(file.path(out,'Pg_IL1_TNFa_combined.png'),p,width=6.4,height=3.6,dpi=300,bg='white')
capture.output(results,file=file.path(out,'statistics.txt'))
d$Fc_from_ddCt <- 2^(-d$ddCt)
write.csv(d,file.path(out,'plotted_values_and_check.csv'),row.names=FALSE)
print(results)

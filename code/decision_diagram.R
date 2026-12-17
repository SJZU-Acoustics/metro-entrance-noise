# Figure 1. The flow of data and the separate uses of the shortlist.
nodes <- tribble(~x,~y,~w,~h,~name,~detail,~kind,
  23,104,45,20,'Sound level','By entrance and hour\nFig. 2','input',
  23,78,45,20,'Activity','By entrance and hour\n50 m radius','input',
  86,91,59,32,'Score each entrance','Weight hourly energy by activity\nand sum over the period.\nCompare alternative rules.','calc',
  152,91,50,32,'Rank and select','Take the top k entrances\nunder each rule.','calc',
  86,54,59,23,'RQ1   Compare lists','Overlap and index capture\nTable 2 and Figs. 3–4','result',
  152,54,50,23,'RQ3   Reselect','Perturb inputs or omit\ndates and sites. Fig. 7','result',
  23,41,45,20,'Sound events','Primary source label\nfor each hour','input',
  152,27,50,22,'RQ2   Profile sources','Sources at selected sites\nTable 3 and Figs. 5–6','result',
  23,11,45,19,'Local context','Eight indicators\nper entrance','input',
  86,11,59,19,'Supporting analyses','Matching and models\nTables S8–S11','support')
links <- tribble(~x,~y,~xend,~yend,
  45.5,104,56,98, 45.5,78,56,84, 115.5,91,126.5,91,
  142,75,108,66, 162,75,162,66, 45.5,11,56,11)
g <- ggplot() +
  geom_rect(data=nodes,aes(xmin=x-w/2,xmax=x+w/2,ymin=y-h/2,ymax=y+h/2,fill=kind),
            colour='#345267',linewidth=.28) +
  scale_fill_manual(values=c(input='white',calc='#EDF3F7',result='#D9ECF6',support='#F2F2F2')) +
  geom_text(data=nodes,aes(x,y+h/2-4.4,label=name),family='Helvetica',fontface='bold',size=10/.pt,colour='#173D57') +
  geom_text(data=nodes,aes(x,y-2.9,label=detail),family='Helvetica',size=9.5/.pt,lineheight=1.03) +
  geom_segment(data=links,aes(x,y,xend=xend,yend=yend),arrow=grid::arrow(length=unit(1.7,'mm'),type='closed'),linewidth=.36) +
  geom_path(data=tibble(x=c(177,182,182,177.6),y=c(91,91,27,27)),aes(x,y),arrow=grid::arrow(length=unit(1.7,'mm'),type='closed'),linewidth=.36) +
  geom_path(data=tibble(x=c(45.5,51,51,126.5),y=c(41,41,31,31)),aes(x,y),arrow=grid::arrow(length=unit(1.7,'mm'),type='closed'),linewidth=.36) +
  geom_segment(aes(x=74,y=31,xend=74,yend=21),arrow=grid::arrow(length=unit(1.7,'mm'),type='closed'),linewidth=.36) +
  annotate('point',x=74,y=31,size=1.1) +
  coord_cartesian(xlim=c(0,183),ylim=c(0,115),expand=FALSE)+theme_void()+
  theme(legend.position='none',plot.background=element_rect(fill='white',colour=NA))
ggsave(file.path(fig,'framework.png'),g,width=178,height=112,units='mm',dpi=600,bg='white')

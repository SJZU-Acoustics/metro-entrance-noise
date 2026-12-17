writeLines(c(
 '\\begin{tabular}{@{}p{.18\\linewidth}p{.30\\linewidth}p{.29\\linewidth}p{.14\\linewidth}@{}}',
 '\\toprule',
 'Input & Source and resolution & Spatial support and use & Question \\\\',
 '\\midrule',
 'Sound level & Outdoor recorder. One level per labelled hour & One point per entrance. Period levels and relative energy & RQ1--RQ3 \\\\[4pt]',
 'Activity & Baidu Huiyan. Relative presence by hour & Within 50 m (also 20 m). Weights for energy & RQ1, RQ3 \\\\[4pt]',
 'Sound events & Classifier. Ten-second clips scored by hour & Same recording point. Shares of hours by source group & RQ2 \\\\[4pt]',
 'Context & OpenStreetMap, Amap and Landsat 8. One set per entrance & Within 100--500 m. Eight indicators for matching and models & RQ2 (support) \\\\',
 '\\bottomrule','\\end{tabular}'),file.path(tab,'inputs.tex'))
checks <- function(name) {
 path <- file.path('intermediate/priority_checks',paste0(name,'.csv'))
 used <<- union(used,path)
 read_csv(path,show_col_types=FALSE)
}
obj <- checks('objectives')
ks <- c(5,10,20)
lines <- c('\\begin{tabular}{@{}lrrrrrr@{}}','\\toprule',
 ' & \\multicolumn{2}{c}{5 entrances} & \\multicolumn{2}{c}{10 entrances} & \\multicolumn{2}{c}{20 entrances} \\\\',
 '\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}',
 'Selection rule & Overlap & Capture (\\%) & Overlap & Capture (\\%) & Overlap & Capture (\\%) \\\\')
for(p in c('day','night')){
 lines <- c(lines,'\\midrule',paste0('\\multicolumn{7}{@{}l}{\\textit{',ifelse(p=='day','Daytime','Night'),' coupled score}} \\\\'))
 for(j in c(8,5,6,7,2,1,3,4)){
   rows <- filter(rules,definition=='primary',period==p,method==methods[j],budget %in% ks) %>% arrange(budget)
   key <- c('full_level',paste0(p,'_level'),'lden',paste0(p,'_activity'),'full','day',paste0(p,'_product'),p)[j]
   alt <- filter(obj,rule==key,k %in% ks) %>% arrange(k)
   stopifnot(all(alt[[paste0(p,'_shared')]]==rows$overlap),
             max(abs(alt[[paste0(p,'_pct')]]-100*rows$fraction_index))<1e-9)
   if(p=='day' && j==6) next
   lab <- sub('Period',ifelse(p=='day','Daytime','Night'),methodlabel[j])
   lines <- c(lines,paste0(paste(c(lab,c(rbind(rows$overlap,fmt(100*rows$fraction_index)))),collapse=' & '),' \\\\'))
 }
}
writeLines(c(lines,'\\bottomrule','\\end{tabular}'),file.path(tab,'selection.tex'))
si <- function(x,file,align=NULL) tex(x,file.path(tab,'si',paste0(file,'.tex')),align)
a <- checks('short_lists')
si(data.frame(Size=a$k,Level=a$level_n,Day=a$day_n,LevelPct=fmt(a$level_pct),DayPct=fmt(a$day_pct),Gap=fmt(a$gap)) %>%
 setNames(c('Shortlist size','Level overlap','Day overlap','Level (\\%)','Day (\\%)','Gap (pp)')),'short_lists')
labels <- c(lden='$L_{\\mathrm{den}}$',night_level='Night sound level',full_level='24 h sound level',day_level='Daytime sound level',
 night_product='Night uncoupled baseline',day_product='Daytime uncoupled baseline',full_product='24 h uncoupled baseline',
 night='Night coupled score',full='24 h coupled score',day='Daytime coupled score',night_activity='Night activity',day_activity='Daytime activity',full_activity='24 h activity')
x <- filter(obj,k %in% ks) %>% select(rule,k,lden_pct) %>% pivot_wider(names_from=k,values_from=lden_pct) %>% arrange(match(rule,names(labels)))
si(data.frame(Rule=unname(labels[x$rule]),lapply(x[-1],fmt)) %>% setNames(c('Selection rule','5 entrances','10 entrances','20 entrances')),'lden_objective')
m <- checks('matched') %>% filter(k==10)
si(data.frame(Profile=unname(c(template50='Typical',heat50='Matched',heat20='20 m',scaled50='Scaled')[m$profile]),
 Period=recode(m$period,day='Day',night='Night',full='24 h'),Base=m$typical_n,Match=m$same_n,
 Baseline=m$product_n,Loss=fmt(m$product_loss),Night=fmt(m$night_pct),Ratio=fmt(m$sd_alignment,3),Spread=fmt(m$sd_product,3)),
 'matched','llrrrrrrr')
w <- checks('profiles')
si(data.frame(Profile=c('Typical','15 April','15 May','15 July','15 August'),DayPct=fmt(w$day_pct,1),Day=w$day_retained,
 Night=w$night_retained,Pair=w$identical_through,FullGain=fmt(w$gain_over_full),DayGain=fmt(w$gain_over_day),
 Baseline=w$night_product_n,Loss=fmt(w$night_product_loss,3)) %>% setNames(c('Profile','Share','Day','Night','Same to','vs 24 h','vs day','Baseline','Loss')),'weekday')
v <- checks('alignment')
stopifnot(nrow(v)==198, !any(v$possible[v$rank>14]))
u <- filter(v,rank<=14)
si(data.frame(Period=str_to_title(u$period),Rank=u$rank,Site=str_replace(u$site,'_','\\\\_'),Threshold=fmt(u$threshold),
 WeekMin=fmt(u$observed_min),WeekMax=fmt(u$observed_max),Min=fmt(u$low),Max=fmt(u$high),Can=ifelse(u$possible,'Yes','No')) %>%
 setNames(c('Period','Rank','Site','Required','Profile min','Profile max','Min','Max','Pass')),'alignment','lrlrrrrrl')
del <- checks('delete_five')
stopifnot(nrow(del)==1000,all(del$remaining>=10))
z <- sapply(del[c('over_full','over_day')],quantile,probs=c(.025,.5,.975))
si(data.frame(Comparator=c('24 h coupled score','Daytime coupled score'),Lower=fmt(z[1,]),Median=fmt(z[2,]),Upper=fmt(z[3,])) %>%
 setNames(c('Comparator','2.5th percentile','Median','97.5th percentile')),'delete_five')

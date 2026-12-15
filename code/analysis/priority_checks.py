"""Recompute alternative objectives, alignment and date sensitivity from the workbook."""
from pathlib import Path
import numpy as np
import pandas as pd

base = Path('intermediate')
out = base/'priority_checks'
hours = {'day':np.arange(7,23), 'night':np.r_[23,0:7], 'full':np.arange(24)}
kvals = (5,10,20)
def read(name):
    return pd.read_csv(base/'clean'/f'{name}.csv')
def save(name, data):
    pd.DataFrame(data).to_csv(out/f'{name}.csv',index=False)
def rank(x):
    # The array is already in lexical entrance order.
    return np.argsort(-x,kind='stable')
def pct(weights, selected):
    return 100*weights[selected].sum()/weights.sum()
def shared(x,y):
    return len(set(x)&set(y))
def scores(a,e):
    result={}
    for p,h in hours.items():
        v,w=a[:,h],e[:,h]
        b=v.sum(1)*w.mean(1)
        j=(v*w).sum(1)
        np.testing.assert_allclose(j-b,((v-v.mean(1,keepdims=True))*(w-w.mean(1,keepdims=True))).sum(1),rtol=1e-9,atol=1e-5)
        result[p]=j
        result[p+'_product']=b
        result[p+'_activity']=v.sum(1)
        result[p+'_level']=w.mean(1)
    result['lden']=(e[:,7:19].sum(1)+10**.5*e[:,19:23].sum(1)+10*e[:,hours['night']].sum(1))/24
    return result

def objective(ids,s):
    results=[]
    for rule,v in s.items():
        for k in range(1,31):
            sel=rank(v)[:k]
            row=dict(rule=rule,k=k,sites=' '.join(ids[sel]))
            for name in ('day','night','lden','full'):
                optimum=rank(s[name])[:k]
                row[name+'_shared']=shared(sel,optimum)
                row[name+'_pct']=pct(s[name],sel)
                row[name+'_gap']=pct(s[name],optimum)-row[name+'_pct']
                assert row[name+'_gap']>=-1e-10
            results.append(row)
    save('objectives',results)
    ref=pd.read_csv(base/'analysis_42_priority_places/outcome/night_gain_by_size.csv')
    r=pd.DataFrame(results).set_index(['rule','k'])
    for rule,col in [('full','full_list_coverage'),('day','day_list_coverage'),('night','night_coverage')]:
        np.testing.assert_allclose(r.loc[rule].night_pct,ref[col],atol=1e-10)
    a=r.loc['night_level']; b=r.loc['day']
    t=pd.DataFrame(dict(k=a.index,level_n=a.night_shared,day_n=b.night_shared,level_pct=a.night_pct,
                         day_pct=b.night_pct,gap=a.night_pct-b.night_pct)).head(10)
    save('short_lists',t)
    eq=t[t.level_n.eq(t.day_n)].k.tolist()
    assert eq==[4,6,7,9,10]
    for k in eq:
        assert 'M_12' in a.sites[k].split() and 'M_12' not in b.sites[k].split()
    print('Equal counts',eq,'; 24 h vs day differ at', [k for k in range(1,31)
        if set(r.loc['full',k].sites.split())!=set(b.sites[k].split())])
    print('Objectives at ten',r.xs(10,level=1)[['night_shared','night_pct','lden_pct']].round(3))

def profiles(ids,a,e,s,wd):
    profiles={'typical':s}
    for name in wd.columns:
        v=a.copy()
        i=ids.searchsorted(wd.index.get_level_values(0).to_numpy())
        v[i,wd.index.get_level_values(1)]=wd[name].to_numpy()
        profiles[name]=scores(v,e)
    results=[]
    for name,u in profiles.items():
        same=[shared(rank(u['day'])[:k],rank(u['full'])[:k])==k for k in range(1,31)]
        row=dict(profile=name,day_pct=100*u['day'].sum()/u['full'].sum(),
                 rho=np.corrcoef(rank(rank(u['day'])),rank(rank(u['full'])))[0,1],
                 identical_through=next((i for i,v in enumerate(same) if not v),30),
                 same10=same[9])
        # The ascending and descending rank correlations coincide.
        for p in hours:
            i=rank(u[p])[:10]
            b=rank(u[p+'_product'])[:10]
            row[p+'_retained']=shared(i,rank(s[p])[:10])
            row[p+'_sites']=' '.join(ids[i])
            row[p+'_product_n']=shared(i,b)
            row[p+'_product_loss']=pct(u[p],i)-pct(u[p],b)
            row['gain_over_'+p]=pct(u['night'],rank(u['night'])[:10])-pct(u['night'],i)
        results.append(row)
    save('profiles',results)
    print(pd.DataFrame(results).filter(regex='profile|day_pct|rho|identical|same10|day_retained|night_retained|night_product|gain_over_day|gain_over_full').round(5).to_string(index=False))
    counts=pd.DataFrame({p:sum((np.isin(np.arange(len(ids)),rank(u[p])[:10]).astype(int)
             for name,u in profiles.items() if name!='typical')) for p in hours})
    save('frequency',counts.assign(station_key=ids))
    # Hold the two period products fixed. For the bounds reorder the challenger alone.
    # For the weekday scale recompute both alignments with each profile.
    rows=[]
    for p in ('day','night'):
        h=hours[p]
        j=s[p]; b=s[p+'_product']; t=rank(j)[9]
        v=np.sort(a[:,h],axis=1); w=np.sort(e[:,h],axis=1)
        hi=(v*w).sum(1); lo=(v*w[:,::-1]).sum(1)
        assert (lo<=j+1e-5).all() and (hi>=j-1e-5).all()
        alt=np.stack([u[p]/u[p+'_product'] for key,u in profiles.items() if key!='typical'])
        rel=100*((alt/alt[:,[t]])/((j/b)/(j[t]/b[t]))-1)
        for r,i in enumerate(rank(j)[10:],11):
            z=dict(period=p,rank=r,site=ids[i],tenth=ids[t],threshold=100*(j[t]/j[i]-1),
                low=100*(lo[i]/j[i]-1),high=100*(hi[i]/j[i]-1),
                observed_min=rel[:,i].min(),observed_max=rel[:,i].max(),possible=hi[i]>j[t])
            z.update(dict(zip(wd.columns,rel[:,i])))
            rows.append(z)
    save('alignment',rows)
    print(pd.DataFrame(rows).query('possible or rank==11').round(3).to_string(index=False))

def matched(ids,a,e,s):
    x=read('matched_activity').sort_values(['station_key','hour'])
    assert len(x)==1032 and x.date.nunique()==14 and x.start_minute.isna().sum()==8
    names=x.station_key.unique()
    q=ids.searchsorted(names)
    assert np.array_equal(ids[q],names) and (x.hour.to_numpy().reshape(-1,24)==np.arange(24)).all()
    print('Match minute median/max',x.start_minute.median(),x.start_minute.max())
    values=dict(template50=a[q],heat50=x.heat50.to_numpy().reshape(-1,24),heat20=x.heat20.to_numpy().reshape(-1,24),
                scaled50=(x.heat50/x.network_mean).to_numpy().reshape(-1,24))
    sc={name:scores(v,e[q]) for name,v in values.items()}
    result=[]
    for name,u in sc.items():
        for p in hours:
            for k in kvals:
                sel=rank(u[p])[:k]; prod=rank(u[p+'_product'])[:k]
                if k==10 and name=='template50':
                    assert set(q[sel])==set(rank(s[p])[:10])
                result.append(dict(profile=name,period=p,k=k,sites=' '.join(names[sel]),product_sites=' '.join(names[prod]),
                          same_n=shared(sel,rank(sc['heat50'][p])[:k]),typical_n=shared(sel,rank(sc['template50'][p])[:k]),
                          product_n=shared(sel,prod),product_loss=pct(u[p],sel)-pct(u[p],prod),
                          night_pct=pct(u['night'],sel),product_night_pct=pct(u['night'],prod),
                          night_n=shared(sel,rank(u['night'])[:k]),sd_alignment=np.log(u[p]/u[p+'_product']).std(ddof=0),
                          sd_product=np.log(u[p+'_product']).std(ddof=0)))
    save('matched',result)
    print(pd.DataFrame(result).query('k==10').drop(columns=['sites','product_sites']).round(4).to_string(index=False))

def deletions(ids,s,date,deleted):
    keys,d=np.unique(date,return_inverse=True)
    assert len(keys)==24
    mask=np.ones((len(deleted),24),bool)
    mask[np.arange(len(deleted))[:,None],deleted]=False
    kept=mask[:,d]
    weights=s['night']
    def select(z):
        order=rank(z)
        v=kept[:,order]
        return (v & (v.cumsum(axis=1)<=10))[:,np.argsort(order)]
    selected=[select(s[p]) for p in ('night','full','day')]
    assert all((sel.sum(1)==10).all() for sel in selected)
    cov=np.stack([(sel*weights).sum(1) for sel in selected])*100/(kept*weights).sum(1)
    gaps=cov[0]-cov[1:]
    assert gaps.min()>=-1e-10
    different=(selected[1]!=selected[2]).any(1)
    return pd.DataFrame(dict(remaining=kept.sum(1),over_full=gaps[0],over_day=gaps[1],different=different))

def main(internal=False):
    out.mkdir(exist_ok=True,parents=True)
    dates=read('recording_dates').sort_values('station_key')
    ids=dates.station_key.to_numpy()
    panel=read('station_hour_panel').set_index(['station_key','hour']).sort_index().loc[ids,:]
    assert panel.shape[0]==2616 and panel.laeq_hour_db_a.notna().all()
    e=10**(panel.laeq_hour_db_a.to_numpy().reshape(-1,24)/10)
    a=panel.pop_heat_50m.to_numpy().reshape(-1,24)
    wd=read('weekday_activity').set_index(['station_key','hour']).sort_index()
    np.testing.assert_allclose(wd.mean(1),panel.loc[wd.index,'pop_heat_50m'],rtol=1e-10)
    s=scores(a,e)
    objective(ids,s)
    profiles(ids,a,e,s,wd)
    matched(ids,a,e,s)
    rng=np.random.default_rng(20261215)
    delete=np.stack([rng.choice(24,5,replace=False) for _ in range(1000)])
    trial=deletions(ids,s,dates.start_date,delete)
    trial['dates']=[' '.join(np.unique(dates.start_date)[np.sort(d)]) for d in delete]
    save('delete_five',trial)
    print('Five-date deletions',trial.different.sum(),trial[['over_full','over_day']].quantile([.025,.975]))
    if internal:
        return ids,s,dates,trial,e,a

if __name__=='__main__':
    main()

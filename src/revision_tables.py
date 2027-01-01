"""Tables and plot data for the review experiments."""
from pathlib import Path
import numpy as np, pandas as pd
from analyze import ROOT,R as OLD,table,plot_data,sci
R=ROOT/'revision'/'results'; M=['scan','centered','prefix','gram','tiledgram','qr','tiledqr']
def err(v): return '0' if v==0 else sci(v)
def short(v): return '%.0f'%v if v>=100 else '%.1f'%v
t=pd.read_csv(R/'timing.csv'); g=t.groupby(['width','method'])['query']; med=g.median().unstack()*1e3; iqr=(g.quantile(.75)-g.quantile(.25)).unstack()*1e3
t['end']=t.boundary+t.build+t['query']; end=t.groupby(['width','method']).end.median().unstack()*1e3
table('timing',[(w or 'Mixed',*['$%s_{%s}$'%(short(med.loc[w,m]),short(iqr.loc[w,m])) for m in M],'%.1f'%(end.loc[w,['scan','centered']].min()/end.loc[w,'tiledqr'])) for w in [1,8,32,128,512,2048,8192,0]])
pq=(med.drop(0)*1e3/65536).reset_index(); plot_data('timing',pq)
ref=pd.read_csv(R/'reference.csv'); f=ref[ref.tag=='field']
table('reference',[(f'{k:,}',*[err(x[m].abs().max()) for m in ['scan','prefix','gram','tiledgram','qr','tiledqr']]) for k,x in f.groupby('k')])
p=ref[ref.tag!='field'].copy(); p['amplitude']=p.tag.astype(float); me=p.groupby('amplitude')[M].agg(lambda v:v.abs().median())
table('precision',[(sci(a),*[sci(me.loc[a,m]) for m in ['centered','qr','tiledqr','gram','tiledgram']],int(p[p.amplitude==a].neg_gram.sum()),int(p[p.amplitude==a].neg_tiledgram.sum())) for a in sorted(me.index,reverse=True)])
plot_data('precision',me[['qr','tiledqr','gram','tiledgram']].rename(columns={'qr':'qr_error','tiledqr':'tiled_error','gram':'gram_error','tiledgram':'tiledgram_error'}).reset_index())
s=pd.read_csv(R/'sensitivity_refits.csv'); rows=[]
label={'steps':lambda a:f'Steps over {a[0]} decades' if a[0] else 'Steps within a factor 2.3','variances':lambda a:f'Variances over {a[1]} decades','offset':lambda a:'Offset $10^{%d}$'%np.log10(a[2]),'joint':lambda a:'Six decades of both, offset $10^6$'}
for fam in ['steps','variances','offset','joint']:
    for a,x in s[s.family==fam].groupby(['step_decades','variance_decades','offset']): rows.append((label[fam](a),len(x),err(x.tiledqr.median()),err(x.tiledqr.max()),err(x.scan.max())))
table('sensitivity-refits',rows)
mem=pd.read_csv(R/'memory.csv').pivot(index='n',columns='method',values='peak_ws')/2**20; b=pd.read_csv(R/'breakeven_summary.csv').set_index(['n','k']); raw=pd.read_csv(R/'breakeven.csv'); build=raw[raw.kind=='build'].groupby(['n','method']).seconds.median().unstack()*1e3
def q(v): return f'{float("%.2g"%v):,.0f}'
table('breakeven',[(f'{n:,}','%.1f'%build.loc[n,'tiledqr'],*['%.0f'%mem.loc[n,m] if n in mem.index else '--' for m in ('scan','tiledqr','qr')],*[q(b.loc[(n,k),h]) for k in (1024,2048) for h in ('m1','m11')]) for n in build.index])
def select(d):
    d=d.copy(); d['model']=d.model.astype(str); d[['s','phase']]=d.series.str.rsplit('_',n=1,expand=True); tr=d[(d.phase=='train')&(d.model!='line')]; te=d[d.phase=='test'].set_index(['s','width','model'])
    best=tr.sort_values('sse').drop_duplicates(['s','width']).set_index(['s','width']).model.sort_index(); w0=best.index.get_level_values(1).min(); G=lambda s,w,k:te.loc[(s,w,k),'sse']
    return pd.DataFrame([[s,w,k,best[s,w0],te.loc[(s,w,k),'targets'],te.loc[(s,w,k),'placements'],G(s,w,k),G(s,w,best[s,w0]),G(s,w,'line')] for (s,w),k in best.items()],columns=['s','width','best','short','targets','placements','spline','shorttuned','line'])
n=select(pd.read_csv(R/'ngrip.csv')); n['r1']=np.sqrt(n.spline/n.shorttuned); n['r2']=np.sqrt(n.spline/n.line); n['rmse']=np.sqrt(n.spline/n.targets); u=n.set_index(['s','width'])
table('ngrip',[(w,*[c for k,d in (('NGRIP1-d18O','%.2f'),('NGRIP2-d18O','%.2f'),('NGRIP2-dust','%.3f')) for c in (d%u.loc[(k,w),'rmse'],'%.2f'%u.loc[(k,w),'r1'],'%.2f'%u.loc[(k,w),'r2'])]) for w in sorted(n.width.unique())])
print('ngrip test placements',n.placements.sum(),'all',pd.read_csv(R/'ngrip.csv').query("model=='line'").placements.sum(),'evaluations',pd.read_csv(R/'ngrip.csv').placements.sum())
A=select(pd.read_csv(R/'anomaly.csv')); W=select(pd.read_csv(R/'raw.csv')); h=pd.read_csv(R/'samehour.csv'); h['s']=h.series.str[:-5]; d=pd.read_csv(OLD/'decisions.csv'); d['s']=d.site+'_'+d.pollutant
x=W.merge(A,on=['s','width','targets'],suffixes=('','_an')).merge(h[['s','width','targets','sse']],on=['s','width','targets']).merge(d[['s','width','climate','pollutant']],on=['s','width']); assert len(x)==216
x=x[x.width==168]; cols=['spline_an','climate','sse','line_an','spline']; z=x.groupby('pollutant')[cols+['targets']].sum(); table('seasonal',[(k,*['%.1f'%np.sqrt(v[c]/v.targets) for c in cols],int((x[x.pollutant==k].spline_an<x[x.pollutant==k].climate).sum())) for k,v in z.iterrows()])
print('chosen zero',(x.best=='zero').sum(),(x.best_an=='zero').sum(),'wins',{c:int((x.spline_an<x[c]).sum()) for c in cols[1:]})
for k in 'timing reference precision sensitivity-refits breakeven ngrip seasonal'.split(): print('==',k); print((ROOT/'tables'/(k+'.tex')).read_text())
print(end.loc[[2048,8192]].round(1))
z=pd.read_csv(R/'sampling_ngrip.csv'); z=z[z.series.str.endswith('train')]; print(z.groupby('draws')[['agree','median_error','p95_error','p95_regret']].median())

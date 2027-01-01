"""Aggregate the paired experiments and generate the manuscript's vector figures and tables."""
from pathlib import Path
import numpy as np
import pandas as pd


ROOT=Path(__file__).resolve().parent
R=ROOT/'results'
F=ROOT/'figures'
T=ROOT/'tables'
F.mkdir(exist_ok=True)
T.mkdir(exist_ok=True)
def plot_data(name, frame):
    frame.to_csv(F/(name+'.csv'), index=False, float_format='%.17g')

def table(name, rows):
    (T/(name+'.tex')).write_text('\n'.join(' & '.join(map(str,row))+r' \\' for row in rows)+'\n')
def sci(value):
    a,b=('%.1e'%value).split('e')
    return '$'+a+r'\times10^{'+str(int(b))+'}$'
def series_files(folder):
    return sorted([*folder.glob('*_train.csv'),*folder.glob('*_test.csv')])
def climate(site,pol,widths):
    # Retrospective test windows, climatology estimated solely from the earlier period.
    def read(phase,start):
        t,y=np.loadtxt(ROOT/'inputs'/('%s_%s_%s.tsv'%(site,pol,phase))).T
        t=t.astype(int)
        dates=np.datetime64(start,'h')+t.astype('timedelta64[h]')
        key=(dates.astype('datetime64[M]').astype(int)%12)*24+t%24
        return t,y,key
    tr,yr,kr=read('train','2013-03-01')
    t,y,k=read('test','2015-03-01')
    denom=np.bincount(kr,minlength=288)
    assert np.all(denom>0)
    pred=(np.bincount(kr,weights=yr,minlength=288)/denom)[k]
    cumulative=np.r_[0,np.cumsum((pred-y)**2)]
    out={}
    for w in widths:
        starts=np.arange(17544-w+1)
        left=t.searchsorted(starts)
        end=t.searchsorted(starts+w)
        good=(left>=2)&(end<=len(t)-2)&(left<end)
        out[w]=(np.sum((cumulative[end]-cumulative[left])[good]),np.sum((end-left)[good]))
    return out

def application():
    dense=pd.concat([pd.read_csv(p) for p in series_files(R)],ignore_index=True)
    tile=pd.concat([pd.read_csv(p) for p in series_files(R/'tiled')],ignore_index=True)
    cols=['series','width','model','observations','placements','targets']
    assert dense[cols].equals(tile[cols]) and len(dense)==144*9*12
    dense['tile_discrepancy']=np.abs(dense.sse-tile.sse)/np.maximum(1,dense.sse)
    dense[['site','pollutant','phase']]=dense.series.str.split('_',expand=True)
    dense['sitepoll']=dense.site+'_'+dense.pollutant
    widths=sorted(dense.width.unique())
    rows=[]
    for key,group in dense.groupby('sitepoll'):
        site,pol=key.split('_')
        training=group[(group.phase=='train')&(group.model!='line')]
        test=group[group.phase=='test']
        best=training.sort_values(['width','sse']).drop_duplicates('width').set_index('width')
        climate_scores=climate(site,pol,widths)
        for w in widths:
            hold=test[test.width==w].set_index('model')
            assert climate_scores[w][1]==hold.loc['line','targets']
            rows.append((site,pol,w,best.loc[w,'model'],best.loc[1,'model'],hold.loc['line','placements'],
                hold.loc['line','targets'],hold.loc[best.loc[w,'model'],'sse'],hold.loc[best.loc[1,'model'],'sse'],
                hold.loc['line','sse'],climate_scores[w][0]))
    decisions=pd.DataFrame(rows,columns=['site','pollutant','width','q_exponent','one_exponent','placements','targets',
                                        'matched','singleton','line','climate'])
    decisions[['q_exponent','one_exponent']]=decisions[['q_exponent','one_exponent']].astype(int)
    decisions.to_csv(R/'decisions.csv',index=False)
    metrics=['matched','singleton','line','climate']
    agg=decisions.groupby(['pollutant','width'])[['targets']+metrics].sum()
    rms=np.sqrt(agg[metrics].div(agg.targets,axis=0))
    rms.to_csv(R/'pooled_rmse.csv')
    use=rms.xs(168,level='width')
    table('pollutants',[(p,*['%.1f'%row[c] for c in metrics],
        int(((decisions.pollutant==p)&(decisions.width==168)&(decisions.matched<decisions.singleton)).sum()))
        for p,row in use.iterrows()])
    transfer = pd.DataFrame({'hours': widths})
    for pollutant, group in rms.groupby(level='pollutant'):
        scores = group.droplevel('pollutant').reindex(widths)
        for baseline in ('singleton', 'climate'):
            transfer[pollutant+'_'+baseline] = (scores.matched/scores[baseline]).to_numpy()
    plot_data('transfer', transfer)
    print('census',dense.placements.sum(),dense.targets.sum(),dense[dense.model=='line'].placements.sum(),
          dense.drop_duplicates('series').observations.sum(),'crossindex max',dense.tile_discrepancy.max())
    print('168h pooled RMSE\n',use.to_string())
    print('168h ratios matched/singleton, line, climate\n',use[['singleton','line','climate']].rdiv(use.matched,axis=0))
    print('grid boundary by width\n',decisions.groupby('width').q_exponent.agg(['min','median','max',lambda x:(x==-8).sum(),lambda x:(x==2).sum()]))
    print('168h wins vs single,line,climate',[(decisions[decisions.width==168].matched<decisions[decisions.width==168][v]).sum() for v in metrics[1:]])
    extra=pd.concat([pd.read_csv(p) for p in series_files(R/'extended')],ignore_index=True)
    extra[['site','pollutant','phase']]=extra.series.str.split('_',expand=True)
    grid=pd.concat([dense[dense.model!='line'],extra],ignore_index=True)
    grid['model']=grid.model.astype(int)
    keys=['site','pollutant','width']
    choices=grid[grid.phase=='train'].sort_values('sse').drop_duplicates(keys)
    left=choices[keys+['model']].merge(grid[grid.phase=='test'][keys+['model','sse']],on=keys+['model'],validate='1:1')
    sens=decisions.merge(left,on=keys,validate='1:1').rename(columns={'model':'extended_exponent','sse':'extended'})
    sens.to_csv(R/'sensitivity.csv',index=False)
    week=sens[sens.width==168]
    print('extended week q range',week.extended_exponent.min(),week.extended_exponent.max())
    for width in [168,336,720]:
        g=sens[sens.width==width]
        agg=g.groupby('pollutant')[['extended','matched','climate','singleton']].sum()
        print('extended',width,'RMSE ratios',np.sqrt(agg.div(agg.extended,axis=0)).rdiv(1).to_string(),
              'at floor',(g.extended_exponent==-16).sum())
    week[keys+['q_exponent','one_exponent','extended_exponent']].to_csv(R/'week_choices.csv',index=False)

def performance():
    t=pd.read_csv(R/'timing.csv')
    t['end']=t.query_seconds+t.build_seconds
    med=t.groupby(['width','method'])[['query_seconds','end','build_seconds']].median()
    query=med.query_seconds.unstack()
    ends=med.end.unstack()
    table('timing',[(str(w) if w else 'Mixed',*['%.2f'%(1000*query.loc[w,c]) for c in ['direct','prefix','gram','qr','tiled']],
        '%.1f'%(ends.loc[w,'direct']/ends.loc[w,'qr']),'%.1f'%(ends.loc[w,'direct']/ends.loc[w,'tiled']))
        for w in [1,8,32,128,512,2048,8192,0]])
    print('timings\n',med.unstack().round(5).to_string())
    print('storage\n',t.groupby('method').packed_bytes.max())
    field=pd.read_csv(R/'field_numeric.csv')
    for method in ['qr','gram','tiled','prefix']:
        field[method+'_error']=abs(field[method]-field.direct)/np.maximum(1,field.direct)
    print('numeric field by width\n',field.groupby('width')[[k+'_error' for k in ['qr','gram','tiled','prefix']]].max().to_string())
    print('prefix nonpositive short',field[field.width==8].prefix.le(0).sum(),len(field[field.width==8]))
    prec=pd.read_csv(R/'precision.csv')
    for k in ['qr','gram','tiled']:
        prec[k+'_error']=abs(prec[k]/prec.direct-1)
    err=prec.groupby('amplitude')[[k+'_error' for k in ['qr','tiled','gram']]].median()
    table('precision',[(sci(a),*[sci(x) for x in row],int(((prec.amplitude==a)&(prec.gram<0)).sum())) for a,row in err.iloc[::-1].iterrows()])
    scale=pd.read_csv(R/'scaling.csv')
    sm=scale.groupby('n').median()
    table('scaling',[(f'{n:,}',f'{x.packed_bytes/2**20:.1f}',f'{x["filter"]+x.build:.3f}',
                f'{1000*x.tiled_seconds:.1f}',f'{1000*x.direct_seconds:.1f}',
                sci(scale[scale.n==n].worst_sample_error.max())) for n,x in sm.iterrows()])
    per_query = (t[t.width>0].assign(microseconds=lambda g: g.query_seconds*1e6/g['count'])
                 .pivot_table(index='width', columns='method', values='microseconds', aggfunc='median'))
    plot_data('timing', per_query.reset_index())
    plot_data('precision', err.reset_index())
    ref=pd.read_csv(R/'refits.csv')
    table('accuracy',[(k,int(g.n.iloc[0]),len(g),sci(g.qr_error.max()),sci(g.tiled_error.max()),sci(g.curve_error.max())) for k,g in ref.groupby('case')])
    print('refits',len(ref),ref.qr_error.max(),'scale\n',sm.to_string())
    assert ref.qr_error.max()<1e-6 and query.loc[2048,'direct']/query.loc[2048,'qr']>5

if __name__=='__main__':
    application()
    performance()

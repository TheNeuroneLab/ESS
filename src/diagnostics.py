"""Summaries of the secondary sensitivity, slope and sampling experiments."""
import subprocess
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from analyze import ROOT,R,table,plot_data

def main():
    week=pd.read_csv(R/'sensitivity.csv').query('width == 168').copy()
    slopes=pd.read_csv(R/'weekly_slope.csv')
    by_site=slopes.groupby(['site','pollutant'])[['targets','single','matched']].sum().reset_index()
    check=week.merge(by_site,on=['site','pollutant'],suffixes=('_a','_b'))
    assert (check.targets_a==check.targets_b).all()
    assert np.allclose(check.matched_a,check.matched_b,rtol=1e-12)
    assert np.allclose(check.singleton,check.single,rtol=1e-12)
    dy=slopes.groupby('pollutant')[['zero','single']].sum()
    totals=week.groupby('pollutant')[['extended','matched','climate','targets']].sum()
    table('sensitivity',[(key,'%.1f'%np.sqrt(row.extended/row.targets),'%.3f'%np.sqrt(row.extended/row.matched),
        '%.3f'%np.sqrt(row.extended/row.climate),'%.3f'%np.sqrt(dy.loc[key,'zero']/dy.loc[key,'single']))
        for key,row in totals.iterrows()])
    sample=pd.read_csv(R/'sampled_choices.csv')
    sample[['site','pollutant','phase']]=sample.series.str.split('_',expand=True)
    test=pd.concat([pd.read_csv(p) for p in sorted(R.glob('*_test.csv'))]).query("width == 168 and model != 'line'").copy()
    test[['site','pollutant','phase']]=test.series.str.split('_',expand=True)
    test['exponent']=test.model.astype(int)
    sample=sample.merge(test[['site','pollutant','exponent','sse']],on=['site','pollutant','exponent'],validate='m:1')
    sample=sample.merge(week[['site','pollutant','q_exponent','matched']],on=['site','pollutant'],validate='m:1')
    sample['agree']=sample.exponent==sample.q_exponent
    sample['ratio']=np.sqrt(sample.sse/sample.matched)
    rows=[]
    for k,g in sample.groupby('draws'):
        rows.append([k,100*g.agree.mean(),*np.quantile(g.ratio,[.5,.95,.99]),g.ratio.max()])
    summary=pd.DataFrame(rows,columns=['draws','agree_percent','median_ratio','p95_ratio','p99_ratio','max_ratio'])
    summary.to_csv(R/'sampling_summary.csv',index=False)
    print(summary.to_string(index=False))
    # One fixed calendar example, reconstruct both bridges from their fitted coefficients.
    subset=week.query("site=='Dongsi' and pollutant=='PM2.5'").iloc[0]
    path=ROOT/'inputs'/'Dongsi_PM2.5_test.tsv';t,y=np.loadtxt(path).T
    hour=int((np.datetime64('2016-01-10T00')-np.datetime64('2015-03-01T00'))/np.timedelta64(1,'h'))
    l,r=np.searchsorted(t,[hour,hour+168]);h=r-1
    with TemporaryDirectory() as tmp:
        from pathlib import Path
        folder=Path(tmp);spec=folder/'spec.csv';output=folder/'out.csv'
        spec.write_text(''.join('%d,%d,%.17g\n'%(l,h,10.**ex) for ex in (subset.one_exponent,subset.q_exponent)))
        subprocess.run([str(ROOT/'Study.exe'),'audit',str(path),str(spec),str(output)],cwd=ROOT,check=True)
        coeff=pd.read_csv(output)
    mask=(t>=hour-24)&(t<=hour+192)
    plot_data('dongsi-observations', pd.DataFrame({'day':(t[mask]-hour)/24, 'observed':y[mask]}))
    tt=np.linspace(t[l-1],t[r],400)
    curves=pd.DataFrame({'day':(tt-hour)/24})
    for name,exponent in [('single',subset.one_exponent),('week',subset.q_exponent)]:
        row=coeff.loc[np.isclose(coeff.q,10.**exponent,atol=0)].iloc[0]
        curves[name]=np.polynomial.polynomial.polyval(
            (tt-row.origin)*row.invspan,row[['a','b','c','d']].to_numpy(float))
    plot_data('dongsi-curves', curves)


if __name__=='__main__':
    main()

"""Prepare the review inputs: NGRIP records and Beijing departures from training climatology."""
import hashlib
from pathlib import Path
import numpy as np
import xlrd
ROOT=Path(__file__).resolve().parent; OUT=ROOT/'revision'/'inputs'
SRC=ROOT/'revision'/'source'/'NGRIP_d18O_and_dust_5cm.xls'
assert hashlib.sha256(SRC.read_bytes()).hexdigest()=='d975b957b2438fa0cdcd07900487ec1c9fd93b83dfa95c5f7624993a6505876f'
def save(name,t,y):
    assert np.all(np.diff(t)>0)
    (OUT/(name+'.tsv')).write_text(''.join('%r\t%r\n'%(float(a),float(b)) for a,b in zip(t,y)))
def main():
    OUT.mkdir(parents=True,exist_ok=True)
    book=xlrd.open_workbook(SRC); spec=[]
    early,late=book.sheet_by_index(1),book.sheet_by_index(2)
    def column(sheet,age,val,f=lambda v:v):
        rows=[(sheet.cell_value(i,age),sheet.cell_value(i,val)) for i in range(1,sheet.nrows)]
        rows=[(a,f(v)) for a,v in rows if isinstance(a,float) and isinstance(v,float)]
        return np.array(rows).T
    for name,(t,y) in {'NGRIP1-d18O':column(early,2,1),'NGRIP2-d18O':column(late,3,1),'NGRIP2-dust':column(late,3,2,np.log10)}.items():
        keep=np.r_[True,np.diff(t)>0]; print(name,len(t),'duplicate ages dropped',int((~keep).sum()),'step',np.diff(t[keep]).min(),np.median(np.diff(t[keep])),np.diff(t[keep]).max())
        t,y=t[keep],y[keep]; cut=np.floor((t[0]+t[-1])/2)
        for phase,m in (('train',t>=cut),('test',t<cut)):
            save(f'{name}_{phase}',t[m],y[m]); spec.append(f'revision/inputs/{name}_{phase}.tsv,{np.ceil(t[m][0]):.0f},{np.floor(t[m][-1]):.0f},1,10;50;100;200;500;1000')
            print('  ',phase,m.sum())
    (ROOT/'revision'/'ngrip.spec').write_text('\n'.join(spec)+'\n')
    spec=[];raw=[]
    for path in sorted((ROOT/'inputs').glob('*_train.tsv')):
        stem=path.stem[:-6]; means=None
        for phase,start,hours in (('train','2013-03-01',17520),('test','2015-03-01',17544)):
            t,y=np.loadtxt(ROOT/'inputs'/f'{stem}_{phase}.tsv').T
            d=np.datetime64(start,'h')+t.astype(int).astype('timedelta64[h]')
            k=(d.astype('datetime64[M]').astype(int)%12)*24+t.astype(int)%24
            if means is None: means=np.bincount(k,weights=y,minlength=288)/np.bincount(k,minlength=288)
            save(f'{stem}_{phase}',t,y-means[k])
            spec.append(f'revision/inputs/{stem}_{phase}.tsv,0,{hours},1,24;168;720'); raw.append(f'inputs/{stem}_{phase}.tsv,0,{hours},1,24;168;720')
    (ROOT/'revision'/'anomaly.spec').write_text('\n'.join(spec)+'\n'); (ROOT/'revision'/'raw.spec').write_text('\n'.join(raw)+'\n')
if __name__=='__main__': main()

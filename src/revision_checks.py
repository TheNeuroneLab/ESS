"""Review comparison: exact rescoring, independent refits over extreme scales, seasonal baselines, theory checks."""
import csv, subprocess, sys
from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal as D, localcontext
from pathlib import Path
import numpy as np, pandas as pd
from verify import decimal_refit
ROOT=Path(__file__).resolve().parent; V=ROOT/'revision'; R=V/'results'
M=['scan','centered','prefix','gram','tiledgram','qr','tiledqr']; WORKERS=16
ex=lambda x:D.from_float(float(x))
def audit(src,rows,out):
    req=V/'audit'/(out+'.req'); req.write_text(''.join('%d,%d,%.17g,%s\n'%r for r in rows))
    subprocess.run([str(ROOT/'Revision.exe'),'audit',str(src),str(req),str(V/'audit'/(out+'.csv'))],cwd=ROOT,check=True)
def rescore(args):
    """Exact score of the supplied binary64 cubic, 60 digits."""
    src,table=args; data=[tuple(map(ex,l.split('\t')[:2])) for l in Path(src).read_text().split('\n') if l]; out=[]
    with localcontext() as c:
        c.prec=60
        for row in csv.DictReader(open(V/'audit'/(table+'.csv'))):
            A,B,C,E,o,s=(ex(row[k]) for k in ('a','b','c','d','origin','invspan')); tot=D(0)
            for t,y in data[int(row['lo']):int(row['hi'])+1]:
                u=(t-o)*s; e=((E*u+C)*u+B)*u+A-y; tot+=e*e
            out.append([table,int(row['hi'])-int(row['lo'])+1,float(row['q']),row['tag'],float(tot)]+[float(ex(row[m])/tot-1) if tot else np.nan for m in M]+[float(row[m])<0 for m in ('prefix','gram','tiledgram')])
    return out
def reference():
    rng=np.random.default_rng(4117); jobs=[]
    for p in sorted((ROOT/'inputs').glob('*_test.tsv')):
        n=sum(1 for _ in p.open()); rows=[]
        for q in (0.,1e-8,1e-5,.01,10.):
            for k in (8,128,2048,8192):
                lo=int(rng.integers(2,n-k-1)); rows.append((lo,lo+k-1,q,'field'))
        audit(p,rows,p.stem); jobs.append((p,p.stem))
    jobs+=[(p,p.stem) for p in sorted((V/'poly').glob('*.tsv'))]
    with ProcessPoolExecutor(WORKERS) as pool: rows=[r for part in pool.map(rescore,jobs,chunksize=1) for r in part]
    pd.DataFrame(rows,columns=['source','k','q','tag','reference']+M+['neg_prefix','neg_gram','neg_tiledgram']).to_csv(R/'reference.csv',index=False)
def refit_job(a):
    t,y,r,lo,hi,q=a; 
    with localcontext() as c:
        c.prec=70; pred=decimal_refit(t,y,r,lo,hi,q)
    return pred
def sensitivity():
    """Full-pipeline relative RMSE error against 70-digit refits. Offsets are added before rounding to binary64."""
    rng=np.random.default_rng(8123); n=160; jobs=[]; meta=[]
    cases=[('steps',e,0,0.) for e in (0,2,4,6,8)]+[('variances',0,e,0.) for e in (2,4,6,8)]+[('offset',0,0,o) for o in (1e3,1e6,1e9)]+[('joint',6,6,1e6)]
    for family,sd,vd,off in cases:
        for rep in range(4):
            t=np.cumsum(10**rng.uniform(-sd/2,sd/2,n)) if sd else np.cumsum(rng.uniform(.65,1.5,n))
            z=t/t[-1]; y=off+np.sin(9*z)+.3*np.cos(31*z)+rng.normal(0,.08,n); r=10**rng.uniform(-vd/2,vd/2,n)
            name=f'sens_{family}_{sd}_{vd}_{off:.0e}_{rep}'; f=V/'audit'/(name+'.tsv'); np.savetxt(f,np.column_stack([t,y,r]),delimiter='\t',fmt='%.17g')
            unit=np.median(r)/np.median(np.diff(t))**3; rows=[]
            for q in (1e-6*unit,unit*1e-2,unit*1e2):
                for _ in range(8):
                    k=int(np.exp(rng.uniform(np.log(4),np.log(120)))); lo=int(rng.integers(2,n-k-1)); rows.append((lo,lo+k-1,q,family)); 
            audit(f,rows,name)
            for row in csv.DictReader(open(V/'audit'/(name+'.csv'))):
                lo,hi=int(row['lo']),int(row['hi']); jobs.append((t,y,r,lo,hi,float(row['q']))); meta.append((family,sd,vd,off,rep,row,y[lo:hi+1]))
    with ProcessPoolExecutor(WORKERS) as pool: preds=list(pool.map(refit_job,jobs,chunksize=8))
    out=[]
    for (family,sd,vd,off,rep,row,obs),p in zip(meta,preds):
        ref=float(np.linalg.norm(p-obs)); out.append([family,sd,vd,off,rep,row['lo'],row['hi'],row['q'],ref]+[abs(np.sqrt(max(0,float(row[m])))/ref-1) for m in M])
    pd.DataFrame(out,columns=['family','step_decades','variance_decades','offset','repeat','lo','hi','q','reference']+M).to_csv(R/'sensitivity_refits.csv',index=False)
def ngrip_refits():
    rng=np.random.default_rng(66); jobs=[]; meta=[]
    for p in sorted((V/'inputs').glob('NGRIP*_test.tsv')):
        t,y=np.loadtxt(p).T; n=len(t); rows=[]
        for q in (0.,1e-8,1e-5,.01,1.) :
            for k in (1,20,200,2000):
                lo=int(rng.integers(2,n-k-1)); rows.append((lo,lo+k-1,q,'ngrip'))
        audit(p,rows,p.stem)
        for row in csv.DictReader(open(V/'audit'/(p.stem+'.csv'))):
            lo,hi,q=int(row['lo']),int(row['hi']),float(row['q']); jobs.append((t,y,np.ones(n),lo,hi,q)); meta.append((p.stem,row,y[lo:hi+1]))
    with ProcessPoolExecutor(WORKERS) as pool: preds=list(pool.map(any_refit,jobs,chunksize=1))
    out=[]
    for (name,row,obs),p in zip(meta,preds):
        ref=float(np.linalg.norm(p-obs)/np.sqrt(len(p))); out.append([name,row['lo'],row['hi'],row['q'],ref]+[abs(np.sqrt(max(0,float(row[m]))/len(p))-ref)/max(1,ref) for m in M])
    pd.DataFrame(out,columns=['series','lo','hi','q','reference']+M).to_csv(R/'ngrip_refits.csv',index=False)
def any_refit(a):
    t,y,r,lo,hi,q=a
    if q>0: return refit_job(a)
    k=np.r_[0:lo,hi+1:len(t)]  # weighted affine regression, exact sums
    with localcontext() as c:
        c.prec=70; w=[1/ex(r[i]) for i in k]; x=[ex(t[i]) for i in k]; v=[ex(y[i]) for i in k]; W=sum(w); mx=sum(a*b for a,b in zip(w,x))/W; my=sum(a*b for a,b in zip(w,v))/W
        b=sum(a*(s-mx)*(z-my) for a,s,z in zip(w,x,v))/sum(a*(s-mx)**2 for a,s in zip(w,x))
        return np.array([float(my+b*(ex(s)-mx)) for s in t[lo:hi+1]])
def seasonal():
    """Same-hour interpolation across each gap, scored on the targets of the census."""
    rows=[]
    for p in sorted((ROOT/'inputs').glob('*_test.tsv')):
        t,y=np.loadtxt(p).T; t=t.astype(int); H=17544; g=np.full(H,np.nan); g[t]=y; cnt=np.r_[0,np.cumsum(~np.isnan(g))]; n=len(t)
        left=np.full(H+24,-1); right=np.full(H+24,H+10**6)   # nearest observed same-hour index at or before / after
        for h in range(H): left[h]=h if not np.isnan(g[h]) else (left[h-24] if h>=24 else -1)
        for h in range(H-1,-1,-1): right[h]=h if not np.isnan(g[h]) else (right[h+24] if h+24<H else H+10**6)
        for w in (24,168,720):
            s=np.arange(H-w+1); l=np.searchsorted(t,s); e=np.searchsorted(t,s+w); ok=(l>=2)&(e<=n-2)&(l<e); s=s[ok]; sse=0.;m=0
            for j in range(w):
                i=s+j; good=~np.isnan(g[i]); i=i[good]; b=s[good]; back=b-1-((b-1-i)%24); fwd=b+w+((i-b-w)%24)
                a=np.where(back>=0,left[np.maximum(back,0)],-1); c=np.where(fwd<H,right[np.minimum(fwd,H+23)],H+10**6)
                A=a>=0; C=c<H; ya=np.where(A,g[np.maximum(a,0)],0); yc=np.where(C,g[np.minimum(c,H-1)],0)
                f=np.where(A&C,(i-a)/np.where(A&C,c-a,1),np.where(C,1.,0.)); pred=(1-f)*ya+f*yc
                ok2=A|C; assert ok2.all(); sse+=float(np.sum((pred-g[i])**2)); m+=len(i)
            rows.append([p.stem,w,m,sse])
    pd.DataFrame(rows,columns=['series','width','targets','sse']).to_csv(R/'samehour.csv',index=False)
if __name__=='__main__': globals()[sys.argv[1]]()

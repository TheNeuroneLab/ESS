"""Independent deletion refits. Set PYTHONPATH to site packages if needed."""
import csv
import subprocess
import sys
from decimal import Decimal, localcontext
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.interpolate import make_smoothing_spline

ROOT = Path(__file__).resolve().parent
Q = (1e-8, 1e-5, .01, 1., 100.)


def decimal_refit(t, y, r, lo, hi, q):
    """Reinsch knot-value system in 70-digit arithmetic, small test only."""
    with localcontext() as ctx:
        ctx.prec = 70
        cast = lambda x: Decimal.from_float(float(x))
        keep = list(range(lo)) + list(range(hi+1, len(t)))
        x, v, var = ([cast(arr[k]) for k in keep] for arr in (t, y, r))
        lam = 1/cast(q)
        h = [b-a for a,b in zip(x,x[1:])]
        m = len(x)-2
        cols = [{j:1/h[j], j+1:-1/h[j]-1/h[j+1], j+2:1/h[j+1]} for j in range(m)]
        band = [[Decimal(0)]*3 for _ in range(m)]
        rhs = [sum(a*v[k] for k,a in col.items()) for col in cols]
        for j, col in enumerate(cols):
            for i in range(max(0,j-2),j+1):
                val = lam*sum(a*cols[i].get(k,0)*var[k] for k,a in col.items())
                if i == j:
                    val += (h[j]+h[j+1])/3
                elif i == j-1:
                    val += h[j]/6
                for k in range(max(0,j-2),i):
                    val -= band[j][j-k]*band[i][i-k]
                band[j][j-i] = val.sqrt() if i == j else val/band[i][0]
        for i in range(m):
            rhs[i] = (rhs[i]-sum(band[i][i-k]*rhs[k] for k in range(max(0,i-2),i)))/band[i][0]
        for i in reversed(range(m)):
            rhs[i] = (rhs[i]-sum(band[k][k-i]*rhs[k] for k in range(i+1,min(m,i+3))))/band[i][0]
        fitted = v.copy()
        for j,col in enumerate(cols):
            for k,a in col.items():
                fitted[k] -= lam*var[k]*a*rhs[j]
        second = [Decimal(0)]+rhs+[Decimal(0)]
        k = lo-1
        pred = []
        for target in t[lo:hi+1]:
            b = (cast(target)-x[k])/h[k]
            a = 1-b
            value = a*fitted[k]+b*fitted[k+1]+h[k]**2/6*((a**3-a)*second[k]+(b**3-b)*second[k+1])
            pred.append(float(value))
        return np.array(pred)


def compare(label, data, requests, work, writer):
    source = work / 'data.tsv'
    np.savetxt(source, data, delimiter='\t', fmt='%.17g')
    specs = work / 'intervals.csv'
    specs.write_text(''.join('%d,%d,%.17g\n' % row for row in requests))
    out = work / 'scores.csv'
    subprocess.run([str(ROOT / 'Study.exe'),'audit',str(source),str(specs),str(out)],check=True,cwd=ROOT)
    t,y,r = data.T
    indices = np.arange(len(t))
    for row in csv.DictReader(out.open()):
        lo,hi = int(row['lo']),int(row['hi'])
        q = float(row['q'])
        retained = (indices<lo)|(indices>hi)
        if label.startswith('decimal'):
            values = decimal_refit(t,y,r,lo,hi,q)
        else:
            spline = make_smoothing_spline(t[retained],y[retained],w=1/r[retained],lam=1/q)
            values = spline(t[lo:hi+1])
        local = (t[lo:hi+1]-float(row['origin']))*float(row['invspan'])
        pred = np.polynomial.polynomial.polyval(local,[float(row[c]) for c in 'abcd'])
        size = hi-lo+1
        rmse = np.linalg.norm(values-y[lo:hi+1])/np.sqrt(size)
        changes = [abs(np.sqrt(max(0,float(row[c]))/size)-rmse)/max(1,rmse)
                   for c in ('qr','tiled','direct')]
        curve = np.max(abs(pred-values))/max(1,np.max(abs(values)))
        writer.writerow([label,len(t),lo,hi,q,rmse,*changes,curve])


def main():
    rng = np.random.default_rng(60215)
    with TemporaryDirectory() as tmp, (ROOT/'results'/'refits.csv').open('w',newline='') as dest:
        writer = csv.writer(dest)
        writer.writerow(['case','n','lo','hi','q','reference_rmse','qr_error','tiled_error','direct_error','curve_error'])
        work = Path(tmp)
        for label,n in [('exhaustive',31),('irregular',800),('decimal',48),('field',0)]:
            if label=='field':
                t,y = np.loadtxt(ROOT/'inputs'/'Dongsi_PM2.5_test.tsv').T
                n=len(t)
                data=np.column_stack([t,y,np.ones(n)])
            else:
                t=np.cumsum(rng.uniform(.65,1.5,n) if label!='decimal' else 10**rng.uniform(-2,2,n))
                y=np.sin(t*.037)+.23*np.cos(.11*t)+rng.normal(0,.08,n)
                r=10**rng.uniform(-.5,.5,n)
                data=np.column_stack([t,y,r])
            if label=='exhaustive':
                intervals=[(i,j,q) for i in range(2,n-2) for j in range(i,n-2) if n-(j-i+1)>=5 for q in Q]
            else:
                intervals=[]
                for q in Q:
                    for _ in range({'irregular':96,'decimal':24,'field':36}[label]):
                        w=int(np.exp(rng.uniform(0,np.log(n-5))))
                        lo=int(rng.integers(2,n-w-1))
                        intervals.append((lo,lo+w-1,q))
            compare(label,data,intervals,work,writer)
    with TemporaryDirectory() as tmp, (ROOT/'results'/'refits_extended.csv').open('w',newline='') as dest:
        writer=csv.writer(dest)
        writer.writerow(['case','n','lo','hi','q','reference_rmse','qr_error','tiled_error','direct_error','curve_error'])
        t,y=np.loadtxt(ROOT/'inputs'/'Dongsi_PM2.5_test.tsv').T
        requests=[(l,l+w-1,q) for q in (1e-16,1e-12,1e-9)
                  for l,w in [(2,1),(103,24),(1024,168),(4070,720),(8191,2048),(len(t)-171,168)]]
        compare('decimal_field',np.column_stack([t,y,np.ones(len(t))]),requests,Path(tmp),writer)
    print('Wrote independent refit results.')


if __name__=='__main__':
    main()

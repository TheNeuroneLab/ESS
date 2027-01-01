"""Does subtracting a constant before the sweeps remove the loss caused by a large response offset?"""
import csv,sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from revision_checks import V,R,audit,refit_job
def main():
    jobs=[];meta=[]
    for rep in range(4):
        d=np.loadtxt(V/'audit'/f'sens_offset_0_0_1e+09_{rep}.tsv'); t,y,r=d.T; c=y-y[0]; name=f'centred_{rep}'; f=V/'audit'/(name+'.tsv'); np.savetxt(f,np.column_stack([t,c,r]),delimiter='\t',fmt='%.17g')
        rows=[(int(a['lo']),int(a['hi']),float(a['q']),'c') for a in csv.DictReader(open(V/'audit'/f'sens_offset_0_0_1e+09_{rep}.csv'))]; audit(f,rows,name)
        for a in csv.DictReader(open(V/'audit'/(name+'.csv'))): lo,hi=int(a['lo']),int(a['hi']); jobs.append((t,c,r,lo,hi,float(a['q']))); meta.append((a,c[lo:hi+1]))
    with ProcessPoolExecutor(12) as p: pred=list(p.map(refit_job,jobs,chunksize=8))
    e=[abs(np.sqrt(float(a['tiledqr']))/np.linalg.norm(x-o)-1) for (a,o),x in zip(meta,pred)]
    (R/'offset_centred.csv').write_text('refits,median,largest\n%d,%r,%r\n'%(len(e),float(np.median(e)),float(max(e)))); print(len(e),np.median(e),max(e))
if __name__=='__main__': main()

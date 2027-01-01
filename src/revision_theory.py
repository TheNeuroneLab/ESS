"""Numerical checks of the stability statements, on random instances and on the Dongsi record."""
from decimal import Decimal as D, localcontext
from pathlib import Path
import csv, numpy as np, pandas as pd
from scipy.linalg import eigh, sqrtm
ROOT=Path(__file__).resolve().parent; rng=np.random.default_rng(31); inv=np.linalg.inv
spd=lambda n=2:(lambda a:a@a.T+1e-3*np.eye(n))(rng.normal(size=(n,n)))
F=lambda h:np.array([[1,h],[0,1.]]); Q=lambda h,q:q*np.array([[h**3/3,h*h/2],[h*h/2,h]]); N=lambda v,P:np.sqrt(v@inv(P)@v)
def near(P,e):
    w=sqrtm(P).real; u,_=np.linalg.qr(rng.normal(size=P.shape)); return w@(u*((1+e)**rng.uniform(-1,1,len(P))))@u.T@w
def order(A,B): l=eigh(A,B,eigvals_only=True); return max(l.max(),1/l.min())-1
bad=dict(order=0,mean=0,value=0,predictor=0,solve=0,columns=0,transform=0,affine=0); T=4000; e=np.array([1.,0])
for _ in range(T):
    h,r,q,eps=10**rng.uniform(-1,1),10**rng.uniform(-2,2),10**rng.uniform(-3,2),10**rng.uniform(-3,0)
    P=spd(); Ph=near(P,eps); step=lambda X:inv(inv(F(h)@X@F(h).T+Q(h,q))+np.outer(e,e)/r)
    bad['order']+=order(step(Ph),step(P))>order(Ph,P)*(1+1e-8)+1e-10
    Pn=step(P); K=Pn@e/r; d=rng.normal(size=2); bad['mean']+=N((np.eye(2)-np.outer(K,e))@F(h)@d,Pn)>N(d,P)*(1+1e-9)
    PL,PR=spd(),spd(); mL,mR=rng.normal(size=2),rng.normal(size=2); Fh,Qh=F(h),Q(h,q)
    def join(PL,PR,mL,mR):
        S=PR+Qh+Fh@PL@Fh.T; z=np.linalg.solve(S,mR-Fh@mL); return S,z,np.r_[mL+PL@Fh.T@z,mR-PR@z]
    S,z,x=join(PL,PR,mL,mR); J=z@S@z; G=np.c_[-Fh,np.eye(2)]; Z=np.zeros((2,2)); H=np.block([[inv(PL),Z],[Z,inv(PR)]])+G.T@inv(Qh)@G
    val=N(x[:2]-mL,PL)**2+N(x[2:]-mR,PR)**2+N(x[2:]-Fh@x[:2],Qh)**2; bad['value']+=abs(val/J-1)>1e-6
    PLh,PRh=near(PL,eps),near(PR,eps); dl,dr=eps*rng.normal(size=2),eps*rng.normal(size=2); xh=join(PLh,PRh,mL+dl,mR+dr)[2]
    u=np.sort(rng.uniform(0,1,9)); HB=np.c_[(1+2*u)*(1-u)**2,h*u*(1-u)**2,u*u*(3-2*u),-h*u*u*(1-u)]; sig=np.sqrt(np.linalg.eigvalsh(HB@inv(H)@HB.T).max()); mu=np.hypot(N(dl,PL),N(dr,PR))
    bad['predictor']+=np.linalg.norm(HB@(xh-x))>sig*(np.sqrt(1+eps)*eps*np.sqrt(J)+(1+eps)*mu)*(1+1e-7)
    dg=np.sqrt(np.diag(S)); rho=abs(S[0,1])/dg.prod(); E=eps*1e-2*rng.uniform(-1,1,(2,2)); dS=E*np.outer(dg,dg); zh=np.linalg.solve(S+dS,mR-Fh@mL); rz=dS@zh
    bad['solve']+=N(rz,S)>2*eps*1e-2/(1-rho)*np.sqrt(zh@S@zh)*(1+1e-9)
    a=rng.uniform(); c=rng.uniform(0,1-a); dlt=rng.normal(); Tm=np.array([[1,a,a*a,a**3,dlt],[0,c,2*a*c,3*a*a*c,0],[0,0,c*c,3*a*c*c,0],[0,0,0,c**3,0],[0,0,0,0,1]])
    bad['columns']+=Tm[:4,:4].sum(0).max()>1+1e-12
    zz=rng.uniform(size=7); y=rng.normal(size=7); M=lambda z,y:np.c_[np.ones(7),z,z**2,z**3,y]; bad['transform']+=not np.allclose(M(zz,y)@Tm,M(a+c*zz,y+dlt))
    Qh=np.zeros((2,2)); x0=join(PL,PR,mL,mR)[2]; bad['affine']+=not np.allclose(x0[2:],Fh@x0[:2],atol=1e-6)
print('violations in',T,bad)
# Observed order error of the binary64 covariance sweep and mean error, against 60 digits.
t,y=np.loadtxt(ROOT/'inputs'/'Dongsi_PM2.5_test.tsv').T; out=[]
def sweep(t,y,q,c):
    t,y,q=[c(v) for v in t],[c(v) for v in y],c(q); r=c(1.); h=t[1]-t[0]; X,V,P,C,S=y[1],(y[1]-y[0])/h,r,r/h,(r+r)/(h*h)+q*h/3; yield X,V,P,C,S
    for i in range(2,len(t)):
        h=t[i]-t[i-1]; d=P+h*(2*C+h*S)+q*h*h*h/3; cc=C+h*S+q*h*h/2; v=S+q*h; p=X+h*V; er=y[i]-p; den=d+r
        X,V,P,C,S=p+d/den*er,V+cc/den*er,r*(d/den),r*(cc/den),v-cc*(cc/den); yield X,V,P,C,S
with localcontext() as ctx:
    ctx.prec=60
    for q in (0.,1e-8,1e-5,1e-2,1e2):
        worst=mean=0.
        for a,b in zip(sweep(t,y,q,float),sweep(t,y,q,lambda v:D.from_float(float(v)))):
            dP=[float(D.from_float(u)-w) for u,w in zip(a,b)]; B=np.array([[b[2],b[3]],[b[3],b[4]]],float); g=np.sqrt(np.diag(B)); C=B/np.outer(g,g)
            E=np.array([[dP[2],dP[3]],[dP[3],dP[4]]])/np.outer(g,g); worst=max(worst,abs(eigh(E,C,eigvals_only=True)).max()); v=np.array(dP[:2])/g; mean=max(mean,np.sqrt(v@np.linalg.solve(C,v)))
        out.append((q,worst,mean)); print('q',q,'order error %.2e mean error %.2e'%(worst,mean))
pd.DataFrame(out,columns=['q','covariance_order_error','mean_error']).to_csv(ROOT/'revision/results/sweep_errors.csv',index=False)
# Centred scan on the 25 flagged intervals.
ex=lambda x:D.from_float(float(x)); w=[]
ref=list(csv.DictReader(open(ROOT/'results/small_scores_reference.csv')))
for a,b in zip(csv.DictReader(open(ROOT/'results/small_scores.csv')),ref):
    if float(a['direct'])==0: continue
    tt,yy=np.loadtxt(ROOT/'inputs'/(a['series']+'.tsv')).T; l,h=int(a['lo']),int(a['hi']); A,B,C,E,o,s=(float(a[k]) for k in ('a','b','c','d','origin','invspan'))
    t0,y0,sp=tt[l],yy[l],tt[h]-tt[l]; u=(t0-o)*s; v=sp*s; x=((E*u+C)*u+B)*u+(A-y0); Y=v*((3*E*u+2*C)*u+B); z=v*v*(3*E*u+C); k=v*v*v*E; iv=0 if l==h else 1/sp; tot=0.
    for i in range(l,h+1): q=(tt[i]-t0)*iv; er=(((k*q+z)*q+Y)*q+x)-(yy[i]-y0); tot+=er*er
    w.append([float(abs(ex(f)/D(b['reference'])-1)) for f in (tot,a['direct'],a['tiled'])])
print('flagged',len(w),'max centred/scan/tiled',np.max(w,0))
b=pd.read_csv(ROOT/'revision/results/breakeven.csv'); C=b[b.kind=='build'].groupby(['n','method']).seconds.median().unstack(); q=b[b.kind=='query'].groupby(['n','width','method']).seconds.median().unstack()/8192
best=q[['scan','centered']].min(axis=1); rows=[]
for (n,k) in q.index:
    gain=best[n,k]-q.loc[(n,k),'tiledqr']; rows.append([n,k]+[C.loc[n,'tiledqr']/(H*gain) if gain>0 else np.inf for H in (1,11,51)])
r=pd.DataFrame(rows,columns=['n','k','m1','m11','m51']); print(r.round(0)); r.to_csv(ROOT/'revision/results/breakeven_summary.csv',index=False)
z=b[b.kind=='batch'].groupby(['n','width','queries','strengths','method']).seconds.median().unstack(); ok=0
for (n,k,m,H),row in z.iterrows():
    qn,kn=(n,k); gain=q.loc[(n,k),'scan']-q.loc[(n,k),'tiledqr']; pred=gain*m*H>C.loc[n,'tiledqr']; act=row.tiledqr<row.scan; ok+=pred==act; print(n,k,m,H,'pred',pred,'actual %.2f'%(row.scan/row.tiledqr),'' if pred==act else 'MISS')
print('predicted winner',ok,'of',len(z))

# falsification test: random sticky-sphere optimisation, no knowledge of the claimed structure
import numpy as np, sys, time
from scipy.optimize import minimize, least_squares
d,n,T,seed=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4])
rng=np.random.default_rng(seed); iu=np.triu_indices(n,1); best=0; t0=time.time(); runs=0; hist={}
def E(x,k):
    P=x.reshape(n,d); D=P[iu[0]]-P[iu[1]]; r=np.sqrt((D*D).sum(1))+1e-12
    e=np.exp(-k*(r-1)); V=e*e-2*e; dV=(-2*k*e*e+2*k*e)/r
    G=np.zeros((n,d)); np.add.at(G,iu[0],D*dV[:,None]); np.add.at(G,iu[1],-D*dV[:,None])
    return V.sum(),G.ravel()
while time.time()-t0<T:
    x=rng.normal(size=n*d)*.5
    for k in(3,6,12,30,80): x=minimize(E,x,args=(k,),jac=True,method='L-BFGS-B',options={'maxiter':300}).x
    P=x.reshape(n,d); r=np.sqrt(((P[iu[0]]-P[iu[1]])**2).sum(1)); C=np.abs(r-1)<2e-2
    ii,jj=iu[0][C],iu[1][C]
    f=lambda y:((y.reshape(n,d)[ii]-y.reshape(n,d)[jj])**2).sum(1)-1
    s=least_squares(f,x,xtol=1e-15,ftol=1e-15,gtol=1e-15,max_nfev=60); P=s.x.reshape(n,d)
    r=np.sqrt(((P[iu[0]]-P[iu[1]])**2).sum(1)); c=int((np.abs(r-1)<1e-9).sum()); runs+=1
    if r.min()>1-1e-9: hist[c]=hist.get(c,0)+1
print('d',d,'n',n,'runs',runs,'top contact counts',sorted(hist.items(),reverse=True)[:4],'claimed max',{2*d+1:d*(2*d-1),2*d+2:2*d*d}[n],flush=True)

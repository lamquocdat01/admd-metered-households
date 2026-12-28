"""Error of busy slots computed on a grid of w seconds against the exact event-by-event value, ONLY on Azure 2021 and Google 2011 (seen before).
g1_grid_check.py <cache> <azure|google> <w>"""
import sys,os,csv,numpy as np
from scipy import stats
from concurrent.futures import ThreadPoolExecutor
cache,tr,w=sys.argv[1],sys.argv[2],float(sys.argv[3]); z=np.load(os.path.join(cache,tr+'_raw.npz')); a,s,c=z['a'],z['s'],z['c']; n=int(c.max())+1
L=min(a.max()+1e-6,7*86400.0); m=a<L; a,s,c=a[m],s[m],c[m]; nb=int(L//w)+1
A=np.zeros((n,nb),np.float32);C=np.zeros((n,nb),np.float32); e=np.arange(nb+1)*w
for i in range(n):
    k=c==i; x=np.sort(a[k]); y=np.sort(a[k]+s[k]); 
    if not len(x): continue
    A[i]=np.bincount((x//w).astype(int),minlength=nb)[:nb]
    cx=np.r_[0,np.cumsum(x)];cy=np.r_[0,np.cumsum(y)];ix=np.searchsorted(x,e,'right');iy=np.searchsorted(y,e,'right')
    C[i]=np.maximum(np.diff((e*ix-cx[ix])-(e*iy-cy[iy])),0)/w
idx=[np.flatnonzero(c==i) for i in range(n)]; act=np.array([len(x)>0 for x in idx]); T=np.flatnonzero(act)
def exact(nd):
    j=np.concatenate([idx[i] for i in nd]); x=np.sort(a[j]);y=np.sort(a[j]+s[j]); r=np.arange(1,len(x)+1)-np.searchsorted(y,x,'right'); return np.percentile(r,99,method='inverted_cdf'),s[j].sum()/L
def grid(nd):
    v=np.zeros(nb,np.float32);q=np.zeros(nb,np.float32)
    for i in nd: v+=C[i];q+=A[i]
    k=np.flatnonzero(q); o=k[np.argsort(v[k])]; cw=np.cumsum(q[o].astype('f8')); return float(v[o[np.searchsorted(cw,.99*cw[-1])]])+1
rng=np.random.default_rng(20270128)
for k in(8,32):
    N=[rng.choice(T,k,replace=False) for _ in range(150)]
    def one(nd):
        c1,rho=exact(nd); c2=grid(nd); erl=stats.poisson.ppf(.99,rho)+1; return np.log(erl/c1),np.log(erl/c2)
    with ThreadPoolExecutor(4) as p: R=np.array(list(p.map(one,N)))
    d=R[:,1]-R[:,0]; print(tr,'w',w,'k',k,'n tenant',len(T),'mean diff %.4f'%d.mean(),'SD diff %.4f'%d.std(),'max|diff| %.3f'%abs(d).max(),'SD y %.3f'%R[:,0].std(),'correlation %.4f'%np.corrcoef(R.T)[0,1],flush=True)

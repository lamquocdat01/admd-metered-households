# Summary of the coverage runs (reads csv files) and the illustration with published designs (n, k, M) on GoiEner. Run from the electricity folder.
import glob,os,sys,numpy as np,pandas as pd
sys.path.insert(0,'code'); from v2_coverage import grp,draw
out=[]
for nm in ('goiener2122','lcl1314'):
    d=pd.concat([pd.read_csv(f) for f in sorted(glob.glob(f'results/v2_cov_{nm}_k*.csv'))]); c=pd.concat([pd.read_csv(f) for f in glob.glob(f'results/v2_control_{nm}_k*.csv')])
    g=d[(d['var']=='without_replacement')&(d.M==1000)&d.metric.isin(['a','c'])]; assert len(g)==26,len(g)
    s=g[(g.metric=='a')&(g.n==300)&(g.k==100)].sd_pool_pct.iloc[0]
    print(nm,'| draws cover<=80%:',(g.cover_draw<=.8).sum(),'/26 | jack>=88%:',(g.cover_ij>=.88).sum(),'/26 | boot>=88%:',(g.cover_boot>=.88).sum(),'| SD a n300 k100:',round(s,2),'| control',c[c.metric!='b'].passed.sum(),'/8')
    print('  draws cover min-max',g.cover_draw.min(),g.cover_draw.max(),'| jack',g.cover_ij.min(),g.cover_ij.max(),'| width_ratio',round(g.width_ratio.min(),3),round(g.width_ratio.max(),3))
    print('  settings with draws >80%:',g[g.cover_draw>.8][['n','k','metric','cover_draw']].values.tolist()); print('  settings with jack<88%:',g[g.cover_ij<.88][['n','k','metric','cover_ij']].values.tolist())
    print(g.pivot_table(index=['k','n'],columns='metric',values=['cover_draw','cover_ij','cover_boot','sd_pool_pct','cover_ij_fpc']).round(3).to_string())
    b=d[(d['var']=='without_replacement')&(d.M==1000)&(d.metric=='b')]; print('  (b) bias_pct',b.bias_pct.min().round(2),b.bias_pct.max().round(2),'jack',b.cover_ij.min(),b.cover_ij.max())
    h=d[(d['var']=='with_replacement')&(d.M==1000)&d.metric.isin(['a','c'])]; print('  with replacement: draws<=80%',(h.cover_draw<=.8).sum(),'jack>=88%',(h.cover_ij>=.88).sum(),'/',len(h))
    out.append(d)
pd.concat(out).to_csv('results/v2_all.csv',index=False)
X=np.load(os.environ.get('ADMD_DATA', '../data') + '/electricity/goi21.npz')['X'];pk=X.max(1);N=len(X)
P=[(135,'Elombo 2017',200,60,100),(133,'Wang 2019',304,100,50),(20,'Saskatchewan 2024',96,22,500),(42,'Japan 2024',204,80,100),(31,'Norway 2021',131,50,10000),(18,'Jack & Bandi 2025',147,50,500),(32,'Warsaw 2021',7500,100,5000)]
R=[]
for pos,t,n,k,M in P:
    m=[];w=[]
    for i in range(300):
        r=np.random.default_rng([20270127,99,pos,i]);S=r.choice(N,n,replace=False);A,_=grp(X[S],pk[S],draw(n,k,M,int(r.integers(2**32))));m.append(A.mean());w.append(A.var(ddof=1)/M)
    th=np.mean([grp(X,pk,draw(N,k,20000,j))[0].mean() for j in range(3)])
    R.append(dict(pos=pos,study=t,n=n,k=k,M=M,sd_pool_pct=100*np.sqrt(max(0,np.var(m,ddof=1)-np.mean(w)))/th,se_draw_pct=100*np.sqrt(np.mean(w))/th,cover_draw=np.mean(np.abs(np.array(m)-th)<=1.96*np.sqrt(w))))
r=pd.DataFrame(R);r.to_csv('results/illustration_papers.csv',index=False);print(r.round(3).to_string())

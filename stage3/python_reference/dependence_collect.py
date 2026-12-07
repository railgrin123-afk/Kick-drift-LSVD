import sys; sys.path.insert(0,'/home/claude/work/pyz/python')
import numpy as np, kd_engine as E
def pear(u,v):
    u=u-u.mean(); v=v-v.mean(); return float((u*v).sum()/np.sqrt((u*u).sum()*(v*v).sum()))
mode=sys.argv[1]; C=40; NB=20
res=dict(med_real=[],med_shuf=[],med_reset=[],lag_real=[],lag_copy=[],frac_real=[],frac_copy=[],
         binx_real=[],biny_real=[],binx_copy=[],biny_copy=[],r_real=[],r_copy=[])
edges=None
for seed in range(5):
    prm=E.Params(cycles=C,mode=mode,seed=seed); kk=E.make_kicks(prm)
    R,Tau,row0=prm.rows,prm.Tau,prm.row0
    ys,xs=np.mgrid[0:R:4,0:R:4].astype(float); st=E.new_state(xs,ys); n=st['x'].size
    rng=np.random.default_rng(100+seed)
    lnS=np.zeros((C+1,n)); mS=[1.0]; mR=[1.0]
    for N in range(1,C+1):
        dp=kk[N-1]; x=st['x']; i0=np.mod(np.floor(x).astype(np.int64),dp.size)
        f=dp[np.mod(i0+1,dp.size)]-dp[i0]; g=1+Tau*f
        a,b,c,d=st['a'],st['b'],st['c'],st['d']; p=rng.permutation(n)
        mS.append(float(np.median(E.sigma_max(g*a[p]+Tau*c[p],g*b[p]+Tau*d[p],f*a[p]+c[p],f*b[p]+d[p]))))
        mR.append(float(np.median(E.sigma_max(g,Tau+0*g,f,1+0*g))))
        E.step(st,dp,Tau,row0); lnS[N]=np.log(E.sigma_max(st['a'],st['b'],st['c'],st['d']))
    D=np.diff(lnS,axis=0)
    L=np.zeros((C+1,n))
    for N in range(1,C+1): L[N]=L[N-1]+D[N-1][rng.permutation(n)]
    res['med_real'].append(np.exp(np.median(lnS,axis=1))); res['med_shuf'].append(np.array(mS)); res['med_reset'].append(np.array(mR))
    res['lag_real'].append([pear(lnS[N],lnS[N+1]) for N in range(1,C)])
    res['lag_copy'].append([pear(L[N],L[N+1]) for N in range(1,C)])
    res['frac_real'].append((lnS<=np.log(2)).mean(1)); res['frac_copy'].append((L<=np.log(2)).mean(1))
    # present step vs next step, cycles 10..39 pooled
    pres=np.concatenate([D[N-1] for N in range(10,C)]); nxt=np.concatenate([D[N] for N in range(10,C)])
    nxt_c=np.concatenate([D[N][rng.permutation(n)] for N in range(10,C)])   # copy: next step belongs to a random other ray
    if edges is None: edges=np.quantile(pres,np.linspace(0,1,NB+1)); edges[0]-=1; edges[-1]+=1
    k=np.clip(np.digitize(pres,edges)-1,0,NB-1)
    cnt=np.bincount(k,minlength=NB)
    res['binx_real'].append(np.bincount(k,pres,NB)/cnt); res['biny_real'].append(np.bincount(k,nxt,NB)/cnt)
    res['binx_copy'].append(np.bincount(k,pres,NB)/cnt); res['biny_copy'].append(np.bincount(k,nxt_c,NB)/cnt)
    res['r_real'].append(pear(pres,nxt)); res['r_copy'].append(pear(pres,nxt_c))
    print(mode,seed,'r real %.3f copy %.3f'%(res['r_real'][-1],res['r_copy'][-1]),flush=True)
np.savez('/home/claude/work/indep/fig_%s.npz'%mode,**{k:np.array(v) for k,v in res.items()})

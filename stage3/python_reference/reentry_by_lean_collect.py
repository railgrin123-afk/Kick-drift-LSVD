import sys; sys.path.insert(0,'/home/claude/work/pyz/python')
import numpy as np, kd_engine as E
mode=sys.argv[1]; C=31
RB=np.array([2,2.1,2.2,2.3,2.4,2.5,2.65,2.8,3,3.5,4,5])
nb=len(RB)-1; TB=np.arange(-90,91,15); nt=len(TB)-1
out={'n':[], 'k':[], 'th_up':[], 'nt':[], 'kt':[]}
for seed in range(5):
    prm=E.Params(cycles=C,mode=mode,seed=seed); kk=E.make_kicks(prm)
    R,Tau,row0=prm.rows,prm.Tau,prm.row0
    ys,xs=np.mgrid[0:R:4,0:R:4].astype(float); st=E.new_state(xs,ys); n=st['x'].size
    S=np.ones((C+1,n)); TH=np.zeros((C+1,n),np.float32)
    for N in range(1,C+1):
        E.step(st,kk[N-1],Tau,row0); a,b,c,d=st['a'],st['b'],st['c'],st['d']
        S[N]=E.sigma_max(a,b,c,d); TH[N]=np.degrees(0.5*np.arctan2(2*(a*c+b*d),(a*a+b*b)-(c*c+d*d)))
    low=S<=2; since=np.zeros(n,int)
    cnt=np.zeros((2,nb)); hit=np.zeros((2,nb)); up=np.zeros((2,2)); ct=np.zeros((2,nt)); ht=np.zeros((2,nt))
    for N in range(1,C):
        since=np.where(low[N],0,since+1)
        if N<3: continue
        for gi,g in enumerate([since==1, since>=3]):
            sel=g&(S[N]>2)&(S[N]<=5)
            k=np.digitize(S[N][sel],RB)-1; y=low[N+1][sel]
            cnt[gi]+=np.bincount(k,minlength=nb)[:nb]; hit[gi]+=np.bincount(k,y,minlength=nb)[:nb]
            s2=g&(S[N]>2)&(S[N]<=2.5)          # direction mix and direction-resolved return, S in (2,2.5]
            up[gi]+=[s2.sum(),(np.abs(TH[N][s2])>=75).sum()]
            kt=np.clip(np.digitize(TH[N][s2],TB)-1,0,nt-1)
            ct[gi]+=np.bincount(kt,minlength=nt); ht[gi]+=np.bincount(kt,low[N+1][s2],minlength=nt)
    out['n'].append(cnt); out['k'].append(hit); out['th_up'].append(up[:,1]/up[:,0]); out['nt'].append(ct); out['kt'].append(ht)
    print(mode,seed,'S 2-2.1: recent %.3f long %.3f | upright share (S 2-2.5): recent %.3f long %.3f'%(hit[0,0]/cnt[0,0],hit[1,0]/cnt[1,0],up[0,1]/up[0,0],up[1,1]/up[1,0]),flush=True)
np.savez('/home/claude/work/indep/reh_%s.npz'%mode,**{k:np.array(v) for k,v in out.items()},RB=RB,TB=TB)

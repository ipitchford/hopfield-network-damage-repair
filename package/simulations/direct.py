"""Direct simulation. One independent network per replicate, nested cues within each."""
import numpy as np
import time
def require(b): 
    if not b:raise ArithmeticError('explicit matrix mismatch')
def run(n,a,ds,T,count,rng,explicit=False):
    k=round(n*a)
    out=np.empty((count,T,len(ds),2))
    ties=0
    for rep in range(count):
        X=(2*rng.integers(2,size=(n,k+1),dtype=np.int8)-1).astype(float)
        target=X[:,0,None]
        S=target*np.where(rng.random((n,1))<ds,-1.,1.)
        if explicit:
            W=X@X.T
            np.fill_diagonal(W,0)
        for t in range(T+1):
            U=X.T@S
            if t:
                out[rep,t-1,:,0]=(1-U[0]/n)/2
                out[rep,t-1,:,1]=np.sum(U*U,axis=0)/n**2-k/n
            if t==T:break
            F=X@U-(k+1)*S
            ties+=np.count_nonzero(F==0)
            if explicit:require(np.array_equal(W@S,F))
            S=np.where(F==0,S,np.sign(F))
    print('N',n,'K',k,'a',a,'T',T,'draws',count,'ties',ties,flush=True)
    if explicit:return
    for j,d in enumerate(ds):
        print('d',d,end=' ')
        for t in dict.fromkeys([1,2,3,T]):
            x=out[:,t-1,j]
            print('t=%d'%t,' '.join('%.7f+/-%.7f'%(v,se) for v,se in zip(np.mean(x,axis=0),np.std(x,axis=0,ddof=1)/count**.5)),end=' ')
        print('below .03',np.count_nonzero(out[:,-1,j,0]<.03-1e-12),flush=True)
if __name__=='__main__':
    rng=np.random.default_rng(822790)
    start=time.monotonic()
    for n in [64,128,256,500]:
        run(n,.12,[.1,.2,.4],7,12,rng,True)
    for a,ds in [(.05,[.36,.371,.38,.39,.4,.41,.42,.43]),(.08,[.29,.313,.32,.33,.34,.35,.36,.37]),(.10,[.238,.268,.28,.29,.30,.31,.32,.33]),(.12,[.15,.209,.21,.22,.23,.24,.25,.26,.27]),(.13,[.11,.16,.17,.18,.19,.2,.21,.22]),(.1356,[.0,.055,.08,.10,.12,.14,.16,.18]),(.138,[0.,.03,.06,.09,.12,.15])]:
        run(2000,a,ds,40,48,rng)
        run(8000,a,ds,3,40,rng)
    print('seconds',time.monotonic()-start)

# independent numpy re-derivation of table (4) using numpy lpf sieve; nonautomatic mask from kmax_A (verified by definition elsewhere)
import numpy as np, sys
from multiprocessing import Pool
LIM=10**8; CH=1<<22; OV=80
primes=[p for p in range(2,10100) if all(p%q for q in range(2,int(p**.5)+1))]
def work(c):
    L=c*CH; R=min(L+CH,LIM); hi=R+OV; W=hi-L
    rem=np.arange(L,hi,dtype=np.int64); lp=np.zeros(W,dtype=np.int64)
    for p in primes:
        if p*p>=hi: break
        pe=p
        while pe<hi:
            s=(-L)%pe
            if pe==p: lp[s::pe]=p
            rem[s::pe]//=p
            pe*=p
    lpf=np.where(rem>1,rem,lp)
    kA=np.fromfile('kmax_A.bin',dtype=np.uint16,count=R-L,offset=2*L)
    res={}
    cur=lpf[:R-L].copy()
    for k in range(2,61):
        cur=np.maximum(cur,lpf[k-1:k-1+R-L])
        m=kA>=k
        if m.any():
            v=cur[m]; i=np.argmin(v); res[k]=(int(v[i]),int(L+np.nonzero(m)[0][i]))
    return res
if __name__=='__main__':
    n=(LIM+CH-1)//CH
    with Pool(4) as P: out=P.map(work,range(n))
    best={}
    for r in out:
        for k,(M,x) in r.items():
            if k not in best or (M,x)<best[k]: best[k]=(M,x)
    for k in range(2,61): print("MIN k=%d M=%d x=%d"%(k,*best[k]))

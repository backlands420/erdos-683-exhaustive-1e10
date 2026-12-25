import numpy as np, random, time, sys
from sympy import factorint
LIM=10**8
kA=np.memmap('kmax_A.bin',dtype=np.uint16,mode='r',shape=(LIM,))
kB=np.memmap('kmax_B.bin',dtype=np.uint16,mode='r',shape=(LIM,))
def brute_sympy(x):
    # set of k in [2,x-1] with M(x,k)<x, enumerating k upward with sympy.factorint; stops at first failure
    # (valid because M(x,k) is nondecreasing in k)
    M=0; S=[]
    for k in range(1,x):
        n=x+k-1
        f=factorint(n); M=max(M,max(f))
        if M>=x: break
        if k>=2: S.append(k)
    return S
t0=time.time(); bad=0
# 1) all x<20000: sympy brute force
for x in range(3,20000):
    S=brute_sympy(x)
    assert S==list(range(2,2+len(S))) 
    km=S[-1] if S else 0
    if km!=kA[x] or km!=kB[x]: bad+=1; print("MISMATCH sympy",x,km,kA[x],kB[x])
print("sympy all x<20000 done, mismatches",bad,time.time()-t0)
# 2) all x<20000: numpy independent full-range check over ALL k in [2,x-1], own spf sieve
n=40000
lpf=np.zeros(n,dtype=np.int64)
for p in range(2,n):
    if lpf[p]==0: lpf[p::p]=p   # ascending p => last write is the largest prime factor
bad2=0
for x in range(3,20000):
    M=np.maximum.accumulate(lpf[x+1:2*x-1]) if x>=3 else None   # numbers x+1 .. 2x-2  => k=2..x-1
    M=np.maximum(M,lpf[x])
    ks=np.nonzero(M<x)[0]+2   # all k with M(x,k)<x
    km=int(ks[-1]) if len(ks) else 0
    if len(ks): assert list(ks)==list(range(2,km+1))
    if km!=kA[x]: bad2+=1; print("MISMATCH numpy",x,km,kA[x])
print("numpy full-k-range all x<20000 done, mismatches",bad2,time.time()-t0)
# 3) random + targeted x up to 1e8
random.seed(683)
xs=set(random.randrange(3,LIM) for _ in range(6000))
xs|=set(range(47326690,47326920))
for x in [8,24,285,90,114,1330,524,1328,888,1130,12855,9552,20810,15684,28230,19610,31398,492114,4652354,99999999,99999990,99999000]: xs.add(x)
# x where kmax is large / near decade edges
for e in range(1,8): xs|=set(range(10**e-6,10**e+7))
big=np.nonzero(np.asarray(kA[:5000000])>=60)[0]
xs|=set(int(v) for v in random.sample(list(big),min(300,len(big))))
xs=[x for x in xs if 3<=x<LIM]
bad3=0
for x in sorted(xs):
    S=brute_sympy(x)
    assert S==list(range(2,2+len(S)))
    km=S[-1] if S else 0
    if km!=kA[x] or km!=kB[x]: bad3+=1; print("MISMATCH",x,km,kA[x],kB[x])
print("sympy on",len(xs),"x in [3,1e8) (6000 random + targeted), mismatches",bad3,time.time()-t0)
# 4) direct brute-force check of M values for min table: recompute M(x,k) with sympy at claimed witnesses
import re

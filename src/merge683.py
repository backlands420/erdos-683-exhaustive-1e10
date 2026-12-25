import glob,math,sys,json
# merge per-chunk outputs of scan683b: per decade b (x in [10^b,10^(b+1))): pairs, longest block, min M per k
d=sys.argv[1]
tot=0; bad=0; cnt={}; mk={}; mn={}
for f in sorted(glob.glob(d+'/out_*.txt')):
    for l in open(f):
        p=l.split()
        if p[0]=='RANGE': tot+=int(l.split('npairs=')[1].split()[0]); bad+=int(l.split('nfail=')[1])
        elif p[0]=='B':
            b=int(p[1]); cnt[b]=cnt.get(b,0)+int(p[2])
            if int(p[3])>mk.get(b,(0,0))[0]: mk[b]=(int(p[3]),int(p[4]))
        elif p[0]=='K':
            b,k,M,x=map(int,p[1:5])
            if (b,k) not in mn or (M,x)<mn[(b,k)]: mn[(b,k)]=(M,x)
print('total nonautomatic pairs',tot,'failures',bad)
for b in sorted(cnt): print('decade 10^%d..10^%d: pairs %d, longest block k=%d (x=%d)'%(b,b+1,cnt[b],mk[b][0],mk[b][1]))
best={}
for (b,k),(M,x) in mn.items():
    if k not in best or (M,x)<best[k]: best[k]=(M,x)
json.dump({str(k):best[k] for k in sorted(best)},open(d+'/minM_all.json','w'))
# worst exponent c(k)=log M/log k -1 restricted to x>=T (T=10^b)
print('min c over pairs with x in decade >= b:')
for b in sorted(cnt):
    w=min(((math.log(M)/math.log(k)-1,k,M,x) for (bb,k),(M,x) in mn.items() if bb>=b))
    print('  x>=10^%d: c_min=%.4f at k=%d M=%d x=%d'%((b,)+w))
# sqrt-growth heuristic: c' = log M / sqrt(k)
for T in (1,2,3,4,5,6,7,8,9):
    pass

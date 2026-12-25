// Independent count of nonautomatic pairs via the prime-gap lemma:
// for x>=3, k<x:  (x,k) nonautomatic  <=>  [x,x+k-1] contains no prime  <=>  2<=k<=min(x-1, nextprime(x)-x).
// So #pairs with 3<=x<LIMIT = sum over x of (min(x-1,q(x)-x)-1)^+ with q(x)=least prime >= x (x prime gives 0).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
typedef uint64_t u64;
int main(int argc,char**argv){
  u64 LIM=strtoull(argv[1],0,10); u64 SEG=1<<24;
  u64 sq=(u64)sqrt((double)LIM+1e6)+2; char*cs=calloc(sq+1,1); u64*pr=malloc(8*(sq/2+10)); u64 np=0;
  for(u64 i=2;i<=sq;i++) if(!cs[i]){pr[np++]=i; for(u64 j=i*i;j<=sq;j+=i)cs[j]=1;}
  char*seg=malloc(SEG); u64 prev=2; u64 total=0; u64 longest=0,longx=0; int first=1;
  // x in [3,LIM): need next prime after LIM-1 too, so sieve up to LIM+2000.
  u64 END=LIM+4000;
  for(u64 L=3; L<END; L+=SEG){ u64 H=(L+SEG<END?L+SEG:END);
    memset(seg,1,H-L);
    for(u64 t=0;t<np;t++){u64 p=pr[t]; if(p*p>=H)break; u64 s=(L+p-1)/p*p; if(s<p*p)s=p*p; for(u64 m=s;m<H;m+=p)seg[m-L]=0;}
    for(u64 n=L;n<H;n++) if(seg[n-L]){ u64 q=n; u64 p=prev; // gap (p,q)
        // x from p+1..q-1, only those with 3<=x<LIM
        for(u64 x=p+1;x<q;x++){ if(x<3||x>=LIM)continue; u64 kmax=q-x; if(kmax>x-1)kmax=x-1; if(kmax>=2){total+=kmax-1; if(kmax>longest){longest=kmax;longx=x;}} }
        prev=q; }
  }
  printf("LIMIT %llu pairs %llu longest_k %llu first_x %llu\n",(unsigned long long)LIM,(unsigned long long)total,(unsigned long long)longest,(unsigned long long)longx);
  return 0; }

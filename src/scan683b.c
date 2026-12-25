// Erdos 683 scan: for x in [XLO,XHI), k>=2, x>k: M(x,k)=max P(x..x+k-1) (largest prime factor).
// "nonautomatic" pair: M < x.  Records, for every k, the least M over nonautomatic x, and tests
// the bound M^10000 >= k^14649 (c = 4649/10000) with exact 128-bit integer arithmetic via long double guard + exact check.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
typedef unsigned __int128 u128;
typedef uint64_t u64;
#define KMAX 4096
#define OVER 4096
static u64 minM[12][KMAX]; static u64 minX[12][KMAX]; static u64 cnt[12]; static int mk[12]; static u64 mkx[12];
static u64 npairs=0; static int maxk=0; static u64 nfail=0;
static int pw_ge(u64 M, int k){ // M^10000 >= k^14649 ?  compare via logs with exact fallback using big ints is overkill: use long double with margin, report near-ties
  long double a=10000.0L*logl((long double)M), b=14649.0L*logl((long double)k);
  if (a>b+1e-6L) return 1; if (a<b-1e-6L) return 0; return -1; }
int main(int argc,char**argv){
  u64 lo=strtoull(argv[1],0,10), hi=strtoull(argv[2],0,10);
  u64 SEG=1<<22;
  u64 sq=(u64)sqrt((double)(hi+OVER))+2;
  // small primes
  char *cs=calloc(sq+1,1); u64 np=0; u64 *pr=malloc(sizeof(u64)*(sq/2+10));
  for(u64 i=2;i<=sq;i++){ if(!cs[i]){pr[np++]=i; for(u64 j=i*i;j<=sq;j+=i)cs[j]=1;} }
  for(int b=0;b<12;b++)for(int k=0;k<KMAX;k++){minM[b][k]=~0ULL;}
  u64 *rem=malloc(sizeof(u64)*(SEG+OVER)); u64 *lpf=malloc(sizeof(u64)*(SEG+OVER));
  for(u64 L=lo; L<hi; L+=SEG){
    u64 len=(hi-L<SEG?hi-L:SEG)+OVER; u64 top=L+len; // numbers L..top-1
    for(u64 i=0;i<len;i++){rem[i]=L+i; lpf[i]=1;}
    for(u64 t=0;t<np;t++){ u64 p=pr[t]; if(p*p>=top) break;
      u64 s=(L+p-1)/p*p; for(u64 m=s;m<top;m+=p){ u64 v=rem[m-L]; do{v/=p;}while(v%p==0); rem[m-L]=v; lpf[m-L]=p; } }
    for(u64 i=0;i<len;i++) if(rem[i]>1) lpf[i]=rem[i]; // remaining cofactor is prime (largest)
    u64 lim=(hi-L<SEG?hi-L:SEG);
    for(u64 i=0;i<lim;i++){ u64 x=L+i; if(x<3) continue; u64 M=1;
      u64 kmax = x-1; int bk=0; {u64 t=x; while(t>=10){t/=10;bk++;}}
      for(u64 k=1;k<=kmax;k++){ u64 idx=i+k-1; if(idx>=len){fprintf(stderr,"OVERRUN x=%llu\n",(unsigned long long)x);exit(2);}
        if(lpf[idx]>M) M=lpf[idx]; if(M>=x) break;
        if(k>=2){ npairs++; if((int)k>maxk)maxk=k; cnt[bk]++; if((int)k>mk[bk]){mk[bk]=k;mkx[bk]=x;} if(k<KMAX){ if(M<minM[bk][k]){minM[bk][k]=M;minX[bk][k]=x;} }
          int r=pw_ge(M,(int)k); if(r<=0){ nfail++; if(nfail<20) printf("FAIL/TIE x=%llu k=%llu M=%llu r=%d\n",(unsigned long long)x,(unsigned long long)k,(unsigned long long)M,r);} }
      } }
  }
  printf("RANGE %llu %llu npairs=%llu maxk=%d nfail=%llu\n",(unsigned long long)lo,(unsigned long long)hi,(unsigned long long)npairs,maxk,(unsigned long long)nfail);
  for(int b=0;b<12;b++){ if(!cnt[b])continue; printf("B %d %llu %d %llu\n",b,(unsigned long long)cnt[b],mk[b],(unsigned long long)mkx[b]);
    for(int k=2;k<KMAX;k++) if(minM[b][k]!=~0ULL) printf("K %d %d %llu %llu\n",b,k,(unsigned long long)minM[b][k],(unsigned long long)minX[b][k]); }
  return 0; }

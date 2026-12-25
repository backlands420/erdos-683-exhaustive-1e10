// A: prime-gap characterisation. For x<2x, a prime factor p>=x of x+j (j<x) forces x+j=p.
// So (x,k) nonautomatic <=> no prime in [x,x+k-1], i.e. 2<=k<=min(x-1, nextprime(x)-x).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#define LIM 100000000u
#define TOP (LIM+2000u)
int main(){
  uint32_t nb=TOP/2+1; uint8_t *c=calloc(nb,1); // c[i]=1 => 2i+1 composite
  for(uint64_t i=1;(2*i+1)*(2*i+1)<=TOP;i++) if(!c[i]){uint64_t p=2*i+1; for(uint64_t m=p*p;m<=TOP;m+=2*p) c[m/2]=1;}
  uint16_t *kmax=calloc(LIM,2);
  uint64_t N=0, dc[8]={0}; uint32_t dk[8]={0}, dx[8]={0};
  uint64_t h1=0,h2=0;
  uint32_t prev=3; // previous prime
  for(uint32_t q=5;q<=TOP;q+=2){ if(c[q/2]) continue;
    // primes prev<q ; also handle prime 2 (between 2 and 3 nothing)
    for(uint32_t x=prev+1;x<q && x<LIM;x++){
      uint32_t g=q-x, km=g<x-1?g:x-1; if(km<2) continue;
      kmax[x]=km; N+=km-1;
      int D=0; uint32_t t=x; while(t>=10){t/=10;D++;}
      dc[D]+=km-1; if(km>dk[D]||(km==dk[D]&&x<dx[D])){dk[D]=km;dx[D]=x;}
      h1+=(uint64_t)x*km; h2+=(uint64_t)km*km*(x%1000003u);
    }
    prev=q; if(q>=LIM+1000) break;
  }
  printf("A: N=%llu\n",(unsigned long long)N);
  uint32_t bk=0,bx=0; for(int D=0;D<8;D++){ printf("decade %d count %llu longest k %u at x=%u\n",D,(unsigned long long)dc[D],dk[D],dx[D]); if(dk[D]>bk){bk=dk[D];bx=dx[D];}}
  printf("overall longest k=%u smallest x=%u\n",bk,bx);
  printf("hash %llu %llu\n",(unsigned long long)h1,(unsigned long long)h2);
  FILE*f=fopen("kmax_A.bin","wb"); fwrite(kmax,2,LIM,f); fclose(f);
  return 0;}

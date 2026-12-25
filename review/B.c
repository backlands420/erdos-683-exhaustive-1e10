// B: direct definition. Sieve largest prime factor lpf(n) segment-wise; for each x extend k while lpf(x+k-1)<x.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>
#define LIM 100000000u
#define SEG (1u<<18)
#define OV 1024
#define MTHR 6000
typedef struct {uint32_t x,k,M; double r;} cand;
int main(){
  uint32_t np=0; static uint32_t pr[3000];
  { static char s[10200]; for(uint32_t i=2;i<10200;i++) if(!s[i]){pr[np++]=i; for(uint32_t m=i*i;m<10200;m+=i) s[m]=1;} }
  uint16_t *kmax=calloc(LIM,2);
  double lk[1100], lm[MTHR+1]; for(int i=1;i<1100;i++) lk[i]=log((double)i); for(int i=1;i<=MTHR;i++) lm[i]=log((double)i);
  uint64_t N=0, dc[8]={0}; uint32_t dk[8]={0}, dx[8]={0};
  uint32_t minM[61], minX[61]; for(int k=0;k<=60;k++){minM[k]=0xffffffffu;minX[k]=0;}
  double bestR=1e9,bestR10=1e9; uint32_t bx=0,bk=0,bM=0,bx10=0,bk10=0,bM10=0;
  cand *cands=malloc(sizeof(cand)*2000000); size_t nc=0;
  uint64_t h1=0,h2=0;
  uint32_t nseg=(LIM+SEG-1)/SEG;
  #pragma omp parallel
  {
    uint32_t *rem=malloc(4*(SEG+OV)); uint16_t *lp=malloc(2*(SEG+OV));
    uint64_t tN=0, tdc[8]={0}; uint32_t tdk[8]={0}, tdx[8]={0};
    uint32_t tminM[61], tminX[61]; for(int k=0;k<=60;k++){tminM[k]=0xffffffffu;tminX[k]=0;}
    double tbR=1e9,tbR10=1e9; uint32_t tbx=0,tbk=0,tbM=0,tbx10=0,tbk10=0,tbM10=0;
    uint64_t th1=0,th2=0;
    #pragma omp for schedule(dynamic,1)
    for(uint32_t s=0;s<nseg;s++){
      uint32_t L=s*SEG, R=L+SEG; if(R>LIM) R=LIM; uint32_t hi=R+OV, W=hi-L;
      for(uint32_t i=0;i<W;i++){rem[i]=L+i; lp[i]=0;}
      for(uint32_t pi=0;pi<np;pi++){ uint64_t p=pr[pi]; if(p*p>=hi) break;
        for(uint64_t pe=p; pe<hi; pe*=p){
          uint64_t m=((L+pe-1)/pe)*pe;
          if(pe==p){ for(;m<hi;m+=pe){rem[m-L]/=p; lp[m-L]=p;} }
          else for(;m<hi;m+=pe) rem[m-L]/=p;
        } }
      for(uint32_t x=(L<3?3:L);x<R;x++){
        uint32_t i=x-L, j=0, M=0; int D=0; {uint32_t t=x; while(t>=10){t/=10;D++;}}
        uint32_t cap=x-1; // k<=x-1
        uint32_t k=0;
        for(;;){
          if(i+j>=W){fprintf(stderr,"overflow at x=%u\n",x);exit(1);}
          uint32_t l=rem[i+j]>1?rem[i+j]:lp[i+j];
          if(l>=x) break;
          if(l>M) M=l;
          k=j+1; if(k>cap){k=cap;break;} // (cannot exceed)
          j++;
          if(k>=2){
            tN++;
            if(k<=60 && (M<tminM[k]||(M==tminM[k]&&x<tminX[k]))){tminM[k]=M;tminX[k]=x;}
            if(M<=MTHR){ double r=lm[M]/lk[k];
              if(r<tbR||(r==tbR&&x<tbx)){tbR=r;tbx=x;tbk=k;tbM=M;}
              if(x>=10&&(r<tbR10||(r==tbR10&&x<tbx10))){tbR10=r;tbx10=x;tbk10=k;tbM10=M;}
              if(r<1.4649+0.002){
                #pragma omp critical
                { if(nc<2000000){cands[nc].x=x;cands[nc].k=k;cands[nc].M=M;cands[nc].r=r;nc++;} }
              } }
          }
        }
        if(k>=2){ kmax[x]=k; tdc[D]+=k-1; if(k>tdk[D]||(k==tdk[D]&&x<tdx[D])){tdk[D]=k;tdx[D]=x;}
          th1+=(uint64_t)x*k; th2+=(uint64_t)k*k*(x%1000003u); }
      }
    }
    #pragma omp critical
    { N+=tN; h1+=th1; h2+=th2; for(int D=0;D<8;D++){dc[D]+=tdc[D]; if(tdk[D]>dk[D]||(tdk[D]==dk[D]&&tdk[D]&&tdx[D]<dx[D])){dk[D]=tdk[D];dx[D]=tdx[D];}}
      for(int k=2;k<=60;k++) if(tminM[k]<minM[k]||(tminM[k]==minM[k]&&tminX[k]<minX[k])){minM[k]=tminM[k];minX[k]=tminX[k];}
      if(tbR<bestR||(tbR==bestR&&tbx<bx)){bestR=tbR;bx=tbx;bk=tbk;bM=tbM;}
      if(tbR10<bestR10||(tbR10==bestR10&&tbx10<bx10)){bestR10=tbR10;bx10=tbx10;bk10=tbk10;bM10=tbM10;}
    }
    free(rem);free(lp);
  }
  printf("B: N=%llu\n",(unsigned long long)N);
  uint32_t ok=0,ox=0; for(int D=0;D<8;D++){ printf("decade %d count %llu longest k %u at x=%u\n",D,(unsigned long long)dc[D],dk[D],dx[D]); if(dk[D]>ok){ok=dk[D];ox=dx[D];}}
  printf("overall longest k=%u smallest x=%u\n",ok,ox);
  printf("hash %llu %llu\n",(unsigned long long)h1,(unsigned long long)h2);
  for(int k=2;k<=60;k++) printf("MIN k=%d M=%u x=%u\n",k,minM[k],minX[k]);
  printf("minratio all: x=%u k=%u M=%u r=%.12f\n",bx,bk,bM,bestR);
  printf("minratio x>=10: x=%u k=%u M=%u r=%.12f\n",bx10,bk10,bM10,bestR10);
  FILE*f=fopen("cands.txt","w"); for(size_t i=0;i<nc;i++) fprintf(f,"%u %u %u\n",cands[i].x,cands[i].k,cands[i].M); fclose(f);
  printf("ncands=%zu\n",nc);
  f=fopen("kmax_B.bin","wb"); fwrite(kmax,2,LIM,f); fclose(f);
  return 0;}

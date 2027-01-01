// Joint-knapsack bound for C4b's single-long-prime class, all triples, exact short part (primes<2^34, ord<=2m, multiplicity 1)
// per triple: sum_{p | X long, p<=H} f(p) G_S(H/p) <= min(L*rho_S, floor(L/lpmin)*vmax_S), L = M+1 - log2 S
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
#define BW 0.25
int m; double lH, lpmin; int NB;
static uint64_t pw(uint64_t b,int e,uint64_t mod){ unsigned __int128 r=1%mod, x=b%mod; while(e){ if(e&1) r=r*x%mod; x=x*x%mod; e>>=1;} return (uint64_t)r; }
int np=0; long long P[8000]; int ORD[8000]; uint64_t *TAB[8000];
typedef struct {uint64_t key; double rho, vmax; } ent;
ent *HT; size_t HS=1<<24; size_t used=0;
static int EXP[200];
static void compute(int *idx,int k,double *rho,double *vmax){
  static double h[1000]; double tot=1.0;
  for(int i=0;i<NB;i++) h[i]=0; h[0]=1.0;
  static double nh[1000];
  for(int j=0;j<k;j++){ double p=(double)P[idx[j]]; int e=EXP[j]; memcpy(nh,h,sizeof(double)*NB); double pe=1, tf=0;
    for(int r=1;r<=e;r++){ pe*=p; double fv=pe/((pe/p*(p-1))*(pe/p*(p-1))); tf+=fv; int sh=(int)floor(log2(pe)/BW); for(int i=NB-1;i>=sh;i--) nh[i]+=h[i-sh]*fv; }
    memcpy(h,nh,sizeof(double)*NB); tot*=1+tf; }
  // cum[i] = sum of bins whose upper edge <= (i)*BW  -> bins 0..i-1 ; bin index uses floor so s in bin k has log2 s in [k*BW,(k+1)*BW)
  static double cum[1001]; cum[0]=0; for(int i=0;i<NB;i++) cum[i+1]=cum[i]+h[i];
  double r=0,vm=0;
  for(double lp=floor(lpmin*4)/4; lp<lH; lp+=0.25){
    double l0=fmax(lp,lpmin); double pv=pow(2,l0);
    double lz=lH-(lp+0.25); // G(z) z=H/p >= 2^lz ; subtract bins with upper edge <= lz
    double G=tot; if(lz>0){int i=(int)floor(lz/BW); if(i>NB) i=NB; G-=cum[i];}
    double v=pv/((pv-1)*(pv-1))*G; if(v/l0>r) r=v/l0; if(v>vm) vm=v; }
  *rho=r; *vmax=vm;
}
int main(int argc,char**argv){ m=atoi(argv[1]); int K=argc>2?atoi(argv[2]):1; const char*pf=argc>3?argv[3]:"pf34.txt"; double H=pow(20.0*m,4); lH=log2(H); lpmin=log2(2.0*m+1);
  NB=(int)ceil((lH-log2(2.0*m))/BW)+8;
  FILE*f=fopen(pf,"r"); int n; long long p;
  while(fscanf(f,"%d %lld",&n,&p)==2){ if(n<=2*m && p>2){ P[np]=p; ORD[np]=n; TAB[np]=malloc(sizeof(uint64_t)*n); uint64_t x=1; for(int k=0;k<n;k++){TAB[np][k]=x; x=(x*2)%p;} np++; } }
  HT=calloc(HS,sizeof(ent));
  double RHS=(1.0/80)*(11.0/12)*(pow(m,3)/4e8-1.0/20000);
  double tot=0, totpat=0; long long cnt=0; int idx[200];
  double band[64]={0};
  for(int a=0;a<m;a++) for(int b=0;b<m;b++) for(int c=b;c<m;c++){
    if((a==b&&c==0)||(a==c&&b==0)) continue;
    if(K>1 && ((unsigned)(a*2654435761u ^ b*40503u ^ c*2246822519u)*2654435761u>>7)%K) continue;
    int M=a>b?a:b; if(c>M)M=c; double w=m-M; double mult=((b==c)?1:2)*K;
    int k=0; double ls=0; uint64_t key=1469598103934665603ULL;
    for(int i=0;i<np;i++){ int o=ORD[i]; long long pp=P[i];
      long long x=(1+ (long long)TAB[i][a%o] - (long long)TAB[i][b%o] - (long long)TAB[i][c%o])%pp; if(x<0)x+=pp;
      if(x==0){ int e=1; if(pp<(1LL<<31)){ unsigned __int128 q=(unsigned __int128)pp*pp; while(q<((unsigned __int128)1<<62)){ uint64_t Q=(uint64_t)q;
            unsigned __int128 v=(1+pw(2,a,Q)+2*(unsigned __int128)Q-pw(2,b,Q)-pw(2,c,Q))%Q; if(v) break; e++; q*=pp; } }
        EXP[k]=e; idx[k++]=i; ls+=e*log2((double)pp); key=(key^(i*64+e))*1099511628211ULL; } }
    double L=M+1-ls; if(L<lpmin) continue;
    if(k==0) continue; // S=1: no C4b single-long divisor (d=p>H impossible)
    size_t h=key&(HS-1); double rho,vmax;
    while(HT[h].key && HT[h].key!=key) h=(h+1)&(HS-1);
    if(HT[h].key==key){rho=HT[h].rho; vmax=HT[h].vmax;} else { compute(idx,k,&rho,&vmax); HT[h].key=key; HT[h].rho=rho; HT[h].vmax=vmax; used++; }
    double bnd=fmin(L*rho, floor(L/lpmin)*vmax);
    tot+=mult*w*bnd; cnt++;
    int bi=(int)floor(ls/4); if(bi>63)bi=63; band[bi]+=mult*w*bnd;
  }
  printf("m=%d short primes=%d distinct S=%zu  single-long joint bound /RHS = %.4f\n",m,np,used,tot/RHS);
  for(int i=0;i<64;i++) if(band[i]>0) printf("  log2 S in [%d,%d): %.4f\n",4*i,4*i+4,band[i]/RHS);
}

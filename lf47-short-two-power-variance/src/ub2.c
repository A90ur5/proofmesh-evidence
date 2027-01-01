// A7 sieve: rigorous lower bounds (up to float rounding) for zone1_comp and zone2_large_d, m in [MLO, MMAX].
// Finds, for every triple a, b<=c < MMAX with X = 1+2^a-2^b-2^c != 0, all primes p in the list dividing X
// (list = all odd primes < PLIM plus extra primes from a file), with exact multiplicity (GMP), then enumerates
// the divisors d <= H(MMAX) of the found part S of X.
//   zone1: sum over d | S, 65 <= d <= H(m), omega(d) >= 2, not (d <= m^4/10^7 and ord_d(2) >= m) of (d/phi d)^2
//   zone2: sum over d | S, d > H(m) of d/phi(d)^2  = F(S) - sum_{d | S, d <= H(m)} d/phi(d)^2   (float128)
// usage: sieve MLO MMAX PLIM extras.txt nthreads [dumpm dumpfile]
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <gmp.h>
#include <quadmath.h>
#include <omp.h>
typedef uint64_t u64; typedef unsigned __int128 u128; typedef __float128 q128;
static int MLO, MMAX, NM; static u64 *PR; static int NP;
static u64 Hm[2048]; static u64 Hmax; static int ord810[1024];
typedef struct { u64 *v; size_t n, cap; } vec;
static inline void vpush(vec*x,u64 y){ if(x->n==x->cap){ x->cap=x->cap?x->cap*2:1024; x->v=realloc(x->v,x->cap*8);} x->v[x->n++]=y; }
static int igcd(int a,int b){while(b){int t=a%b;a=b;b=t;}return a;}
static int cmp64(const void*a,const void*b){u64 x=*(const u64*)a,y=*(const u64*)b;return x<y?-1:x>y;}
// per-triple state for DFS
typedef struct { q128 fb[560]; int k; u64 p[160]; int e[160]; double gp[160]; q128 fpw[160][26]; int needF;
  double binG[64]; q128 binF[64]; double smallG[64]; u64 nodes; double est, est16; double lcap; double e2A, e2B; } tctx;
static double LP0, H0d, P0d;
static inline int mbin(u64 d){ if(d<=Hm[0]) return 0; int lo=0,hi=NM-1; while(lo<hi){int mid=(lo+hi)/2; if(d<=Hm[mid])hi=mid; else lo=mid+1;} return lo; }
static void dfs(tctx*T,int i,u64 d,int om,double g,q128 f){
  for(int ii=i; ii<T->k; ii++){
    u64 p=T->p[ii]; if(d>Hmax/p) break;
    u64 dd=d; double g2=g*T->gp[ii];
    for(int j=1;j<=T->e[ii];j++){
      if(dd>Hmax/p) break; dd*=p;
      int bn=mbin(dd); T->nodes++;
      q128 f2=0; if(T->needF){ f2=f*T->fpw[ii][j]; T->binF[bn]+=f2; { int fbn=(int)floor(8.0*log2((double)dd)-1e-6); if(fbn<0)fbn=0; if(fbn>559)fbn=559; T->fb[fbn]+=f2; }
        if(T->lcap>LP0){ double z=H0d/(double)dd; if(z>=P0d){ double fd=(double)f2; T->e2A+=fd; T->e2B+=fd/(z*log(z)); } } }
      { double z=H0d/(double)dd; if(z>P0d && T->lcap>LP0){ double lz=log(z); if(lz>T->lcap) lz=T->lcap; T->est+=g2*log(lz/LP0); double l16=LP0+log(16.0); T->est16+=g2*log((lz<l16?lz:l16)/LP0); } }
      if(om>=1 && dd>=65){
        if(dd>810) T->binG[bn]+=g2;
        else { for(int mi=0;mi<NM;mi++){ int m=MLO+mi; u64 m4=(u64)m*m*m*m; if(dd*10000000ULL>m4 || ord810[dd]<=m-1) T->smallG[mi]+=g2; } }
      }
      dfs(T,ii+1,dd,om+1,g2,f2);
    }
  }
}
int main(int argc,char**argv){
  MLO=atoi(argv[1]); MMAX=atoi(argv[2]); u64 PLIM=strtoull(argv[3],0,10); int nth=atoi(argv[5]);
  int dumpm=argc>6?atoi(argv[6]):0; FILE*fd=argc>7?fopen(argv[7],"w"):NULL;
  NM=MMAX-MLO+1; omp_set_num_threads(nth); P0d=(double)PLIM; LP0=log(P0d);
  for(int mi=0;mi<NM;mi++){ u64 t=20ULL*(MLO+mi); Hm[mi]=t*t*t*t; } { char*e=getenv("B5_H0M"); if(e){ u64 t=20ULL*(u64)atoi(e); for(int mi=0;mi<NM;mi++) Hm[mi]=t*t*t*t; fprintf(stderr,"block mode: H fixed to H(%s)\n",e);} } Hmax=Hm[NM-1]; H0d=(double)Hm[0];
  for(int d=3;d<=810;d+=2){ int o=1; u64 x=2%d; while(x!=1){x=x*2%d;o++;} ord810[d]=o; }
  // primes
  { char*s=calloc(PLIM+1,1); size_t cnt=0; for(u64 i=3;i<PLIM;i+=2) if(!s[i]){cnt++; for(u64 j=i*i;j<PLIM;j+=2*i)s[j]=1;}
    PR=malloc(8*(cnt+100000)); NP=0; for(u64 i=3;i<PLIM;i+=2) if(!s[i]) PR[NP++]=i; free(s);
    FILE*f=fopen(argv[4],"r"); if(f){ int n; unsigned long long p; int s0=NP; while(fscanf(f,"%d %llu",&n,&p)==2) if(p>=PLIM) PR[NP++]=p; fclose(f);
      qsort(PR+s0,NP-s0,8,cmp64); int w=s0; for(int i=s0;i<NP;i++) if(i==s0||PR[i]!=PR[i-1]) PR[w++]=PR[i]; NP=w; } }
  fprintf(stderr,"primes %d (max %llu) MLO %d MMAX %d Hmax %llu\n",NP,(unsigned long long)PR[NP-1],MLO,MMAX,(unsigned long long)Hmax);
  int R=MMAX; // exponents 0..R-1
  vec *bk=calloc((size_t)nth*R,sizeof(vec));
  double t0=omp_get_wtime();
  #pragma omp parallel
  { int tid=omp_get_thread_num(); u64 *r=malloc(8*R); u64 hk[4096]; uint16_t ha[4096]; u64 bm[1024];
    #pragma omp for schedule(dynamic,256)
    for(int pi=0;pi<NP;pi++){ u64 p=PR[pi]; int ord=0; r[0]=1%p;
      for(int a=1;a<R;a++){ r[a]=r[a-1]*2; if(r[a]>=p)r[a]-=p; if(!ord&&r[a]==1)ord=a; }
      int na=ord?ord:R; memset(hk,0,sizeof(hk)); memset(bm,0,sizeof(bm));
      for(int a=0;a<na;a++){ u64 v=r[a]; unsigned h=(unsigned)((v*0x9E3779B97F4A7C15ULL)>>52); while(hk[h]){h=(h+1)&4095;} hk[h]=v; ha[h]=a;
        bm[(v&0xFFFF)>>6]|=1ULL<<(v&63); }
      for(int c=0;c<R;c++){ vec*B=&bk[(size_t)tid*R+c]; u64 rc=r[c]-1;
        for(int b=0;b<=c;b++){ u64 t=r[b]+rc; t=(t>=p)?t-p:t;
          if(!((bm[(t&0xFFFF)>>6]>>(t&63))&1)) continue;
          if(t==0)continue;
          unsigned h=(unsigned)((t*0x9E3779B97F4A7C15ULL)>>52);
          while(hk[h]){ if(hk[h]==t){ int a0=ha[h]; for(int a=a0;a<R;a+=(ord?ord:R)){
                if((a==b&&c==0)||(a==c&&b==0)) continue;
                vpush(B,((u64)(a*1024+b)<<32)|(u64)pi); } break; } h=(h+1)&4095; }
        } }
    }
    free(r);
  }
  size_t tot=0; for(size_t i=0;i<(size_t)nth*R;i++) tot+=bk[i].n;
  fprintf(stderr,"phase1 done %.1fs, incidences %zu\n",omp_get_wtime()-t0,tot);
  long double *L1=calloc((size_t)nth*NM,sizeof(long double)),*L2=calloc((size_t)nth*NM,sizeof(long double)),*L3=calloc((size_t)nth*NM,sizeof(long double)),*L4=calloc((size_t)nth*NM,sizeof(long double)),*L5=calloc((size_t)nth*NM,sizeof(long double)),*L6=calloc((size_t)nth*NM,sizeof(long double));
  u64 *nodes=calloc(nth,8), *ntr=calloc(nth,8); double *E1=calloc(nth,8),*E16=calloc(nth,8),*E2=calloc(nth,8); u64 *ncof=calloc(nth,8),*ncofu=calloc(nth,8); mpz_t PL2; mpz_init_set_ui(PL2,(unsigned long)PLIM); mpz_mul(PL2,PL2,PL2);
  #pragma omp parallel
  { int tid=omp_get_thread_num(); tctx*T=malloc(sizeof(tctx)); tctx*TQ=malloc(sizeof(tctx)); mpz_t X,t,t2,Qz; mpz_init(X); mpz_init(t); mpz_init(t2); mpz_init(Qz);
    #pragma omp for schedule(dynamic,1)
    for(int c=R-1;c>=0;c--){ size_t n=0; for(int th=0;th<nth;th++) n+=bk[(size_t)th*R+c].n; if(!n) continue;
      u64*A=malloc(8*n); size_t o=0; for(int th=0;th<nth;th++){ vec*B=&bk[(size_t)th*R+c]; memcpy(A+o,B->v,8*B->n); o+=B->n; }
      qsort(A,n,8,cmp64);
      for(size_t s=0;s<n;){ size_t e=s; u64 key=A[s]>>32; while(e<n&&(A[e]>>32)==key)e++;
        int a=key/1024,b=key%1024; int M=a>c?a:c; int mult=(b<c)?2:1;
        mpz_set_ui(X,1); mpz_set_ui(t,1); mpz_mul_2exp(t,t,a); mpz_add(X,X,t);
        mpz_set_ui(t,1); mpz_mul_2exp(t,t,b); mpz_sub(X,X,t); mpz_set_ui(t,1); mpz_mul_2exp(t,t,c); mpz_sub(X,X,t); mpz_abs(X,X);
        if(mpz_sgn(X)==0){ fprintf(stderr,"zero X?\n"); exit(1);}
        T->k=0; long double S=1; q128 F=1; long double Cbig=0; q128 fCbig=0;
        for(size_t i=s;i<e;i++){ if(i>s&&A[i]==A[i-1])continue; u64 p=PR[A[i]&0xffffffffULL]; int ex=0;
          // p may exceed 32 bits: use mpz_t t
          mpz_set_ui(t,(unsigned long)p);
          while(mpz_divisible_p(X,t)){ mpz_divexact(X,X,t); ex++; }
          if(ex==0){ fprintf(stderr,"sieve error a=%d b=%d c=%d p=%llu\n",a,b,c,(unsigned long long)p); exit(1);}
          if(ex>24){ fprintf(stderr,"EXPONENT CAP HIT: upper bound invalid\n"); ex=24; } // cap (never hit in practice; lowers the bound only)
          if(T->k>=158){fprintf(stderr,"TOO MANY PRIMES\n"); exit(2);} int k=T->k++; T->p[k]=p; T->e[k]=ex; double gp=(double)p/(double)(p-1); T->gp[k]=gp*gp;
          q128 qp=(q128)p, g=(qp/(qp-1)); g=g*g; q128 pw=1, sm=1; for(int j=1;j<=ex;j++){ pw/=qp; T->fpw[k][j]=(j==1? g*pw : pw); sm+=g*pw; S*=p; }
          // fpw[k][j] is the factor from level j-1 to level j: level1 = g/p, further levels multiply by 1/p... fix below
          { q128 pinv=1/qp; T->fpw[k][1]=g*pinv; for(int j=2;j<=ex;j++) T->fpw[k][j]=g*powq(pinv,j); }
          F*=sm; }
        // remaining odd cofactor C: if 1 < C < PLIM^2 it is prime (all primes < PLIM were removed)
        T->lcap=-1; { mp_bitcnt_t z2=mpz_scan1(X,0); if(z2) mpz_tdiv_q_2exp(X,X,z2);
          if(mpz_cmp_ui(X,1)>0){
            if(mpz_cmp(X,PL2)<0){ ncof[tid]++;
              if(mpz_cmp_ui(X,(unsigned long)(Hmax/3))>0){ long ex3; double dm=mpz_get_d_2exp(&ex3,X); long double Cl=ldexpl((long double)dm,(int)ex3); Cbig=Cl; q128 qc=(q128)Cl; fCbig=qc/((qc-1)*(qc-1)); }
              if(mpz_cmp_ui(X,(unsigned long)(Hmax/3))<=0){ u64 p=mpz_get_ui(X); int k=T->k++; int pos=k; while(pos>0&&T->p[pos-1]>p){ T->p[pos]=T->p[pos-1]; T->e[pos]=T->e[pos-1]; T->gp[pos]=T->gp[pos-1]; memcpy(T->fpw[pos],T->fpw[pos-1],sizeof(T->fpw[0])); pos--; }
                T->p[pos]=p; T->e[pos]=1; double gp=(double)p/(double)(p-1); T->gp[pos]=gp*gp; q128 qp=(q128)p, g=(qp/(qp-1)); g=g*g; T->fpw[pos][1]=g/qp; F*=(1+g/qp); S*=p; ncofu[tid]++; }
            } else { long ex2; double dm=mpz_get_d_2exp(&ex2,X); T->lcap=log(dm)+ex2*0.6931471805599453-LP0; }
          } }
        // note: dfs multiplies parent f (before this prime) by fpw[k][j] = g/p^j  (absolute factor for level j)
        // pattern part: S_Q = gcd(S, Q), Q = lcm(2^g1-1, 2^g2-1, Q3)
        q128 FQ=1; { int g1=igcd(abs(a-b),c), g2=igcd(abs(a-c),b), g3=igcd(a,abs(b-c));
          mpz_set_ui(Qz,1); mpz_mul_2exp(Qz,Qz,g1); mpz_sub_ui(Qz,Qz,1); mpz_set_ui(t,1); mpz_mul_2exp(t,t,g2); mpz_sub_ui(t,t,1); mpz_lcm(Qz,Qz,t);
          if(g3>0 && ((a/g3)&1) && ((abs(b-c)/g3)&1)){ mpz_set_ui(t,1); mpz_mul_2exp(t,t,g3); mpz_add_ui(t,t,1); mpz_lcm(Qz,Qz,t); }
          TQ->k=0; long double SQ=1;
          for(int i=0;i<T->k;i++){ mpz_set_ui(t,(unsigned long)T->p[i]); int eq=0; mpz_set(t2,Qz);
            while(eq<T->e[i] && mpz_divisible_p(t2,t)){ mpz_divexact(t2,t2,t); eq++; }
            if(eq>0){ int k=TQ->k++; TQ->p[k]=T->p[i]; TQ->e[k]=eq; TQ->gp[k]=T->gp[i]; memcpy(TQ->fpw[k],T->fpw[i],sizeof(T->fpw[0]));
              q128 sm=1; for(int j=1;j<=eq;j++){ sm+=T->fpw[i][j]; SQ*=T->p[i]; } FQ*=sm; } }
          TQ->needF=(SQ>(long double)Hm[0]*0.999L); TQ->lcap=-1;
          for(int i=0;i<NM;i++){TQ->binG[i]=0;TQ->binF[i]=0;TQ->smallG[i]=0;} TQ->binF[0]=1; TQ->nodes=0; TQ->est=0; TQ->est16=0; TQ->e2A=0; TQ->e2B=0;
          if(TQ->needF) dfs(TQ,0,1,0,1.0,(q128)1); }
        T->needF=(S>(long double)Hm[0]*0.999L) || (T->lcap>LP0);
        for(int i=0;i<NM;i++){T->binG[i]=0;T->binF[i]=0;T->smallG[i]=0;} T->binF[0]=1; memset(T->fb,0,sizeof(T->fb)); T->fb[0]=1; T->nodes=0; T->est=0; T->est16=0; T->e2A=1; T->e2B=1/(H0d*log(H0d));
        dfs(T,0,1,0,1.0,(q128)1);
        double U1H=0, U2=0, Lc=0; int haveU=0;
        if(T->lcap>LP0){ haveU=1; Lc=(T->lcap+LP0)/0.6931471805599453 + 1e-6; // log2 C
          double lH0=log2((double)Hm[0]); double lP=LP0/0.6931471805599453;
          // TB(b) = sum of fb over bins >= b ; computed from the top: total F
          static __thread q128 TB[561]; q128 acc=0; for(int b=559;b>=0;b--){ acc+=T->fb[b]; TB[b]=acc; }
          q128 Fall=F; // includes divisors beyond Hmax
          // divisors above the binned range are in F but not fb: add (F - TB[0]) to every TB
          q128 extra=Fall-TB[0]; if(extra<0) extra=0;
          double best=(double)Fall/lH0; // case q > H
          int bmaxAll=(int)ceil(8.0*(log2((double)Hmax)-lP))+1; if(bmaxAll>558) bmaxAll=558;
          static __thread double Pm[600]; double run=best;
          for(int b=0;b<=bmaxAll;b++){ int bb=b>0?b-1:0; double tb=(double)(TB[bb]+extra); double den=lH0-(b+1)/8.0; if(den<1) den=1;
            double v=pow(2.0,(b+1)/8.0)*tb/den; if(v>run) run=v; Pm[b]=run; }
          // per m we need max over b <= bmax(m) = floor(8*log2(H_m/PLIM)); store per-m below
          double r=floor(Lc/lP); double eps=3.0/P0d; double x=(1+eps)/P0d;
          U2=(r>=2)? (double)Fall*r*(r-1)/2*x*x*(1+1e-6) : 0;
          for(int mi=0;mi<NM;mi++){ int m=MLO+mi; if(m<=M) continue; double w=(double)(m-M)*mult; double H=(double)Hm[mi];
            int bm=(int)floor(8.0*(log2(H)-lP))+1; if(bm<0) bm=0; if(bm>bmaxAll) bm=bmaxAll;
            double rhoH=Pm[bm]; double U1=(1+eps)*Lc*rhoH/H;
            L5[(size_t)tid*NM+mi]+=w*U1; L6[(size_t)tid*NM+mi]+=w*U2; } }
        nodes[tid]+=T->nodes; ntr[tid]++; if(M<MLO){ E1[tid]+=(double)(MLO-M)*mult*T->est; E16[tid]+=(double)(MLO-M)*mult*T->est16;
          if(T->lcap>LP0){ double Fd=(double)F; double U=exp(T->lcap); double e2=T->e2B+(Fd-T->e2A)/(P0d*LP0); if(U>P0d) e2-=Fd/(U*log(U)); if(e2>0) E2[tid]+=(double)(MLO-M)*mult*e2; } }
        double cg=0; q128 cf=0, cfQ=0;
        for(int mi=0;mi<NM;mi++){ int m=MLO+mi; cg+=T->binG[mi]; cf+=T->binF[mi];
          if(m<=M){ cfQ+=TQ->binF[mi]; continue; } double w=(double)(m-M)*mult;
          double G=cg+T->smallG[mi]; L1[(size_t)tid*NM+mi]+=w*G;
          cfQ+=TQ->binF[mi];
          if(TQ->needF && m>M){ q128 tq=FQ-cfQ; double tp=(double)tq; if(tp>0) L3[(size_t)tid*NM+mi]+=(double)(m-M)*mult*tp; }
          double tail=0; if(T->needF){ q128 tq=F-cf; tail=(double)tq; if(tail<0)tail=0; }
          if(Cbig>0 && m>M){ q128 tq=fCbig*(F-((Cbig<=(long double)Hm[mi])?(q128)1:(q128)0)); L4[(size_t)tid*NM+mi]+=(double)(m-M)*mult*(double)tq; }
          if(Cbig>0){ q128 tq=fCbig*(F-((Cbig<=(long double)Hm[mi])?(q128)1:(q128)0)); tail+=(double)tq; }
          L2[(size_t)tid*NM+mi]+=w*tail;
          if(fd && m==dumpm && (G>0||tail>0)){
            #pragma omp critical
            fprintf(fd,"%d %d %d %d %.17g %.17g\n",a,b,c,(int)w,G,tail); }
        }
        s=e; }
      free(A);
    }
    mpz_clear(X); mpz_clear(t); free(T);
  }
  u64 nn=0,nt=0,nc=0,ncu=0; for(int i=0;i<nth;i++){nn+=nodes[i];nt+=ntr[i];nc+=ncof[i];ncu+=ncofu[i];}
  fprintf(stderr,"prime cofactors: %llu (used, <= Hmax/3: %llu)\n",(unsigned long long)nc,(unsigned long long)ncu);
  fprintf(stderr,"phase2 done %.1fs, triples with hits %llu, divisor nodes %llu\n",omp_get_wtime()-t0,(unsigned long long)nt,(unsigned long long)nn);
  { double e1=0,e16=0; for(int i=0;i<nth;i++){e1+=E1[i];e16+=E16[i];} double pot=(11.0/12)*((double)MLO*MLO*MLO/4e8-1.0/20000); double r1=H0d/64*pot;
    { double e2=0; for(int i=0;i<nth;i++) e2+=E2[i]; printf("EST2 m=%d zone2 expected extra from unsieved primes (random model): %.6e (%.5f of rhs)\n",MLO,e2,e2/(pot/80)); }
    printf("EST m=%d zone1 expected extra from unsieved primes (random model): all q>PLIM: %.6e (%.5f of rhs); PLIM<q<=16*PLIM: %.6e (%.5f of rhs)\n",MLO,e1,e1/r1,e16,e16/r1); }
  for(int mi=0;mi<NM;mi++){ int m=MLO+mi; long double a1=0,a2=0; for(int i=0;i<nth;i++){a1+=L1[(size_t)i*NM+mi];a2+=L2[(size_t)i*NM+mi];}
    double pot=(11.0/12)*((double)m*m*m/4e8-1.0/20000); double H=(double)Hm[mi];
    double r1=H/64*pot, r2=pot/80;
    long double a3=0,a4=0,a5=0,a6=0; for(int i=0;i<nth;i++){a3+=L3[(size_t)i*NM+mi];a4+=L4[(size_t)i*NM+mi];a5+=L5[(size_t)i*NM+mi];a6+=L6[(size_t)i*NM+mi];}
    // global term for triples with no sieve hit (applied to ALL triples: overcount)
    long double g1=0,g2=0; { double lH0=log2((double)Hm[0]); double lP=LP0/0.6931471805599453; double eps=3.0/P0d, x=(1+eps)/P0d;
      for(int M=0;M<m;M++){ double cnt=3.0*M*M+3.0*M+1; double w=m-M; double rhoH=pow(2.0,1.0/8)/(lH0-0.125); if(1.0/lH0>rhoH) rhoH=1.0/lH0;
        g1+=cnt*w*(1+eps)*(M+1)*rhoH/H; double r=floor((M+1)/lP); g2+=cnt*w*(r>=2? r*(r-1)/2*x*x*(1+1e-6):0); } }
    long double UB=a2+a5+a6+g1+g2;
    printf("%d Z1 lhs>=%.9Le rhs=%.9e ratio=%.5Lf | Z2 lhs>=%.9Le rhs=%.9e ratio=%.5Lf | Z2 pattern(d|Q) %.5Lf  bigprime-anchored %.5Lf  other %.5Lf || UPPER: sieved %.5Lf + U1 %.5Lf + U2 %.6Lf + nohit %.5Lf/%.6Lf = %.5Lf of rhs\n",m,a1,r1,a1/r1,a2,r2,a2/r2,a3/r2,a4/r2,(a2-a3-a4)/r2,a2/r2,a5/r2,a6/r2,g1/r2,g2/r2,UB/r2); }
  if(fd)fclose(fd);
  return 0; }

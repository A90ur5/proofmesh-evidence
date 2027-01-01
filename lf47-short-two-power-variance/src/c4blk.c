// c4blk.c: block upper bounds for the two halves of zone2's child C4 (split S3), floating point.
// Derived from c4/c4s.c (per-m C4 split sieve) and B5's ub2.c worst-case cofactor terms.
//
// usage: H0M=m0 c4blk m1 PLIM extras.txt nthreads
//   extras.txt: lines "n p" (p prime < 2^62; added to the sieve list if p >= PLIM; n is ignored).
//
// For every m in [m0, m1] the left sides of C4a and C4b at m are bounded by sums over the triples of m1:
//   range a,b,c < m1, weight m1 - max(a,b,c), divisor threshold d > H0 = H(m0), prime cutoff p <= H1 = H(m1),
//   C4a: all primes of d of order <= K1 = min(2 m1, 1024), d not dividing Q  (C4a set at m is contained: K(m) <= K1)
//   C4b: some prime of d of order >  K0 = min(2 m0, 1024)                    (C4b set at m is contained: K(m) >= K0)
//   d <= D and d <= B are dropped (over-count). The right side at m is >= rhs(m0) = pot(m0)/80.
// Per triple: S = sieved part of the odd part of X (all list primes; plus the cofactor if it is < PLIM^2, then prime).
//   C4a_t = m_up(S3hi) - m_lo(QP)    S3hi = primes of S of order <= K1, QP = gcd(S, Q) (Q capped at g < 256)
//   C4b_t = m_up(A)    - m_lo(S3lo)  A = all primes <= H1 of S, S3lo = primes of order <= K0
//   m(N) = sum_{d | N, d > H0} f(d), f(d) = d/phi(d)^2. Exact DFS if N has < DPTH divisors, otherwise a binned
//   log-histogram: ceil-binned (m_up, an upper bound) or floor-binned (m_lo, a lower bound).
// Unsieved cofactor C >= PLIM^2 (all its primes > PLIM are outside the list, hence of order > K1 >= K0 when the list
// holds every short prime <= H1; so every divisor through them is in the C4b set and none in C4a):
//   U1 = one unsieved prime q <= H1 times a sieved divisor (B5's knapsack, bins of y = H0/q; q in (H0, H1] uses F/log2 H0)
//   U2 = two or more unsieved prime factors (counted with multiplicity), F * sum_{j>=2} C(r,j) x^j
//   G2 = the same for every triple (no-hit triples), r = floor((M+1)/log2 PLIM).  Single primes d = q are never in C4
//        at any m (q <= H(m) < d is impossible), so no single-prime no-hit term is needed.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <gmp.h>
#include <quadmath.h>
#include <omp.h>
typedef uint64_t u64; typedef __float128 q128;
static int m1, m0, KMAX, K0, K1; static u64 *PR; static int NP; static unsigned short *ORD;
static u64 H, H1; static double Hd, lH2, P0d, lP2;
typedef struct { u64 *v; size_t n, cap; } vec;
static inline void vpush(vec*x,u64 y){ if(x->n==x->cap){ x->cap=x->cap?x->cap*2:1024; x->v=realloc(x->v,x->cap*8);} x->v[x->n++]=y; }
static int igcd(int a,int b){while(b){int t=a%b;a=b;b=t;}return a;}
static int cmp64(const void*a,const void*b){u64 x=*(const u64*)a,y=*(const u64*)b;return x<y?-1:x>y;}
#define MAXK 160
typedef struct { int k; u64 p[MAXK]; int e[MAXK]; int ord[MAXK]; q128 fpw[MAXK][26]; } plist;
typedef struct { q128 le; q128 fb[600]; int dofb; u64 nodes; } dctx;
// sum_{j>=2} C(r,j) x^j  (no cancellation)
static double tail2(double r,double x){ double s=0,t=1; for(int j=1;j<=(int)r;j++){ t*=(r-j+1)/j*x; if(j>=2) s+=t; if(t<1e-300) break; } return s; }
static void dfs(const plist*L, dctx*C, int i, u64 d, q128 f){
  for(int ii=i; ii<L->k; ii++){ u64 p=L->p[ii]; if(d>H/p) break; u64 dd=d;
    for(int j=1;j<=L->e[ii];j++){ if(dd>H/p) break; dd*=p; q128 f2=f*L->fpw[ii][j]; C->le+=f2; C->nodes++;
      if(C->dofb){ int b=(int)floor(8.0*log2((double)dd)-1e-6); if(b<0)b=0; if(b>599)b=599; C->fb[b]+=f2; }
      dfs(L,C,ii+1,dd,f2); } } }
static q128 Ffull(const plist*L){ q128 F=1; for(int i=0;i<L->k;i++){ q128 s=1; for(int j=1;j<=L->e[i];j++) s+=L->fpw[i][j]; F*=s; } return F; }
static long double prodl(const plist*L){ long double s=1; for(int i=0;i<L->k;i++) for(int j=0;j<L->e[i];j++) s*=(long double)L->p[i]; return s; }
// product <= H for sure (relative margin 1e-12 against rounding of the long double product)
static int small_prod(const plist*L){ return prodl(L) <= (long double)H*(1.0L-1e-12L); }
static void setp(plist*L,int k,u64 p,int e,int ord){ L->p[k]=p; L->e[k]=e; L->ord[k]=ord; q128 qp=(q128)p, g=qp/(qp-1); g=g*g; q128 pinv=1/qp, pw=1;
  for(int j=1;j<=e && j<26;j++){ pw*=pinv; L->fpw[k][j]=g*pw; } }
static q128 mgt(const plist*L, dctx*C){ C->le=1; C->dofb=0; if(small_prod(L)) return 0; dfs(L,C,0,1,(q128)1); q128 r=Ffull(L)-C->le; return r>0?r:0; }

#define BPB 2048
static int NBHf, NBHc; static double DPTH=4194304.0;
static double ndiv(const plist*L){ double t=1; for(int i=0;i<L->k;i++) t*=(L->e[i]+1); return t; }
// Binned log-histogram of f over divisors. up=0: floor bins (bin <= true log*BPB); every d <= H lands in a kept bin, so
// the kept mass le >= mass{d <= H} and F - le is a LOWER bound of m.  up=1: ceil bins (bin >= true log*BPB); kept bins
// are <= lH2*BPB - 1e-6, so every kept d is <= H, le <= mass{d <= H} and F - le is an UPPER bound of m.
static void dp_hist(const plist*L, q128*h, int up, int NB){ memset(h,0,sizeof(q128)*NB); h[0]=1;
  for(int i=0;i<L->k;i++){ int off[26]; double lp=log2((double)L->p[i]);
    for(int j=1;j<=L->e[i];j++) off[j]= up ? (int)ceil(j*lp*BPB+1e-6) : (int)floor(j*lp*BPB-1e-6);
    for(int b=NB-1;b>=0;b--){ q128 v=h[b]; if(v==0) continue; for(int j=1;j<=L->e[i];j++){ int t=b+off[j]; if(t>=NB) break; h[t]+=v*L->fpw[i][j]; } } } }
static __thread q128 *HB=0;
static q128 mgt2(const plist*L, dctx*C, int up){ if(small_prod(L)) return 0;
  if(ndiv(L)<DPTH) return mgt(L,C);
  if(!HB) HB=malloc(sizeof(q128)*NBHf); int NB=up?NBHc:NBHf; dp_hist(L,HB,up,NB); q128 le=0; for(int b=0;b<NB;b++) le+=HB[b]; q128 r=Ffull(L)-le; return r>0?r:0; }
static int ordp(u64 p){ u64 x=1; for(int k=1;k<=KMAX;k++){ x<<=1; if(x>=p) x-=p; if(x==1) return k; } return 0; }
#define NL 12
typedef struct { volatile int ok; q128 mA,mlo,mhi; double U1,U2; } dcache;
static dcache *DC;
static void cp(plist*D,const plist*S,int i,int e){ memcpy(&D->fpw[D->k],&S->fpw[i],sizeof(S->fpw[0])); D->p[D->k]=S->p[i]; D->e[D->k]=e; D->ord[D->k]=S->ord[i]; D->k++; }
int main(int argc,char**argv){
  if(argc<5){ fprintf(stderr,"usage: H0M=m0 c4blk m1 PLIM extras nthreads\n"); return 1; }
  m1=atoi(argv[1]); u64 PLIM=strtoull(argv[2],0,10); int nth=atoi(argv[4]);
  m0=getenv("H0M")?atoi(getenv("H0M")):m1; if(m0>m1||m0<1){ fprintf(stderr,"bad H0M\n"); return 1; }
  omp_set_num_threads(nth); KMAX=2*m1>511?2*m1:511; K0=2*m0<1024?2*m0:1024; K1=2*m1<1024?2*m1:1024;
  P0d=(double)PLIM; lP2=log2(P0d);
  { u64 t=20ULL*m0; H=t*t*t*t; t=20ULL*m1; H1=t*t*t*t; } Hd=(double)H; lH2=log2(Hd);
  NBHf=(int)floor(lH2*BPB)+1; NBHc=(int)floor(lH2*BPB-1e-6)+1; if(getenv("DPTH")) DPTH=atof(getenv("DPTH"));
  { char*s=calloc(PLIM+1,1); size_t cnt=0; for(u64 i=3;i<PLIM;i+=2) if(!s[i]){cnt++; for(u64 j=i*i;j<PLIM;j+=2*i)s[j]=1;}
    PR=malloc(8*(cnt+400000)); NP=0; for(u64 i=3;i<PLIM;i+=2) if(!s[i]) PR[NP++]=i; free(s);
    FILE*f=fopen(argv[3],"r"); if(!f){ fprintf(stderr,"no extras file\n"); return 1; }
    { int n; unsigned long long p; int s0=NP; while(fscanf(f,"%d %llu",&n,&p)==2) if(p>=PLIM && NP<(int)cnt+399999) PR[NP++]=p; fclose(f);
      qsort(PR+s0,NP-s0,8,cmp64); int w=s0; for(int i=s0;i<NP;i++) if(i==s0||PR[i]!=PR[i-1]) PR[w++]=PR[i]; NP=w; } }
  ORD=calloc(NP,2); DC=calloc(1100,sizeof(dcache));
  #pragma omp parallel for schedule(dynamic,4096)
  for(int i=0;i<NP;i++) ORD[i]=(unsigned short)ordp(PR[i]);
  fprintf(stderr,"block m0 %d m1 %d H0 %llu (2^%.3f) H1 %llu K0 %d K1 %d primes %d (max %llu) KMAX %d\n",m0,m1,(unsigned long long)H,lH2,(unsigned long long)H1,K0,K1,NP,(unsigned long long)PR[NP-1],KMAX);
  int R=m1; vec *bk=calloc((size_t)nth*R,sizeof(vec)); double t0=omp_get_wtime();
  #pragma omp parallel
  { int tid=omp_get_thread_num(); u64 *r=malloc(8*R); u64 hk[4096]; uint16_t ha[4096]; u64 bm[1024];
    #pragma omp for schedule(dynamic,256)
    for(int pi=0;pi<NP;pi++){ u64 p=PR[pi]; int ord=0; r[0]=1%p;
      for(int a=1;a<R;a++){ r[a]=r[a-1]*2; if(r[a]>=p)r[a]-=p; if(!ord&&r[a]==1)ord=a; }
      int na=ord?ord:R; memset(hk,0,sizeof(hk)); memset(bm,0,sizeof(bm));
      for(int a=0;a<na;a++){ u64 v=r[a]; unsigned h=(unsigned)((v*0x9E3779B97F4A7C15ULL)>>52); while(hk[h]){h=(h+1)&4095;} hk[h]=v; ha[h]=a; bm[(v&0xFFFF)>>6]|=1ULL<<(v&63); }
      for(int c=0;c<R;c++){ vec*B=&bk[(size_t)tid*R+c]; u64 rc=r[c]-1;
        for(int b=0;b<=c;b++){ u64 t=r[b]+rc; t=(t>=p)?t-p:t;
          if(!((bm[(t&0xFFFF)>>6]>>(t&63))&1)) continue; if(t==0)continue;
          unsigned h=(unsigned)((t*0x9E3779B97F4A7C15ULL)>>52);
          while(hk[h]){ if(hk[h]==t){ int a0=ha[h]; for(int a=a0;a<R;a+=na){ if((a==b&&c==0)||(a==c&&b==0)) continue;
                vpush(B,((u64)(a*1024+b)<<32)|(u64)pi); } break; } h=(h+1)&4095; } } } }
    free(r); }
  size_t tot=0; for(size_t i=0;i<(size_t)nth*R;i++) tot+=bk[i].n;
  fprintf(stderr,"phase1 done %.1fs, incidences %zu\n",omp_get_wtime()-t0,tot);
  long double *L=calloc((size_t)nth*NL,sizeof(long double)); u64 *nodes=calloc(nth,8),*ntr=calloc(nth,8),*capt=calloc(nth,8),*ndp=calloc(nth,8); int maxk=0;
  #pragma omp parallel
  { int tid=omp_get_thread_num(); plist *A=malloc(sizeof(plist)),*Slo=malloc(sizeof(plist)),*Shi=malloc(sizeof(plist)),*QP=malloc(sizeof(plist)); dctx*C=malloc(sizeof(dctx));
    mpz_t X,t,Qz; mpz_init(X); mpz_init(t); mpz_init(Qz); long double *Lt=L+(size_t)tid*NL;
    #pragma omp for schedule(dynamic,1)
    for(int c=R-1;c>=0;c--){ size_t n=0; for(int th=0;th<nth;th++) n+=bk[(size_t)th*R+c].n; if(!n) continue;
      u64*AA=malloc(8*n); size_t o=0; for(int th=0;th<nth;th++){ vec*B=&bk[(size_t)th*R+c]; memcpy(AA+o,B->v,8*B->n); o+=B->n; free(B->v); B->v=0; }
      qsort(AA,n,8,cmp64);
      for(size_t s=0;s<n;){ size_t e=s; u64 key=AA[s]>>32; while(e<n&&(AA[e]>>32)==key)e++;
        int a=key/1024,b=key%1024; int M=a>c?a:c; double w=(double)(m1-M)*((b<c)?2:1);
        mpz_set_ui(X,1); mpz_set_ui(t,1); mpz_mul_2exp(t,t,a); mpz_add(X,X,t);
        mpz_set_ui(t,1); mpz_mul_2exp(t,t,b); mpz_sub(X,X,t); mpz_set_ui(t,1); mpz_mul_2exp(t,t,c); mpz_sub(X,X,t); mpz_abs(X,X);
        if(mpz_sgn(X)==0){ fprintf(stderr,"zero X?\n"); exit(1);}
        A->k=0;
        for(size_t i=s;i<e;i++){ if(i>s&&AA[i]==AA[i-1])continue; u64 pi=AA[i]&0xffffffffULL; u64 p=PR[pi]; int ex=0; mpz_set_ui(t,(unsigned long)p);
          while(mpz_divisible_p(X,t)){ mpz_divexact(X,X,t); ex++; }
          if(ex==0){ fprintf(stderr,"sieve error a=%d b=%d c=%d p=%llu\n",a,b,c,(unsigned long long)p); exit(1);}
          if(ex>24){ capt[tid]++; ex=24; }
          if(p>H1) continue; // primes above H1: never allowed in C4 at any m of the block
          if(A->k>=MAXK-1){ fprintf(stderr,"TOO MANY PRIMES\n"); exit(2);} setp(A,A->k++,p,ex,ORD[pi]); }
        { mp_bitcnt_t z2=mpz_scan1(X,0); if(z2) mpz_tdiv_q_2exp(X,X,z2); }
        int unk=0; double lU=0;
        if(mpz_cmp_ui(X,1)>0){ mpz_set_ui(t,(unsigned long)PLIM); mpz_mul(t,t,t);
          if(mpz_cmp(X,t)<0){ u64 q=mpz_get_ui(X); if(q<=H1){ int pos=A->k++; while(pos>0&&A->p[pos-1]>q){ A->p[pos]=A->p[pos-1]; A->e[pos]=A->e[pos-1]; A->ord[pos]=A->ord[pos-1]; memcpy(A->fpw[pos],A->fpw[pos-1],sizeof(A->fpw[0])); pos--; }
                setp(A,pos,q,1,ordp(q)); } }
          else { unk=1; long ex2; double dm=mpz_get_d_2exp(&ex2,X); lU=log2(dm)+ex2; } }
        if(A->k>maxk){
          #pragma omp critical
          { if(A->k>maxk) maxk=A->k; } }
        int g1=igcd(abs(a-b),c), g2=igcd(abs(a-c),b), g3=igcd(a,abs(b-c));
        mpz_set_ui(Qz,1); if(g1<256){ mpz_mul_2exp(Qz,Qz,g1); mpz_sub_ui(Qz,Qz,1); }
        if(g2<256){ mpz_set_ui(t,1); mpz_mul_2exp(t,t,g2); mpz_sub_ui(t,t,1); mpz_lcm(Qz,Qz,t); }
        if(g3>0 && g3<256 && ((a/g3)&1) && ((abs(b-c)/g3)&1)){ mpz_set_ui(t,1); mpz_mul_2exp(t,t,g3); mpz_add_ui(t,t,1); mpz_lcm(Qz,Qz,t); }
        Slo->k=0; Shi->k=0; QP->k=0;
        for(int i=0;i<A->k;i++){ int od=A->ord[i];
          if(od>=1 && od<=K0) cp(Slo,A,i,A->e[i]);
          if(od>=1 && od<=K1) cp(Shi,A,i,A->e[i]);
          if(mpz_sgn(Qz)!=0){ int eq=0; mpz_set_ui(t,(unsigned long)A->p[i]); while(eq<A->e[i] && mpz_divisible_p(Qz,t)){ mpz_divexact(Qz,Qz,t); eq++; }
            if(eq>0){ if(K0>=512 && !(od>=1&&od<=K0)){ fprintf(stderr,"Q prime not short? p=%llu\n",(unsigned long long)A->p[i]); exit(3);} if(od>=1&&od<=K1) cp(QP,A,i,eq); } } } // QP = gcd(S,Q) restricted to primes of S3hi (all of it when K0 >= 512)
        q128 mQ=mgt2(QP,C,0);
        int degen=(a==b)||(a==c)||(b==0)||(c==0);
        int dn=-1; if(degen){ if(a==b) dn=c; else if(a==c) dn=b; else dn=abs(a-c); }
        q128 mlo,mhi,FA=Ffull(A),mA=0; double U1=0,U2=0;
        if(dn>=0 && DC[dn].ok){ mlo=DC[dn].mlo; mhi=DC[dn].mhi; mA=DC[dn].mA; U1=DC[dn].U1; U2=DC[dn].U2; goto have; }
        mlo=mgt2(Slo,C,0); mhi=mgt2(Shi,C,1);
        if(!small_prod(A) || unk){
          C->le=1; C->dofb=unk; C->nodes=0;
          if(unk){ memset(C->fb,0,sizeof(C->fb)); C->fb[0]=1; }
          if(ndiv(A)<DPTH){ dfs(A,C,0,1,(q128)1); nodes[tid]+=C->nodes; }
          else { ndp[tid]++; if(!HB) HB=malloc(sizeof(q128)*NBHf); dp_hist(A,HB,1,NBHc); C->le=0;
            for(int bb=0;bb<NBHc;bb++){ q128 v=HB[bb]; if(v==0) continue; C->le+=v;
              if(unk && bb>0){ int fb8=(int)floor(bb*8.0/BPB); if(fb8>599) fb8=599; C->fb[fb8]+=v; } } }
          mA=FA-C->le; if(mA<0) mA=0;
          if(unk){
            double rest=(double)mA; // divisors > H0 (upper bound of their mass)
            double eps=3.0/P0d; q128 acc=rest>0?(q128)rest:0; static __thread q128 TB[601];
            for(int bb=599;bb>=0;bb--){ acc+=C->fb[bb]; TB[bb]=acc; }
            int bmx=(int)floor(8.0*(lH2-lP2))+1; if(bmx>599) bmx=599; double run=0;
            for(int bb=0;bb<=bmx;bb++){ double den=lH2-(bb+1)/8.0; if(den<1) den=1; double v=exp2((bb+1)/8.0)*(double)TB[bb>0?bb-1:0]/den; if(v>run) run=v; }
            if(H1>H){ double v=(double)FA*(1+1e-12)/lH2; if(v>run) run=v; } // q in (H0, H1]: f(q) T <= (1+eps) F/H0, log2 q > log2 H0
            U1=(1+eps)*(lU+1e-6)*run/Hd;
            double rr=floor((lU+1e-6)/lP2); double x=(1+eps)/P0d;
            if(rr>=2){ double sx=tail2(rr,x); U2=(double)FA*sx*(1+1e-6); }
          } }
        else { mA=0; }
        if(dn>=0){ DC[dn].mlo=mlo; DC[dn].mhi=mhi; DC[dn].mA=mA; DC[dn].U1=U1; DC[dn].U2=U2; __sync_synchronize(); DC[dn].ok=1; }
        have:;
        q128 ca=mhi-mQ, cb=mA-mlo; if(ca<0) ca=0; if(cb<0) cb=0;
        Lt[0]+=w*(double)mA; Lt[1]+=w*(double)mQ; Lt[2]+=w*(double)ca; Lt[3]+=w*(double)cb; Lt[4]+=w*U1; Lt[5]+=w*U2;
        if(degen){ Lt[6]+=w*(double)ca; Lt[7]+=w*(double)cb; }
        ntr[tid]++;
        s=e; }
      free(AA); } }
  u64 nn=0,nt=0,ncap=0,nd=0; for(int i=0;i<nth;i++){nn+=nodes[i];nt+=ntr[i];ncap+=capt[i];nd+=ndp[i];}
  long double S[NL]={0}; for(int i=0;i<nth;i++) for(int j=0;j<NL;j++) S[j]+=L[(size_t)i*NL+j];
  long double G2=0; { double x=(1+3.0/P0d)/P0d; for(int M=0;M<m1;M++){ double cnt=3.0*M*M+3.0*M+1; double rr=floor((M+1)/lP2); if(rr>=2) G2+=cnt*(m1-M)*tail2(rr,x)*(1+1e-6); } }
  double pot0=(11.0/12)*((double)m0*m0*m0/4e8-1.0/20000), rhs0=pot0/80;
  fprintf(stderr,"phase2 done %.1fs triples-with-hits %llu nodes %llu dp-sets %llu maxk %d expcap %llu\n",omp_get_wtime()-t0,(unsigned long long)nt,(unsigned long long)nn,(unsigned long long)nd,maxk,(unsigned long long)ncap);
  long double ub_a=S[2], ub_b=S[3]+S[4]+S[5]+G2;
  printf("block m0=%d m1=%d K0=%d K1=%d PLIM=%llu NP=%d rhs(m0)=%.9e   (values: fractions of rhs(m0))\n",m0,m1,K0,K1,(unsigned long long)PLIM,NP,rhs0);
  printf("sieved: A=%.6Lf  QP=%.6Lf  C4a=%.6Lf  C4b_sieved=%.6Lf  (degenerate lines: C4a %.6Lf C4b %.6Lf)\n",S[0]/rhs0,S[1]/rhs0,S[2]/rhs0,S[3]/rhs0,S[6]/rhs0,S[7]/rhs0);
  printf("unsieved (all to C4b): U1=%.6Lf U2=%.6Lf G2=%.6Lf\n",S[4]/rhs0,S[5]/rhs0,G2/rhs0);
  printf("UPPER C4a=%.6Lf (budget 0.20, use %.4Lf)  C4b=%.6Lf (budget 0.15, use %.4Lf)  expcap=%llu\n",ub_a/rhs0,ub_a/rhs0/0.20L,ub_b/rhs0,ub_b/rhs0/0.15L,(unsigned long long)ncap);
  printf("RAWB %d %d %d %d %.9Le %.9Le %.9Le %.9Le %.9Le %.9Le %.9Le %.9e\n",m0,m1,K0,K1,S[0],S[1],S[2],S[3],S[4],S[5],G2,rhs0);
  return 0; }

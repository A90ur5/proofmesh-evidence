// c4s.c (helper c4split): C4 split sieve for zone2, ONE m per run, capped Q exactly as in children_v4 (g < 256).
// Based on a7/sieve.c (lead) + B5's ub2.c worst-case terms.
// usage: c4s m PLIM extras.txt nthreads [dumpfile]
//   extras.txt: lines "n p" (p prime, any size < 2^62), added to the prime list if p >= PLIM.
// Per triple (a, b<=c < m, X != 0), S = sieved H-smooth part of X (all list primes, plus the cofactor if it is a prime <= H).
// Sets: A = S, S1 = primes with ord_p(2) <= 2m, S2 = primes with ord_p(2) <= 511, QP = gcd(S, Q) (Q capped).
// m_{>H}(N) := sum_{d | N, d > H} f(d), f(d) = d/phi(d)^2 (float128, complement of the DFS over d <= H).
//   C3sieved = m(QP); C4 = m(A)-m(QP); C4a_Si = m(Si)-m(QP); C4b_Si = m(A)-m(Si)          (d > D part: Rankin RD, subtract for LB)
// Unsieved (cofactor U >= PLIM^2 unknown):  EST = random-model estimate of extra mass with one unsieved prime q in (PLIM, H]  (-> C4b)
//   U1 = worst-case single unsieved prime q <= H (B5's knapsack, restricted to q <= H), U2 = >= 2 unsieved prime factors (rigorous)
//   NOHIT2 = >= 2 unsieved primes for triples without hits (global, applied to all triples)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <gmp.h>
#include <quadmath.h>
#include <omp.h>
typedef uint64_t u64; typedef unsigned __int128 u128; typedef __float128 q128;
static int m, KMAX, K3e; static u64 *PR; static int NP; static unsigned short *ORD;
static u64 H; static double Hd, lH2, P0d, lP2; static long double Dld;
typedef struct { u64 *v; size_t n, cap; } vec;
static inline void vpush(vec*x,u64 y){ if(x->n==x->cap){ x->cap=x->cap?x->cap*2:1024; x->v=realloc(x->v,x->cap*8);} x->v[x->n++]=y; }
static int igcd(int a,int b){while(b){int t=a%b;a=b;b=t;}return a;}
static int cmp64(const void*a,const void*b){u64 x=*(const u64*)a,y=*(const u64*)b;return x<y?-1:x>y;}
#define MAXK 160
typedef struct { int k; u64 p[MAXK]; int e[MAXK]; int ord[MAXK]; q128 fpw[MAXK][26]; } plist;
typedef struct { q128 le; q128 fb[600]; int dofb; double est_sum, est_rest_w; double Tumin; int doest; u64 nodes; } dctx;
static inline double Tf(double z){ return 1.0/(z*log(z)); }
// sum_{j>=2} C(r,j) x^j  (no cancellation)
static double tail2(double r,double x){ double s=0,t=1; for(int j=1;j<=(int)r;j++){ t*=(r-j+1)/j*x; if(j>=2) s+=t; if(t<1e-300) break; } return s; }
static void dfs(const plist*L, dctx*C, int i, u64 d, q128 f){
  for(int ii=i; ii<L->k; ii++){ u64 p=L->p[ii]; if(d>H/p) break; u64 dd=d;
    for(int j=1;j<=L->e[ii];j++){ if(dd>H/p) break; dd*=p; q128 f2=f*L->fpw[ii][j]; C->le+=f2; C->nodes++;
      if(C->dofb){ int b=(int)floor(8.0*log2((double)dd)-1e-6); if(b<0)b=0; if(b>599)b=599; C->fb[b]+=f2; }
      if(C->doest){ double z=Hd/(double)dd; double lo=z>P0d?z:P0d; double t=Tf(lo)-C->Tumin; if(t>0) C->est_sum+=(double)f2*t; }
      dfs(L,C,ii+1,dd,f2); } } }
static q128 Ffull(const plist*L){ q128 F=1; for(int i=0;i<L->k;i++){ q128 s=1; for(int j=1;j<=L->e[i];j++) s+=L->fpw[i][j]; F*=s; } return F; }
static long double prodl(const plist*L){ long double s=1; for(int i=0;i<L->k;i++) for(int j=0;j<L->e[i];j++) s*=(long double)L->p[i]; return s; }
static void setp(plist*L,int k,u64 p,int e,int ord){ L->p[k]=p; L->e[k]=e; L->ord[k]=ord; q128 qp=(q128)p, g=qp/(qp-1); g=g*g; q128 pinv=1/qp, pw=1;
  for(int j=1;j<=e && j<26;j++){ pw*=pinv; L->fpw[k][j]=g*pw; } }
// mass of divisors d | N with d > H; DFS only if prod > H
static q128 mgt(const plist*L, dctx*C){ C->le=1; C->dofb=0; C->doest=0; if(prodl(L)<=(long double)H) return 0; dfs(L,C,0,1,(q128)1); q128 r=Ffull(L)-C->le; return r>0?r:0; }

#define BPB 2048
static int NBH; static double DPTH=4194304.0;
static double ndiv(const plist*L){ double t=1; for(int i=0;i<L->k;i++) t*=(L->e[i]+1); return t; }
// floor-binned log-histogram of f over divisors d <= H (bins beyond NBH dropped: those d are surely > H).
// Binned log <= true log, so the returned le over-counts {d <= H}: F - le is a LOWER bound of the >H mass.
static void dp_hist(const plist*L, q128*h){ memset(h,0,sizeof(q128)*NBH); h[0]=1;
  for(int i=0;i<L->k;i++){ int off[26]; double lp=log2((double)L->p[i]); for(int j=1;j<=L->e[i];j++) off[j]=(int)floor(j*lp*BPB);
    for(int b=NBH-1;b>=0;b--){ q128 v=h[b]; if(v==0) continue; for(int j=1;j<=L->e[i];j++){ int t=b+off[j]; if(t>=NBH) break; h[t]+=v*L->fpw[i][j]; } } } }
static __thread q128 *HB=0;
static q128 mgt2(const plist*L, dctx*C){ if(prodl(L)<=(long double)H) return 0;
  if(ndiv(L)<DPTH) return mgt(L,C);
  if(!HB) HB=malloc(sizeof(q128)*NBH); dp_hist(L,HB); q128 le=0; for(int b=0;b<NBH;b++) le+=HB[b]; q128 r=Ffull(L)-le; return r>0?r:0; }
static int ordp(u64 p){ u64 x=1; for(int k=1;k<=KMAX;k++){ x<<=1; if(x>=p) x-=p; if(x==1) return k; } return 0; }
#define NL 20
typedef struct { volatile int ok; q128 mA,m1,m2,m3,RD; double est,U1,U2; } dcache;
static dcache *DC;
int main(int argc,char**argv){
  if(argc<5){ fprintf(stderr,"usage: c4s m PLIM extras nthreads [dumpfile]\n"); return 1; }
  m=atoi(argv[1]); u64 PLIM=strtoull(argv[2],0,10); int nth=atoi(argv[4]); FILE*fd=argc>5?fopen(argv[5],"w"):NULL;
  omp_set_num_threads(nth); KMAX=2*m>511?2*m:511; { int K3=getenv("K3")?atoi(getenv("K3")):1024; K3e=2*m<K3?2*m:K3; } P0d=(double)PLIM; lP2=log2(P0d);
  { u64 t=20ULL*m; H=t*t*t*t; } Hd=(double)H; lH2=log2(Hd); Dld=(long double)H*(long double)H*ldexpl(1.0L,m/16+4); NBH=(int)floor(lH2*BPB)+1; if(getenv("DPTH")) DPTH=atof(getenv("DPTH"));
  { char*s=calloc(PLIM+1,1); size_t cnt=0; for(u64 i=3;i<PLIM;i+=2) if(!s[i]){cnt++; for(u64 j=i*i;j<PLIM;j+=2*i)s[j]=1;}
    PR=malloc(8*(cnt+400000)); NP=0; for(u64 i=3;i<PLIM;i+=2) if(!s[i]) PR[NP++]=i; free(s);
    FILE*f=fopen(argv[3],"r"); if(f){ int n; unsigned long long p; int s0=NP; while(fscanf(f,"%d %llu",&n,&p)==2) if(p>=PLIM && NP<(int)cnt+399999) PR[NP++]=p; fclose(f);
      qsort(PR+s0,NP-s0,8,cmp64); int w=s0; for(int i=s0;i<NP;i++) if(i==s0||PR[i]!=PR[i-1]) PR[w++]=PR[i]; NP=w; } }
  ORD=calloc(NP,2); DC=calloc(1100,sizeof(dcache));
  #pragma omp parallel for schedule(dynamic,4096)
  for(int i=0;i<NP;i++) ORD[i]=(unsigned short)ordp(PR[i]);
  fprintf(stderr,"m %d H %llu (2^%.2f) D 2^%.2f primes %d (max %llu) KMAX %d\n",m,(unsigned long long)H,lH2,(double)log2l(Dld),NP,(unsigned long long)PR[NP-1],KMAX);
  int R=m; vec *bk=calloc((size_t)nth*R,sizeof(vec)); double t0=omp_get_wtime();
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
  long double *L=calloc((size_t)nth*NL,sizeof(long double)); u64 *nodes=calloc(nth,8),*ntr=calloc(nth,8),*capt=calloc(nth,8); int maxk=0;
  #pragma omp parallel
  { int tid=omp_get_thread_num(); plist *A=malloc(sizeof(plist)),*S1=malloc(sizeof(plist)),*S3=malloc(sizeof(plist)),*SN=malloc(sizeof(plist)),*S2=malloc(sizeof(plist)),*QP=malloc(sizeof(plist)); dctx*C=malloc(sizeof(dctx));
    mpz_t X,t,Qz; mpz_init(X); mpz_init(t); mpz_init(Qz); long double *Lt=L+(size_t)tid*NL;
    #pragma omp for schedule(dynamic,1)
    for(int c=R-1;c>=0;c--){ size_t n=0; for(int th=0;th<nth;th++) n+=bk[(size_t)th*R+c].n; if(!n) continue;
      u64*AA=malloc(8*n); size_t o=0; for(int th=0;th<nth;th++){ vec*B=&bk[(size_t)th*R+c]; memcpy(AA+o,B->v,8*B->n); o+=B->n; free(B->v); B->v=0; }
      qsort(AA,n,8,cmp64);
      for(size_t s=0;s<n;){ size_t e=s; u64 key=AA[s]>>32; while(e<n&&(AA[e]>>32)==key)e++;
        int a=key/1024,b=key%1024; int M=a>c?a:c; double w=(double)(m-M)*((b<c)?2:1);
        mpz_set_ui(X,1); mpz_set_ui(t,1); mpz_mul_2exp(t,t,a); mpz_add(X,X,t);
        mpz_set_ui(t,1); mpz_mul_2exp(t,t,b); mpz_sub(X,X,t); mpz_set_ui(t,1); mpz_mul_2exp(t,t,c); mpz_sub(X,X,t); mpz_abs(X,X);
        if(mpz_sgn(X)==0){ fprintf(stderr,"zero X?\n"); exit(1);}
        A->k=0;
        for(size_t i=s;i<e;i++){ if(i>s&&AA[i]==AA[i-1])continue; u64 pi=AA[i]&0xffffffffULL; u64 p=PR[pi]; int ex=0; mpz_set_ui(t,(unsigned long)p);
          while(mpz_divisible_p(X,t)){ mpz_divexact(X,X,t); ex++; }
          if(ex==0){ fprintf(stderr,"sieve error a=%d b=%d c=%d p=%llu\n",a,b,c,(unsigned long long)p); exit(1);}
          if(ex>24){ capt[tid]++; ex=24; }
          if(p>H) continue; // extras above H: divisors through p belong to C1
          if(A->k>=MAXK-1){ fprintf(stderr,"TOO MANY PRIMES\n"); exit(2);} setp(A,A->k++,p,ex,ORD[pi]); }
        { mp_bitcnt_t z2=mpz_scan1(X,0); if(z2) mpz_tdiv_q_2exp(X,X,z2); }
        int unk=0; double lU=0;  // unknown cofactor
        if(mpz_cmp_ui(X,1)>0){ mpz_set_ui(t,(unsigned long)PLIM); mpz_mul(t,t,t);
          if(mpz_cmp(X,t)<0){ u64 q=mpz_get_ui(X); if(q<=H){ int pos=A->k++; while(pos>0&&A->p[pos-1]>q){ A->p[pos]=A->p[pos-1]; A->e[pos]=A->e[pos-1]; A->ord[pos]=A->ord[pos-1]; memcpy(A->fpw[pos],A->fpw[pos-1],sizeof(A->fpw[0])); pos--; }
                setp(A,pos,q,1,ordp(q)); } }
          else { unk=1; long ex2; double dm=mpz_get_d_2exp(&ex2,X); lU=log2(dm)+ex2; } }
        if(A->k>maxk){
          #pragma omp critical
          { if(A->k>maxk) maxk=A->k; } }
        // Q capped (children_v4)
        int g1=igcd(abs(a-b),c), g2=igcd(abs(a-c),b), g3=igcd(a,abs(b-c));
        mpz_set_ui(Qz,1); if(g1<256){ mpz_mul_2exp(Qz,Qz,g1); mpz_sub_ui(Qz,Qz,1); }
        if(g2<256){ mpz_set_ui(t,1); mpz_mul_2exp(t,t,g2); mpz_sub_ui(t,t,1); mpz_lcm(Qz,Qz,t); }
        if(g3>0 && g3<256 && ((a/g3)&1) && ((abs(b-c)/g3)&1)){ mpz_set_ui(t,1); mpz_mul_2exp(t,t,g3); mpz_add_ui(t,t,1); mpz_lcm(Qz,Qz,t); }
        int bigg=(g1>=256)||(g2>=256)||(g3>=256 && ((a/g3)&1) && ((abs(b-c)/g3)&1));
        S1->k=0; S2->k=0; S3->k=0; QP->k=0; SN->k=0;
        for(int i=0;i<A->k;i++){ int od=A->ord[i];
          if(od>=1 && od<=2*m){ memcpy(&S1->fpw[S1->k],&A->fpw[i],sizeof(A->fpw[0])); S1->p[S1->k]=A->p[i]; S1->e[S1->k]=A->e[i]; S1->k++; }
          if(od>=1 && od<=K3e){ memcpy(&S3->fpw[S3->k],&A->fpw[i],sizeof(A->fpw[0])); S3->p[S3->k]=A->p[i]; S3->e[S3->k]=A->e[i]; S3->k++; }
          if(od>=1 && od<=511){ memcpy(&S2->fpw[S2->k],&A->fpw[i],sizeof(A->fpw[0])); S2->p[S2->k]=A->p[i]; S2->e[S2->k]=A->e[i]; S2->k++; }
          if(mpz_sgn(Qz)!=0){ int eq=0; mpz_set_ui(t,(unsigned long)A->p[i]); while(eq<A->e[i] && mpz_divisible_p(Qz,t)){ mpz_divexact(Qz,Qz,t); eq++; }
            if(eq>0){ memcpy(&QP->fpw[QP->k],&A->fpw[i],sizeof(A->fpw[0])); QP->p[QP->k]=A->p[i]; QP->e[QP->k]=eq; QP->k++; }
            else if(od>=1 && od<=2*m){ memcpy(&SN->fpw[SN->k],&A->fpw[i],sizeof(A->fpw[0])); SN->p[SN->k]=A->p[i]; SN->e[SN->k]=A->e[i]; SN->k++; } } }
        q128 mQ=mgt2(QP,C); q128 mN=mgt2(SN,C);
        int degen=(a==b)||(a==c)||(b==0)||(c==0);
        int dn=-1; if(degen){ if(a==b) dn=c; else if(a==c) dn=b; else dn=abs(a-c); }
        q128 m1,m2,m3,FA=Ffull(A),mA=0,RD=1; double est=0,U1=0,U2=0;
        if(dn>=0 && DC[dn].ok){ m1=DC[dn].m1; m2=DC[dn].m2; m3=DC[dn].m3; mA=DC[dn].mA; RD=DC[dn].RD; est=DC[dn].est; U1=DC[dn].U1; U2=DC[dn].U2; goto have; }
        m1=mgt2(S1,C); m2=mgt2(S2,C); m3=mgt2(S3,C);
        long double PA=prodl(A);
        if(PA>(long double)H || unk){
          C->le=1; C->dofb=unk; C->doest=unk; C->est_sum=0; C->nodes=0;
          if(unk){ memset(C->fb,0,sizeof(C->fb)); C->fb[0]=1; double Umin=lU<lH2?exp2(lU):Hd; C->Tumin=Tf(Umin); }
          if(ndiv(A)<DPTH){ dfs(A,C,0,1,(q128)1); nodes[tid]+=C->nodes; }
          else { if(!HB) HB=malloc(sizeof(q128)*NBH); dp_hist(A,HB); C->le=0;
            for(int bb=0;bb<NBH;bb++){ q128 v=HB[bb]; if(v==0) continue; C->le+=v;
              if(unk){ if(bb>0){ int fb8=(int)floor(bb*8.0/BPB); if(fb8>599) fb8=599; C->fb[fb8]+=v; }
                double dd=exp2((double)bb/BPB); double z=Hd/dd; double lo=z>P0d?z:P0d; double tt=Tf(lo)-C->Tumin; if(tt>0) C->est_sum+=(double)v*tt; } } }
          if(PA>(long double)H){ mA=FA-C->le; if(mA<0) mA=0; }
          if(unk){
            double rest=(double)(FA-C->le); if(rest<0) rest=0; // divisors > H
            double t1=Tf(P0d)-C->Tumin; if(t1>0) est=C->est_sum+rest*t1; else est=C->est_sum;
            // U1: single unsieved prime q in (PLIM, H]: sum_i f(q_i) TB(H/q_i) <= (1+eps) * lU * max_b 2^{(b+1)/8} TB_b / (H (lH - (b+1)/8))
            double eps=3.0/P0d; q128 acc=rest>0?(q128)rest:0; static __thread q128 TB[601];
            for(int bb=599;bb>=0;bb--){ acc+=C->fb[bb]; TB[bb]=acc; }
            int bmx=(int)floor(8.0*(lH2-lP2))+1; if(bmx>599) bmx=599; double run=0;
            for(int bb=0;bb<=bmx;bb++){ double den=lH2-(bb+1)/8.0; if(den<1) den=1; double v=exp2((bb+1)/8.0)*(double)TB[bb>0?bb-1:0]/den; if(v>run) run=v; }
            U1=(1+eps)*(lU+1e-6)*run/Hd;
            double rr=floor((lU+1e-6)/lP2); double x=(1+eps)/P0d;
            if(rr>=2){ double sx=tail2(rr,x); U2=(double)FA*sx*(1+1e-6); }
          } }
        else { mA=0; }
        for(int i=0;i<A->k;i++){ q128 qp=(q128)A->p[i]; q128 g=qp/(qp-1); g=g*g; RD*=(1+A->e[i]*g); } RD/=(q128)Dld;
        if(dn>=0){ DC[dn].m1=m1; DC[dn].m2=m2; DC[dn].m3=m3; DC[dn].mA=mA; DC[dn].RD=RD; DC[dn].est=est; DC[dn].U1=U1; DC[dn].U2=U2; __sync_synchronize(); DC[dn].ok=1; }
        have:;
        double C4=(double)(mA-mQ), C4a1=(double)(m1-mQ), C4b1=(double)(mA-m1), C4a2=(double)(m2-mQ), C4b2=(double)(mA-m2), C4a3=(double)(m3-mQ), C4b3=(double)(mA-m3);
        Lt[0]+=w*(double)mA; Lt[1]+=w*(double)mQ; Lt[2]+=w*C4; Lt[3]+=w*C4a1; Lt[4]+=w*C4b1; Lt[5]+=w*C4a2; Lt[6]+=w*C4b2;
        Lt[7]+=w*(double)RD; Lt[8]+=w*est; Lt[9]+=w*U1; Lt[10]+=w*U2; if(degen){ Lt[11]+=w*C4a1; Lt[12]+=w*C4b2; Lt[13]+=w*C4; } Lt[14]+=w*C4a3; Lt[15]+=w*C4b3; if(bigg){ Lt[16]+=w*C4; Lt[17]+=w*C4b1; } Lt[18]+=w*(double)mN;
        ntr[tid]++;
        if(fd && (C4>0 || mQ>0)){
          #pragma omp critical
          fprintf(fd,"%d %d %d %.0f %.17g %.17g %.17g %.17g %.17g\n",a,b,c,w,(double)mA,(double)mQ,(double)m1,(double)m2,(double)RD); }
        s=e; }
      free(AA); } }
  u64 nn=0,nt=0,ncap=0; for(int i=0;i<nth;i++){nn+=nodes[i];nt+=ntr[i];ncap+=capt[i];}
  long double S[NL]={0}; for(int i=0;i<nth;i++) for(int j=0;j<NL;j++) S[j]+=L[(size_t)i*NL+j];
  // global >=2-unsieved-prime term for triples with no hit (applied to all triples)
  long double G2=0; { double x=(1+3.0/P0d)/P0d; for(int M=0;M<m;M++){ double cnt=3.0*M*M+3.0*M+1; double rr=floor((M+1)/lP2); if(rr>=2) G2+=cnt*(m-M)*tail2(rr,x)*(1+1e-6); } }
  double pot=(11.0/12)*((double)m*m*m/4e8-1.0/20000), rhs=pot/80;
  fprintf(stderr,"phase2 done %.1fs triples-with-hits %llu nodes %llu maxk %d expcap %llu\n",omp_get_wtime()-t0,(unsigned long long)nt,(unsigned long long)nn,maxk,(unsigned long long)ncap);
  printf("m=%d PLIM=%llu NP=%d rhs=%.6e  (all values below are fractions of rhs; C4 budget 14/3200 pot = 0.35)\n",m,(unsigned long long)PLIM,NP,rhs);
  printf("sieved d>H, all p<=H:  A=%.6Lf  C3(d|Q)=%.6Lf  C4=%.6Lf   RankinD(d>D, subtract for LB)=%.3Le\n",S[0]/rhs,S[1]/rhs,S[2]/rhs,S[7]/rhs);
  printf("S1 (ord<=2m):  C4a=%.6Lf  C4b=%.6Lf\n",S[3]/rhs,S[4]/rhs);
  printf("S2 (ord<=511): C4a=%.6Lf  C4b=%.6Lf\n",S[5]/rhs,S[6]/rhs);
  printf("S3 (ord<=%d): C4a=%.6Lf  C4b=%.6Lf\n",K3e,S[14]/rhs,S[15]/rhs);
  printf("triples with some capped g>=256 (pattern families pushed out of Q): C4=%.6Lf  C4b_S1=%.6Lf\n",S[16]/rhs,S[17]/rhs);
  printf("C4a_S1 split: pure accidental (d coprime to Q) = %.6Lf, mixtures (gcd(d,Q)>1) = %.6Lf\n",S[18]/rhs,(S[3]-S[18])/rhs);
  printf("degenerate lines (a=b|a=c|b=0|c=0): C4=%.6Lf  C4a_S1=%.6Lf  C4b_S2=%.6Lf\n",S[13]/rhs,S[11]/rhs,S[12]/rhs);
  printf("unsieved: EST(random model, q in (PLIM,H]) = %.6Lf   UB terms: U1=%.6Lf U2=%.3Le NOHIT2=%.3Le\n",S[8]/rhs,S[9]/rhs,S[10]/rhs,G2/rhs);
  printf("RAW %d %.9Le %.9Le %.9Le %.9Le %.9Le %.9Le %.9Le %.9Le %.9Le %.9Le %.9Le %.9Le %.9Le %.9Le %.9Le\n",m,S[0],S[1],S[2],S[3],S[4],S[5],S[6],S[7],S[8],S[9],S[10],G2,S[11],S[12],S[13]); printf("RAW3 %d %d %.9Le %.9Le %.9Le %.9Le\n",m,K3e,S[14],S[15],S[16],S[17]); printf("RAW4 %d %.9Le\n",m,S[18]);
  if(fd) fclose(fd); return 0; }

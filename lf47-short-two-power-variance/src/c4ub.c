// c4ub: upper bounds for child C4 of lf47 zone2 under different "information levels" about the
// P1-smooth part S of X = 1+2^a-2^b-2^c.  Phase 1 (incidence sieve) is B5's ub2.c / lead's sieve.c.
// For each triple (a, b<=c), with S = part of |X| over primes < PLIM (+extras), C = odd cofactor:
//   T0  = sum_{s | S, s > H, s not | Q} f(s)          (D cap dropped: upper bound)
//   U1  = single unsieved prime q in (PLIM, H] times s | S, s*q > H   (fractional knapsack, B5 style)
//   U2  = >= 2 unsieved primes: F(S) * ((1+x)^r - 1 - r x), x = (1+3/P)/P, r = floor(log2 C / log2 P)
//   if C < P^2: C is 1 or prime; prime C <= H is added to S exactly; prime C > H is not in any C4 divisor.
// Global term G2 (applied to every triple, incl. those with no hit): (1+x)^r-1-rx, r=floor((M+1)/log2 P).
// Information modes (what a kernel could know about S):
//   mode 0: exact factorisation.
//   mode (cut,k): primes < 2^cut exact; a prime p >= 2^cut is only known by its class i=floor(k log2 p):
//          weight f(L)=L/(L-1)^2 with L=2^(i/k), size U=2^((i+1)/k); copies of a class grouped (C(n,j)).
//   Q handling in all modes: S split into gcd(S,Q) and S/gcd(S,Q); a divisor s not | Q must use >=1 copy
//   of the second part (exact statement), so T0 counts subsets with >= 1 such copy.
// usage: c4ub M H0M PLIM extras nthreads SAMP modes...   (modes: "0" or "cut,k"); weights at M, H=H(H0M)
// sampling: c kept iff hash(c) % SAMP == 0; output is scaled by (total weight)/(sampled weight).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <gmp.h>
#include <omp.h>
#include <quadmath.h>
typedef __float128 q128;
typedef uint64_t u64;
static u64 *PR; static int NP;
typedef struct { u64 *v; size_t n, cap; } vec;
static inline void vpush(vec*x,u64 y){ if(x->n==x->cap){ x->cap=x->cap?x->cap*2:1024; x->v=realloc(x->v,x->cap*8);} x->v[x->n++]=y; }
static int igcd(int a,int b){while(b){int t=a%b;a=b;b=t;}return a;}
static int cmp64(const void*a,const void*b){u64 x=*(const u64*)a,y=*(const u64*)b;return x<y?-1:x>y;}
static int keeppair(int b,int c,int S){ if(S<=1) return 1; u64 h=((u64)(c+1)*2654435761ULL+(u64)(b+7))*0x9E3779B97F4A7C15ULL; h^=h>>31; h*=0xBF58476D1CE4E5B9ULL; h^=h>>29; return (h%S)==0; }
static int keepc(int c,int S){ if(S<=1) return 1; u64 h=(u64)(c+1)*0x9E3779B97F4A7C15ULL; h^=h>>29; h*=0xBF58476D1CE4E5B9ULL; h^=h>>32; return (h%S)==0; }
#define NB 2400   /* bins of 1/8 bit up to 300 bits */
#define MAXMODE 8
static int NMODE; static int mcut[MAXMODE], mk[MAXMODE];
static double LH, Hd, P0d, LP; // log2 H, H, PLIM, log2 PLIM
typedef struct { double lw; double lsz; int n; int isQ; } grp; // per group copy: log weight factor, log2 size, count
typedef struct { int ng; double lsz[200]; int n[200]; int qthr[200]; q128 fe[200][64]; } gl; // group: choose j in 0..n, weight fe[j], size j*lsz; non-Q if j>qthr
typedef struct { q128 fb[NB]; q128 Fle, FleNQ; u64 nodes; } acc; // only divisors with log2 size <= LH are enumerated
static double useries(int r,double x){ double s=0,t=1; for(int j=1;j<=r;j++){ t=t*(r-j+1)/j*x; if(j>=2) s+=t; } return s; }
static void addexact(gl*G,double p,int e,int eq){ int gi=G->ng++; G->n[gi]=e; G->lsz[gi]=log2(p); G->qthr[gi]=eq; G->fe[gi][0]=1;
  q128 qp=(q128)p; q128 kap=qp*qp/((qp-1)*(qp-1)); q128 pw=1; for(int j=1;j<=e;j++){ pw/=qp; G->fe[gi][j]=kap*pw; } }
// DFS over groups; usedNQ: whether a non-Q copy was used
static void dfs(gl*G, acc*A, int i, double lsz, q128 w, int usedNQ){
  if(lsz>LH) return; // pruned: counted through closed-form totals
  if(i==G->ng){ int b=(int)floor(8.0*lsz); if(b<0)b=0; if(b>=NB)b=NB-1; A->fb[b]+=w; A->Fle+=w; if(usedNQ) A->FleNQ+=w; A->nodes++; return; }
  int n=G->n[i];
  for(int j=0;j<=n;j++){ double ls=lsz+j*G->lsz[i]; if(ls>LH) break; dfs(G,A,i+1,ls,w*G->fe[i][j],usedNQ||(j>G->qthr[i])); }
}
int main(int argc,char**argv){
  int M=atoi(argv[1]); int H0M=atoi(argv[2]); u64 PLIM=strtoull(argv[3],0,10); int nth=atoi(argv[5]); int SAMP=atoi(argv[6]);
  NMODE=argc-7; for(int i=0;i<NMODE;i++){ if(strcmp(argv[7+i],"0")==0){mcut[i]=99;mk[i]=0;} else if(argv[7+i][0]=='G'){ mcut[i]=atoi(argv[7+i]+1); mk[i]=-1; } else sscanf(argv[7+i],"%d,%d",&mcut[i],&mk[i]); }
  omp_set_num_threads(nth); P0d=(double)PLIM; LP=log2(P0d);
  { double t=20.0*H0M; Hd=t*t*t*t; LH=log2(Hd); }
  { char*s=calloc(PLIM+1,1); size_t cnt=0; for(u64 i=3;i<PLIM;i+=2) if(!s[i]){cnt++; for(u64 j=i*i;j<PLIM;j+=2*i)s[j]=1;}
    PR=malloc(8*(cnt+100000)); NP=0; for(u64 i=3;i<PLIM;i+=2) if(!s[i]) PR[NP++]=i; free(s);
    FILE*f=fopen(argv[4],"r"); if(f){ int n; unsigned long long p; int s0=NP; while(fscanf(f,"%d %llu",&n,&p)==2) if(p>=PLIM && (double)p<=Hd) PR[NP++]=p; fclose(f);
      qsort(PR+s0,NP-s0,8,cmp64); int w=s0; for(int i=s0;i<NP;i++) if(i==s0||PR[i]!=PR[i-1]) PR[w++]=PR[i]; NP=w; } }
  fprintf(stderr,"primes %d (max %llu) M %d H=H(%d)=2^%.3f PLIM 2^%.2f SAMP %d modes %d\n",NP,(unsigned long long)PR[NP-1],M,H0M,LH,LP,SAMP,NMODE);
  int R=M; vec *bk=calloc((size_t)nth*R,sizeof(vec)); double t0=omp_get_wtime();
  int *KPo=calloc(R+1,sizeof(int)), *KPb=malloc(sizeof(int)*(size_t)R*(R+1)/2+16); { int z=0; for(int c=0;c<R;c++){ KPo[c]=z; for(int b=0;b<=c;b++) if(keeppair(b,c,SAMP)) KPb[z++]=b; } KPo[R]=z; }
  #pragma omp parallel
  { int tid=omp_get_thread_num(); u64 *r=malloc(8*R); u64 hk[4096]; uint16_t ha[4096]; u64 bm[1024];
    #pragma omp for schedule(dynamic,256)
    for(int pi=0;pi<NP;pi++){ u64 p=PR[pi]; int ord=0; r[0]=1%p;
      for(int a=1;a<R;a++){ r[a]=r[a-1]*2; if(r[a]>=p)r[a]-=p; if(!ord&&r[a]==1)ord=a; }
      int na=ord?ord:R; memset(hk,0,sizeof(hk)); memset(bm,0,sizeof(bm));
      for(int a=0;a<na;a++){ u64 v=r[a]; unsigned h=(unsigned)((v*0x9E3779B97F4A7C15ULL)>>52); while(hk[h]){h=(h+1)&4095;} hk[h]=v; ha[h]=a; bm[(v&0xFFFF)>>6]|=1ULL<<(v&63); }
      for(int c=0;c<R;c++){ vec*B=&bk[(size_t)tid*R+c]; u64 rc=r[c]-1;
        for(int bi=KPo[c];bi<KPo[c+1];bi++){ int b=KPb[bi]; u64 t=r[b]+rc; t=(t>=p)?t-p:t;
          if(!((bm[(t&0xFFFF)>>6]>>(t&63))&1)) continue; if(t==0)continue;
          unsigned h=(unsigned)((t*0x9E3779B97F4A7C15ULL)>>52);
          while(hk[h]){ if(hk[h]==t){ int a0=ha[h]; for(int a=a0;a<R;a+=(ord?ord:R)){ if((a==b&&c==0)||(a==c&&b==0)) continue; vpush(B,((u64)(a*1024+b)<<32)|(u64)pi); } break; } h=(h+1)&4095; }
        } } }
    free(r); }
  size_t tot=0; for(size_t i=0;i<(size_t)nth*R;i++) tot+=bk[i].n;
  fprintf(stderr,"phase1 %.1fs incidences %zu\n",omp_get_wtime()-t0,tot);

  // P1' list (log2 values) from env C4_PLIST, default = PLIM only
  int NPL=0; double PL[8]; { char*e=getenv("C4_PLIST"); if(e){ char*q=e; while(*q&&NPL<8){ PL[NPL++]=strtod(q,&q); if(*q==',')q++; } } if(!NPL){PL[0]=LP;NPL=1;} }
  // extras set (any prime from the file, regardless of size): membership by binary search
  u64 *EX=NULL; int NEX=0; { FILE*f=fopen(argv[4],"r"); if(f){ int n; unsigned long long p; EX=malloc(8*200000); while(fscanf(f,"%d %llu",&n,&p)==2 && NEX<200000) EX[NEX++]=p; fclose(f); qsort(EX,NEX,8,cmp64); } }
  #define NA (MAXMODE*8)
  long double (*T0)[NA]=calloc(nth,sizeof(*T0)), (*T0a)[NA]=calloc(nth,sizeof(*T0a)), (*U1)[NA]=calloc(nth,sizeof(*U1)), (*U2)[NA]=calloc(nth,sizeof(*U2));
  u64 (*NOD)[NA]=calloc(nth,sizeof(*NOD)); u64 *ntr=calloc(nth,8);
  #pragma omp parallel
  { int tid=omp_get_thread_num(); mpz_t X,t,Qz,g; mpz_init(X); mpz_init(t); mpz_init(Qz); mpz_init(g);
    gl *G=malloc(sizeof(gl)); acc *A=malloc(sizeof(acc));
    u64 pp[200]; int ee[200], eq[200], isx[200]; int k;
    #pragma omp for schedule(dynamic,1)
    for(int c=R-1;c>=0;c--){ size_t n=0; for(int th=0;th<nth;th++) n+=bk[(size_t)th*R+c].n; if(!n) continue;
      u64*AR=malloc(8*n); size_t o=0; for(int th=0;th<nth;th++){ vec*B=&bk[(size_t)th*R+c]; memcpy(AR+o,B->v,8*B->n); o+=B->n; } qsort(AR,n,8,cmp64);
      for(size_t s=0;s<n;){ size_t e=s; u64 key=AR[s]>>32; while(e<n&&(AR[e]>>32)==key)e++;
        int a=key/1024,b=key%1024; int Mx=a>c?a:c; double w=(double)(M-Mx)*((b<c)?2:1);
        mpz_set_ui(X,1); mpz_set_ui(t,1); mpz_mul_2exp(t,t,a); mpz_add(X,X,t); mpz_set_ui(t,1); mpz_mul_2exp(t,t,b); mpz_sub(X,X,t); mpz_set_ui(t,1); mpz_mul_2exp(t,t,c); mpz_sub(X,X,t); mpz_abs(X,X);
        k=0;
        for(size_t i=s;i<e;i++){ if(i>s&&AR[i]==AR[i-1])continue; u64 p=PR[AR[i]&0xffffffffULL]; int ex=0; mpz_set_ui(t,(unsigned long)p);
          while(mpz_divisible_p(X,t)){ mpz_divexact(X,X,t); ex++; } if(ex==0){fprintf(stderr,"sieve error\n");exit(1);} if(ex>25)ex=25;
          pp[k]=p; ee[k]=ex; { int lo=0,hi=NEX-1,f=0; while(lo<=hi){int mid=(lo+hi)/2; if(EX[mid]==p){f=1;break;} if(EX[mid]<p)lo=mid+1; else hi=mid-1;} isx[k]=f; } k++; if(k>=190){fprintf(stderr,"too many\n");exit(2);} }
        { mp_bitcnt_t z2=mpz_scan1(X,0); if(z2) mpz_tdiv_q_2exp(X,X,z2); }
        double Lraw=0; double Craw=1; if(mpz_cmp_ui(X,1)>0){ long ex2; double dm=mpz_get_d_2exp(&ex2,X); Lraw=log2(dm)+ex2; Craw=mpz_get_d(X); }
        { int g1=igcd(abs(a-b),c), g2=igcd(abs(a-c),b), g3=igcd(a,abs(b-c));
          mpz_set_ui(Qz,1); if(g1<256){ mpz_mul_2exp(Qz,Qz,g1); mpz_sub_ui(Qz,Qz,1);}
          if(g2<256){ mpz_set_ui(t,1); mpz_mul_2exp(t,t,g2); mpz_sub_ui(t,t,1); mpz_lcm(Qz,Qz,t);}
          if(g3>0 && g3<256 && ((a/g3)&1) && ((abs(b-c)/g3)&1)){ mpz_set_ui(t,1); mpz_mul_2exp(t,t,g3); mpz_add_ui(t,t,1); mpz_lcm(Qz,Qz,t); }
          for(int i=0;i<k;i++){ int q=0; mpz_set(g,Qz); mpz_set_ui(t,(unsigned long)pp[i]); while(q<ee[i] && mpz_divisible_p(g,t)){ mpz_divexact(g,g,t); q++; } eq[i]=q; }
          // Q-divisibility of the raw cofactor (only matters if it becomes an exact prime)
        }
        ntr[tid]++;
        for(int pl=0;pl<NPL;pl++){ double lP=PL[pl]; double Pd=pow(2.0,lP); double xx=(1+3.0/Pd)/Pd;
          // included primes: p < P' or extras; excluded go to the cofactor
          int inc[200]; double Lc=Lraw; int nexc=0; double excp=0;
          for(int i=0;i<k;i++){ inc[i]= ((double)pp[i]<Pd) || isx[i]; if(!inc[i]){ Lc+=ee[i]*log2((double)pp[i]); nexc+=ee[i]; excp=(double)pp[i]; } }
          int haveU=0; double cprime=0; // exact prime cofactor value (if <= H)
          if(Lc>0.5){ if(Lc < 2*lP - 1e-9){ double v = nexc? excp : Craw; if(log2(v)<=LH) cprime=v; } else haveU=1; }
          for(int mo=0;mo<NMODE;mo++){ int slot=pl*MAXMODE+mo;
            G->ng=0;
            int cls[200]; int cq[200]; int cn[200]; int nc=0; double cut= (mk[mo]==0)? 1e300 : pow(2.0,mcut[mo]);
            for(int i=0;i<k;i++){ if(!inc[i]) continue; double p=(double)pp[i]; double lp=log2(p);
              if(p<cut){ addexact(G,p,ee[i],eq[i]); }
              else { int ci= mk[mo]<0 ? (p>Pd? 1:0) : (int)floor(mk[mo]*lp); for(int part=0;part<2;part++){ int cnt= part==0? eq[i] : ee[i]-eq[i]; if(!cnt) continue;
                  int f=-1; for(int z=0;z<nc;z++) if(cls[z]==ci&&cq[z]==(part==0)) f=z; if(f<0){ f=nc++; cls[f]=ci; cq[f]=(part==0); cn[f]=0; } cn[f]+=cnt; } } }
            if(cprime>0) addexact(G,cprime,1,0); // prime cofactor <= H, known exactly (Q-membership ignored: counted as non-Q, upper bound)
            for(int z=0;z<nc;z++){ if(cn[z]>63){fprintf(stderr,"class count cap\n");exit(3);} int gi=G->ng++; double L, lU; if(mk[mo]<0){ if(cls[z]==0){ L=pow(2.0,mcut[mo]); lU=lP; } else { L=Pd; lU=34.1; } } else { L=pow(2.0,(double)cls[z]/mk[mo]); lU=(double)(cls[z]+1)/mk[mo]; }
              G->n[gi]=cn[z]; G->lsz[gi]=lU; G->qthr[gi]= cq[z]? cn[z] : 0; q128 qL=(q128)L; q128 phi=qL/((qL-1)*(qL-1)); G->fe[gi][0]=1; q128 bin=1, ph=1;
              for(int j=1;j<=cn[z];j++){ bin=bin*(cn[z]-j+1)/j; ph*=phi; G->fe[gi][j]=bin*ph; } }
            memset(A,0,sizeof(acc)); dfs(G,A,0,0.0,(q128)1,0);
            q128 Ft=1, FQo=1; for(int gi=0;gi<G->ng;gi++){ q128 sm=0, smq=0; for(int j=0;j<=G->n[gi];j++){ sm+=G->fe[gi][j]; if(j<=G->qthr[gi]) smq+=G->fe[gi][j]; } Ft*=sm; FQo*=smq; }
            q128 t0all=Ft-A->Fle, t0=(Ft-FQo)-A->FleNQ; if(t0all<0)t0all=0; if(t0<0)t0=0;
            T0[tid][slot]+=w*(double)t0; T0a[tid][slot]+=w*(double)t0all; NOD[tid][slot]+=A->nodes;
            if(haveU){ q128 acc2=Ft; int bmax=(int)floor(8.0*(LH-lP)); if(bmax>NB-1)bmax=NB-1; double best=0;
              for(int bb=0;bb<=bmax;bb++){ double den=LH-(bb+1)/8.0; double v=pow(2.0,(bb+1)/8.0)*(double)acc2/den; if(v>best)best=v; acc2-=A->fb[bb]; }
              U1[tid][slot]+=w*(1+3.0/Pd)*Lc*best/Hd;
              int rr=(int)floor(Lc/lP); if(rr>=2){ double u=useries(rr,xx); U2[tid][slot]+=w*(double)Ft*u; } }
          } }
        s=e; }
      free(AR); } }
  long double G2[8]={0}, Wall=0, Wsamp=0;
  for(int c=0;c<R;c++) for(int b=0;b<=c;b++) for(int a=0;a<R;a++){ if((a==b&&c==0)||(a==c&&b==0)) continue; int Mx=a>c?a:c; double w=(double)(M-Mx)*((b<c)?2:1);
      Wall+=w; if(!keeppair(b,c,SAMP)) continue; Wsamp+=w;
      for(int pl=0;pl<NPL;pl++){ int rr=(int)floor((Mx+1)/PL[pl]); if(rr>=2){ double Pd=pow(2.0,PL[pl]); double u=useries(rr,(1+3.0/Pd)/Pd); G2[pl]+=w*u; } } }
  double sc=(double)(Wall/Wsamp);
  double pot=(11.0/12)*((double)H0M*H0M*H0M/4e8-1.0/20000); double rhs=pot/80;
  double potM=(11.0/12)*((double)M*M*M/4e8-1.0/20000);
  u64 nt=0; for(int i=0;i<nth;i++){nt+=ntr[i];}
  printf("M=%d H0M=%d sievePLIM=2^%.2f SAMP=%d scale=%.4f triples_hit=%llu time=%.0fs (ratios vs RHS(H0M)=%.6e; RHS(M)/RHS(H0M)=%.4f)\n",M,H0M,LP,SAMP,sc,(unsigned long long)nt,omp_get_wtime()-t0,rhs,potM/pot);
  for(int pl=0;pl<NPL;pl++) for(int mo=0;mo<NMODE;mo++){ int slot=pl*MAXMODE+mo; long double a0=0,a1=0,a2=0,a3=0; u64 nd=0; for(int i=0;i<nth;i++){a0+=T0[i][slot];a1+=T0a[i][slot];a2+=U1[i][slot];a3+=U2[i][slot];nd+=NOD[i][slot];}
    double t0r=a0*sc/rhs, t1r=a1*sc/rhs, u1=a2*sc/rhs, u2=a3*sc/rhs, g2=G2[pl]*sc/rhs;
    printf("  P1=2^%.2f mode %-6s: T0(s!|Q) %.5f T0all %.5f U1 %.5f U2 %.6f G2 %.6f => C4UB %.5f  (Q ignored %.5f)  nodes %llu\n",
      PL[pl], mk[mo]==0?"exact":argv[7+mo],t0r,t1r,u1,u2,g2,t0r+u1+u2+g2,t1r+u1+u2+g2,(unsigned long long)nd); }
  return 0; }

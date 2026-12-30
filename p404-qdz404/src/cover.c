// Exact check for qdz404_shifted_factorial_cover.
// usage: cover ustart uend outfile [detail]
// For each u in [ustart,uend) with 5∤u: computes the set of bad classes y mod 125
// (class r is bad iff some y<5^11, y%125==r, has no sublist L of range 45 with sum ≡ 1822+5^6 y mod 5^17).
// Writes records (u:uint32, nbad:uint32, mask:2×uint64) to outfile.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef unsigned __int128 u128;
typedef uint64_t u64;
#define M 762939453125ULL      /* 5^17 */
#define P8 390625ULL
#define P6 15625ULL
#define P5 3125ULL
#define N 1953125ULL           /* 5^9 */
#define NW ((N+63)/64)
static u64 t[45];
static void terms(u64 u){
  u64 c=(M-44+ (u128)P8*u % M)%M; t[0]=1;
  for(int i=0;i<44;i++) t[i+1]=(u64)((u128)t[i]*((c+i)%M)%M);
}
// dst[doff..doff+len) |= src[soff..soff+len)
static inline u64 getbits(const u64*s,u64 pos){ // 64 bits starting at pos (may read one word beyond)
  u64 w=pos>>6; unsigned b=pos&63;
  return b? (s[w]>>b)|(s[w+1]<<(64-b)) : s[w];
}
static void or_range(u64*dst,u64 doff,const u64*src,u64 soff,u64 len){
  if(!len) return;
  // head: align dst
  unsigned db=doff&63;
  if(db){
    unsigned k=64-db; if(k>len) k=len;
    u64 v=getbits(src,soff); if(k<64) v&=((1ULL<<k)-1);
    dst[doff>>6]|=v<<db; doff+=k; soff+=k; len-=k;
  }
  u64 dw=doff>>6;
  u64 sw=soff>>6; unsigned sb=soff&63;
  u64 nfull=len>>6;
  if(sb==0){ for(u64 i=0;i<nfull;i++) dst[dw+i]|=src[sw+i]; }
  else { for(u64 i=0;i<nfull;i++) dst[dw+i]|=(src[sw+i]>>sb)|(src[sw+i+1]<<(64-sb)); }
  len-=nfull<<6; doff+=nfull<<6; soff+=nfull<<6;
  if(len){ u64 v=getbits(src,soff)&((1ULL<<len)-1); dst[doff>>6]|=v; }
}
static int *lo_mask; static int nlo;
static int *midlist[5]; static int nmid[5];
static u64 smid[1<<15];
int main(int argc,char**argv){
  if(argc<4){fprintf(stderr,"usage\n");return 1;}
  u64 u0=strtoull(argv[1],0,10),u1=strtoull(argv[2],0,10);
  int detail=argc>4; int NT=getenv("NT")?atoi(getenv("NT")):45; /* test hook: use only terms i<NT (NT>=35) */
  FILE*fo=fopen(argv[3],"wb"); if(!fo){perror("out");return 1;}
  // u-independent precomputation from u=1 (depends only on t_i mod 5^6; checked for each u below)
  terms(1); u64 tref[45]; for(int i=0;i<45;i++) tref[i]=t[i]%P8;
  { // lo masks: sum of t[0..19] ≡ 1822 mod 5^5
    uint32_t *s=malloc(sizeof(uint32_t)<<20); s[0]=0; int cnt=0;
    for(int m=1;m<(1<<20);m++){ int b=__builtin_ctz(m); s[m]=(s[m&(m-1)]+t[b]%P5)%P5; }
    for(int m=0;m<(1<<20);m++) if(s[m]==1822) cnt++;
    lo_mask=malloc(sizeof(int)*cnt); nlo=0;
    for(int m=0;m<(1<<20);m++) if(s[m]==1822) lo_mask[nlo++]=m;
    free(s);
  }
  { // mid masks (terms 20..34) grouped by digit (s/5^5)%5
    for(int i=20;i<35;i++) if(t[i]%P5){fprintf(stderr,"val fail\n");return 1;}
    uint32_t *s=malloc(sizeof(uint32_t)<<15); s[0]=0;
    for(int m=1;m<(1<<15);m++){ int b=__builtin_ctz(m); s[m]=(s[m&(m-1)]+(t[20+b]/P5)%5)%5; }
    for(int d=0;d<5;d++){ midlist[d]=malloc(sizeof(int)<<15); nmid[d]=0; }
    for(int m=0;m<(1<<15);m++) midlist[s[m]][nmid[s[m]]++]=m;
    free(s);
  }
  fprintf(stderr,"nlo=%d nmid=%d %d %d %d %d\n",nlo,nmid[0],nmid[1],nmid[2],nmid[3],nmid[4]);
  u64 *B=calloc(25*(NW+2),8), *T=calloc(NW+2,8);
  uint32_t *bk[25]; int nbk[25]; for(int r=0;r<25;r++) bk[r]=malloc(4*(size_t)nlo*8192);
  u64 hist[126]; memset(hist,0,sizeof hist); int maxbad=-1; u64 argmax=0; u64 nu=0;
  for(u64 u=u0;u<u1;u++){
    if(u%5==0) continue;
    terms(u);
    for(int i=0;i<45;i++) if(t[i]%P8!=tref[i]){fprintf(stderr,"invariance fail u=%llu i=%d\n",(unsigned long long)u,i);return 1;}
    for(int i=35;i<45;i++) if(t[i]%P8){fprintf(stderr,"val8 fail\n");return 1;}
    smid[0]=0;
    for(int m=1;m<(1<<15);m++){ int b=__builtin_ctz(m); u64 x=smid[m&(m-1)]+t[20+b]; if(x>=M)x-=M; smid[m]=x; }
    for(int r=0;r<25;r++) nbk[r]=0;
    for(int k=0;k<nlo;k++){
      int m=lo_mask[k]; u64 s=0;
      for(int i=0;i<20;i++) if(m>>i&1){ s+=t[i]; if(s>=M)s-=M; }
      u64 r6=s%P6; // = 1822 + 5^5 a
      if(r6%P5!=1822){fprintf(stderr,"lo fail\n");return 1;}
      int a=(int)(r6/P5); int d=(5-a)%5;
      const int*ml=midlist[d]; int n=nmid[d];
      for(int j=0;j<n;j++){
        u64 x=s+smid[ml[j]]; if(x>=M)x-=M;
        u64 v=(x-1822)/P6;
        // (x-1822)%P6==0 guaranteed by construction; spot-check
        u64 rho=v%25, w=v/25;
        bk[rho][nbk[rho]++]=(uint32_t)w;
      }
    }
    uint64_t mask[2]={0,0}; int nbad=0;
    for(int rho=0;rho<25;rho++){
      u64 *X=B; memset(X,0,(NW+2)*8);
      { const uint32_t*q=bk[rho]; int n=nbk[rho]; for(int j=0;j<n;j++){ u64 w=q[j]; X[w>>6]|=1ULL<<(w&63);} }
      for(int i=35;i<NT;i++){
        u64 sh=(t[i]/P8)%N; if(!sh) continue;
        memcpy(T,X,(NW+2)*8);
        // X |= rot(T,sh): X[k]|=T[(k-sh) mod N]
        or_range(X,sh,T,0,N-sh);
        or_range(X,0,T,N-sh,sh);
      }
      // find bad deltas: zero bits w<N, class delta=w%5
      int badd=0; u64 cntz[5]={0,0,0,0,0};
      for(u64 wi=0;wi<NW;wi++){
        u64 z=~X[wi]; if(wi==NW-1 && (N&63)) z&=((1ULL<<(N&63))-1);
        while(z){ int b=__builtin_ctzll(z); z&=z-1; u64 w=wi*64+b; badd|=1<<(w%5); cntz[w%5]++; }
        if(!detail && badd==31) break;
      }
      for(int dl=0;dl<5;dl++) if(badd>>dl&1){ int cls=rho+25*dl; mask[cls>>6]|=1ULL<<(cls&63); nbad++;
        if(detail) printf("u=%llu bad class %d: %llu of 390625 y uncovered\n",(unsigned long long)u,cls,(unsigned long long)cntz[dl]); }
    }
    uint32_t rec[2]={(uint32_t)u,(uint32_t)nbad};
    fwrite(rec,4,2,fo); fwrite(mask,8,2,fo);
    hist[nbad]++; nu++; if(nbad>maxbad){maxbad=nbad;argmax=u;}
    if(detail) printf("u=%llu nbad=%d\n",(unsigned long long)u,nbad);
  }
  fclose(fo);
  printf("range %llu %llu: nu=%llu maxbad=%d at u=%llu hist:",(unsigned long long)u0,(unsigned long long)u1,(unsigned long long)nu,maxbad,(unsigned long long)argmax);
  for(int i=0;i<=125;i++) if(hist[i]) printf(" %d:%llu",i,(unsigned long long)hist[i]);
  printf("\n");
  return 0;
}

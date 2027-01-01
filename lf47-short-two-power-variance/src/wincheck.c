// wincheck: rounding-gap closure for ub2.c.
// For each odd prime N in the candidate windows, test whether N | X = 1+2^a-2^b-2^c for some a,b,c < R (X != 0).
// Windows: (G1) N in [2^56+1, 2^56+2^14]   (lcap>LP0 test near C = PLIM^2 = 2^56)
//          (G2) N in (H(m), H(m)+8) for m = 256..818 (H(m) = (20m)^4 < 2^56; Cbig <= Hm test, 53-bit truncation)
// Only primes matter (cofactor has no prime factor <= 2^28 and is < (2^28+1)^2). Prints every hit.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef uint64_t u64; typedef unsigned __int128 u128;
static u64 mulmod(u64 a,u64 b,u64 n){ return (u64)((u128)a*b%n); }
static u64 powmod(u64 a,u64 e,u64 n){ u64 r=1%n; a%=n; while(e){ if(e&1) r=mulmod(r,a,n); a=mulmod(a,a,n); e>>=1;} return r; }
static int isprime(u64 n){ if(n<2) return 0; static const u64 sp[]={2,3,5,7,11,13,17,19,23,29,31,37};
  for(int i=0;i<12;i++){ if(n%sp[i]==0) return n==sp[i]; }
  u64 d=n-1; int s=0; while(!(d&1)){d>>=1;s++;}
  for(int i=0;i<12;i++){ u64 x=powmod(sp[i],d,n); if(x==1||x==n-1) continue; int ok=0; for(int r=1;r<s;r++){ x=mulmod(x,x,n); if(x==n-1){ok=1;break;} } if(!ok) return 0; }
  return 1; }
#define R 1023
#define HS 4096
static long hits=0, tested=0;
static void test(u64 N,const char*tag){
  if(!isprime(N)) return; tested++;
  static u64 r[R]; static u64 hk[HS]; static int ha[HS]; memset(hk,0,sizeof hk);
  r[0]=1; for(int a=1;a<R;a++){ r[a]=r[a-1]*2; if(r[a]>=N) r[a]-=N; }
  for(int a=0;a<R;a++){ u64 v=r[a]; unsigned h=(unsigned)((v*0x9E3779B97F4A7C15ULL)>>52); while(hk[h] && hk[h]!=v) h=(h+1)&(HS-1); if(!hk[h]){hk[h]=v; ha[h]=a;} }
  for(int c=0;c<R;c++) for(int b=0;b<=c;b++){ u64 t=r[b]+r[c]; t%=N; t=(t+N-1)%N; if(t==0) continue;
    unsigned h=(unsigned)((t*0x9E3779B97F4A7C15ULL)>>52);
    while(hk[h]){ if(hk[h]==t){ // all a with 2^a == t (mod N), a<R
          for(int a=0;a<R;a++) if(r[a]==t){ if((a==b&&c==0)||(a==c&&b==0)) continue; hits++; printf("HIT %s N=%llu a=%d b=%d c=%d\n",tag,(unsigned long long)N,a,b,c); }
          break; } h=(h+1)&(HS-1); } }
}
int main(void){
  u64 P2=1ULL<<56;
  for(u64 N=P2+1; N<=P2+(1ULL<<14); N+=2) test(N,"G1");
  long t1=tested;
  for(int m=256;m<=818;m++){ u64 t=20ULL*m; u64 H=t*t*t*t; for(u64 N=H+1;N<H+8;N+=2) test(N,"G2"); }
  printf("primes tested: G1 %ld, G2 %ld; hits %ld\n",t1,tested-t1,hits);
  return 0; }

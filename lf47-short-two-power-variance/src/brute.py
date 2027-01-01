# brute-force exact C4 split for small m (all triples, exact factorisation, direct divisor enumeration)
# usage: python3 brute.py m   -> prints fractions of rhs: A, C3, C4, C4a_S1, C4b_S1, C4a_S2, C4b_S2
import sys, math, random
from math import gcd
def isprime(n):
    if n<2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%p==0: return n==p
    d=n-1; s=0
    while d%2==0: d//=2; s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True
def rho(n):
    if n%2==0: return 2
    while True:
        c=random.randrange(1,n); y=random.randrange(n); g=1; q=1; r=1
        f=lambda v:(v*v+c)%n
        x=y
        while g==1:
            x=y
            for _ in range(r): y=f(y)
            k=0
            while k<r and g==1:
                ys=y
                for _ in range(min(128,r-k)):
                    y=f(y); q=q*abs(x-y)%n
                g=gcd(q,n); k+=128
            r*=2
        if g==n:
            g=1
            while g==1: ys=f(ys); g=gcd(abs(x-ys),n)
        if g!=n: return g
def factor(n,out):
    if n==1: return
    for p in (3,5,7,11,13,17,19,23,29,31,37,41,43,47):
        while n%p==0: out[p]=out.get(p,0)+1; n//=p
    if n==1: return
    if isprime(n): out[n]=out.get(n,0)+1; return
    d=rho(n); factor(d,out); factor(n//d,out)
ordc={}
def order(p,K):
    if p in ordc: return ordc[p]
    x=1
    for k in range(1,K+1):
        x=2*x%p
        if x==1: ordc[p]=k; return k
    ordc[p]=0; return 0
m=int(sys.argv[1]); H=(20*m)**4; B=min((20*m+19)**64,2**m); D=H**2*2**(m//16+4); K=max(2*m,511)
tot=[0.0]*7
for c in range(m):
  for b in range(c+1):
    for a in range(m):
      if (a==b and c==0) or (a==c and b==0): continue
      X=abs(1+2**a-2**b-2**c)
      while X%2==0: X//=2
      fa={}; factor(X,fa)
      ps=sorted(fa)
      if any(p>H for p in ps): ps2=[p for p in ps if p<=H]
      else: ps2=ps
      w=(m-max(a,b,c))*(2 if b<c else 1)
      g1=gcd(abs(a-b),c); g2=gcd(abs(a-c),b); g3=gcd(a,abs(b-c))
      Q1=2**g1-1 if g1<256 else 1; Q2=2**g2-1 if g2<256 else 1
      Q3=2**g3+1 if (0<g3<256 and (a//g3)%2==1 and (abs(b-c)//g3)%2==1) else 1
      Q=math.lcm(math.lcm(Q1,Q2),Q3)
      # enumerate divisors of the H-smooth part (d with a prime > H excluded = C1)
      divs=[(1,1.0,True,True)]
      for p in ps2:
        o=order(p,K); s1=(1<=o<=2*m); s2=(1<=o<=511)
        new=[]
        for (d,f,a1,a2) in divs:
          pe=1
          for j in range(1,fa[p]+1):
            pe*=p
            fj=pe/((pe//p*(p-1))**2)
            new.append((d*pe,f*fj,a1 and s1,a2 and s2))
        divs+=new
      for (d,f,a1,a2) in divs:
        if not (H<d<=B and d<=D): continue
        if Q%d==0: tot[1]+=w*f; tot[0]+=w*f; continue
        tot[0]+=w*f; tot[2]+=w*f
        if a1: tot[3]+=w*f
        else: tot[4]+=w*f
        if a2: tot[5]+=w*f
        else: tot[6]+=w*f
pot=(11/12)*(m**3/4e8-1/20000); rhs=pot/80
print("m=%d rhs=%.6e"%(m,rhs))
print("A=%.6f C3=%.6f C4=%.6f | S1: C4a=%.6f C4b=%.6f | S2: C4a=%.6f C4b=%.6f"%tuple(t/rhs for t in tot))
print("RAW",m," ".join("%.9e"%t for t in tot))

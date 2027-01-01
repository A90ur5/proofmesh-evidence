# independent brute-force check of sieve.c on a small range (same prime list semantics)
import sys
from fractions import Fraction
m=int(sys.argv[1]); PLIM=int(sys.argv[2])
def primes(n):
    s=bytearray([1])*(n+1); s[0]=s[1]=0
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(3,n) if s[i]]
P=primes(PLIM)+sorted(set(int(l.split()[1]) for l in open('data/pf34.txt') if int(l.split()[1])>=PLIM))
H=(20*m)**4
def ordd(d):
    o=1;x=2%d
    while x!=1: x=x*2%d;o+=1
    return o
Z1=Fraction(0); Z2=Fraction(0)
for a in range(m):
    for b in range(m):
        for c in range(m):
            X=abs(1+2**a-2**b-2**c)
            if X==0: continue
            w=m-max(a,b,c)
            fac=[]
            for p in P:
                if p>X: break
                if X%p==0:
                    e=0
                    while X%p==0: X//=p; e+=1
                    fac.append((p,e))
            while X%2==0: X//=2
            if 1<X<PLIM*PLIM: fac.append((X,1))
            divs=[(1,1,0)]  # d, phi, omega
            for p,e in fac:
                new=[]
                for d,ph,om in divs:
                    pw=1
                    for j in range(1,e+1):
                        pw*=p
                        new.append((d*pw,ph*(p-1)*pw//p,om+1))
                divs+=new
            for d,ph,om in divs:
                if d>H: Z2+=w*Fraction(d,ph*ph)
                elif d>=65 and om>=2 and not (d<=m**3//2000000) and not (d<=m**4//10**7 and ordd(d)>=m):
                    Z1+=w*Fraction(d*d,ph*ph)
print(m,'Z1',float(Z1),'Z2',float(Z2))

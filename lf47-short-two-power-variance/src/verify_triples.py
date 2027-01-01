# Independent per-triple check of sieve.c dump lines "a b c w G tail" at a given m (pure Python, exact integers).
# usage: verify_triples.py m PLIM_bits dumpfile nrandom ntop
import sys, random
m=int(sys.argv[1]); PB=int(sys.argv[2]); PLIM=1<<PB; fn=sys.argv[3]; nr=int(sys.argv[4]); nt=int(sys.argv[5])
H=(20*m)**4; SC=1<<220
def primes(n):
    s=bytearray([1])*(n+1); s[0]=s[1]=0
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(3,n) if s[i]]
P=primes(PLIM)
EX=sorted(set(int(l.split()[1]) for l in open('data/pf34.txt') if int(l.split()[1])>=PLIM))
import heapq
def gen():
    for l in open(fn):
        t=l.split(); yield (int(t[0]),int(t[1]),int(t[2]),int(t[3]),float(t[4]),float(t[5]))
random.seed(12345)
res=[]; n=0
for r in gen():
    n+=1
    if len(res)<nr: res.append(r)
    else:
        j=random.randrange(n)
        if j<nr: res[j]=r
top1=heapq.nlargest(nt,gen(),key=lambda r:r[3]*r[4]); top2=heapq.nlargest(nt,gen(),key=lambda r:r[3]*r[5])
sel=res+top1+top2
print('rows',n,'top G triples',[(r[0],r[1],r[2]) for r in top1[:5]],'top tail',[(r[0],r[1],r[2]) for r in top2[:5]])
def ordd(d):
    o=1;x=2%d
    while x!=1: x=x*2%d;o+=1
    return o
bad=0
for (a,b,c,w,G,tail) in sel:
    X=abs(1+2**a-2**b-2**c); assert X>0
    M=max(a,b,c); mult=2 if b<c else 1; assert w==(m-M)*mult, (a,b,c,w)
    fac=[]
    for p in P+EX:
        if X%p==0:
            e=0
            while X%p==0: X//=p; e+=1
            fac.append((p,e))
    while X%2==0: X//=2
    if 1<X<PLIM*PLIM: fac.append((X,1))
    fac.sort()
    # divisors <= H by DFS
    G1=0  # numerator sum of (d/phi)^2 as exact fraction via floats is fine? use exact rational accumulation in scaled ints
    Fs=SC  # F scaled
    for p,e in fac:
        sm=SC; 
        for j in range(1,e+1): sm+= SC*p**j//((p**(j-1)*(p-1))**2)   # floor; relative error 2^-220
        Fs=Fs*sm//SC
    part=SC  # d=1
    Gs=0
    stack=[(0,1,1,0)]
    def rec(i,d,ph,om):
        global part,Gs
        for ii in range(i,len(fac)):
            p,e=fac[ii]
            if d*p>H: break
            dd=d; pp=ph
            for j in range(1,e+1):
                if dd*p>H: break
                dd*=p; pp=pp*(p-1) if j==1 else pp*p
                part+=SC*dd//(pp*pp)
                if om>=1 and dd>=65 and not (dd<=m**3//2000000) and not (dd<=m**4//10**7 and ordd(dd)>=m):
                    Gs+=SC*dd*dd//(pp*pp)
                rec(ii+1,dd,pp,om+1)
    rec(0,1,1,0)
    Gp=Gs/SC; tp=(Fs-part)/SC
    ok1=abs(Gp-G)<=1e-9*max(1,G); ok2=abs(tp-tail)<=1e-6*max(tail,1e-30)+1e-25
    if not(ok1 and ok2):
        bad+=1; print('MISMATCH',a,b,c,'G',G,Gp,'tail',tail,tp,fac)
print('checked',len(sel),'mismatches',bad)

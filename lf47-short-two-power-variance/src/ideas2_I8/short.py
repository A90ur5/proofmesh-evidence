# sample real triples, record odd short part X_S: primes <= 2m (+ prime powers); output divisor log-lists
import random, math, sys, pickle
def primes(n):
    s=bytearray([1])*(n+1); s[0]=s[1]=0
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(n+1) if s[i]]
m=int(sys.argv[1]); N=int(sys.argv[2]); random.seed(1)
P=[p for p in primes(2*m) if p>2]
out=[]
while len(out)<N:
    M=m-1-random.randrange(15)
    a,b,c=[random.randrange(M+1) for _ in range(3)]
    if max(a,b,c)!=M: continue
    X=abs(1+2**a-2**b-2**c)
    if X==0: continue
    while X%2==0: X//=2
    fac=[]
    for p in P:
        if X%p==0:
            k=0
            while X%p==0: X//=p;k+=1
            fac.append((p,k))
    divs=[1]
    for p,k in fac: divs=[d*p**i for d in divs for i in range(k+1)]
    out.append(sorted(math.log2(d) for d in divs))
pickle.dump(out,open(f"short{m}.pkl","wb"))
import statistics
print(m,N,"mean #div",statistics.mean(len(x) for x in out),"mean sum 1/e",statistics.mean(sum(2**-l for l in x) for x in out),
 "mean log2 XS",statistics.mean(x[-1] for x in out))

import sys, math, json
def sieve(n):
    s=bytearray([1])*(n+1); s[0]=s[1]=0
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return s
N=1<<21; s=sieve(N); P=[i for i in range(3,N) if s[i]]
spf=list(range(N+1))
for p in P:
    if p*p>N: break
    for q in range(p*p,N+1,p):
        if spf[q]==q: spf[q]=p
spf[2]=2
for q in range(4,N+1,2): spf[q]=2
def order(p):
    n=p-1; k=n; f=set(); x=n
    while x>1: f.add(spf[x]); x//=spf[x]
    for q in f:
        while k%q==0 and pow(2,k//q,p)==1: k//=q
    return k
ords={p:order(p) for p in P}
res={}
for m in (256,512,1023):
    row={}
    for t in range(8,21):
        tot=sum(1/p for p in P if (1<<t)<=p<(1<<(t+1)) and ords[p]>2*m)
        row[t]=tot
    res[m]=row
    print(m,{t:round(v/math.log((t+1)/t),3) for t,v in row.items()})
json.dump(res,open("cband.json","w"))

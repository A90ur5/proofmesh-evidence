# combined adversary: pairs granted for bands<=tA (factor K), first moments for bands<=tB, free (size only) above tB
import sys,math,pickle,json
from adv import setup,hist,gpoly,value
from math import log,log2
m=int(sys.argv[1]); tA=int(sys.argv[2]); tB=int(sys.argv[3]); K=float(sys.argv[4]); W=int(sys.argv[5])
CB={int(k):v for k,v in json.load(open("cband.json"))[str(m)].items()}
def c(t): return CB[t] if t in CB else log((t+1)/t)
short=hist(pickle.load(open(f"short{m}.pkl","rb")))
L,LD,Vb,Vrhs=setup(m); room=m-7-8.4
def alpha(n):
    ts=[t for t in n if n[t]>0]; a=1.0
    for t in ts: a=min(a,c(t)/n[t])
    for i,t in enumerate(ts):
        if t>tA: continue
        if n[t]>1: a=min(a,K*c(t)**2/(n[t]*(n[t]-1)))
        for s in ts[i+1:]:
            if s<=tA: a=min(a,K*c(t)*c(s)/(n[t]*n[s]))
    return a
t0=min(t for t in range(8,30) if c(t)>0)
iv={}
for t1 in range(t0,tB+1):
  for t2 in range(t1,min(t1+W,tB+1)):
    best=(0,)
    for la in [x/4 for x in range(0,80)]:
      al=2**-la
      for mode in (1,2):
        n={}; used=0
        for t in range(t1,t2+1):
          q=int(c(t)/al) if mode==1 else int(math.sqrt(K)*c(t)/math.sqrt(al))+1
          q=max(0,min(q,int((room-used)//(t+.5)))); n[t]=q; used+=q*(t+.5)
        if sum(n.values())==0: continue
        v=alpha(n)*value(n,short,L,LD)
        if v>best[0]: best=(v,dict((a,b) for a,b in n.items() if b),alpha(n))
    iv[(t1,t2)]=best
dp={t0-1:(0,[])}
for t in range(t0,tB+1):
  cand=[dp[t-1]]
  for t1 in range(t0,t+1):
    if (t1,t) in iv and iv[(t1,t)][0]>0: cand.append((dp[t1-1][0]+iv[(t1,t)][0],dp[t1-1][1]+[(t1,t,round(iv[(t1,t)][0],1),iv[(t1,t)][1],round(iv[(t1,t)][2],6))]))
  dp[t]=max(cand,key=lambda x:x[0])
vc,groups=dp[tB]
Sw=sum((m-M)*((M+1)**3-M**3) for M in range(m)); vf=(0,None)
for t in range(tB+1,int(L)+1):
    cache={}
    def G(n):
        if n not in cache: cache[n]=value({t:n},short,L,LD) if n>0 else 0
        return cache[n]
    v=sum((m-M)*((M+1)**3-M**3)*G(int(max(0,M+1-8.4)//(t+.5))) for M in range(m))/Sw
    if v>vf[0]: vf=(v,t)
tot=vc+vf[0]
print(f"m={m} pairs<=2^{tA+1} (K={K}) first<=2^{tB+1} free above: conc={vc:.1f} free={vf[0]:.1f}@t{vf[1]} TOTAL={tot:.1f} budget={Vb:.1f} ratio={tot/Vb:.2f}")
for g in groups:
    if g[2]>=0.5: print("   ",g)

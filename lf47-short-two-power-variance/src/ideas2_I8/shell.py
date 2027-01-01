# CONC with exact per-SHELL first moments: concentration only inside each shell M (room M+1-8.4 bits)
import sys,math,pickle,json
from adv import setup,hist,value
from math import log,log2
m=int(sys.argv[1]); M=int(sys.argv[2]); tB=int(sys.argv[3]); W=int(sys.argv[4])
CB={int(k):v for k,v in json.load(open("cband.json"))[str(m)].items()}
def c(t): return CB[t] if t in CB else log((t+1)/t)
short=hist(pickle.load(open(f"short{m}.pkl","rb")))
L,LD,Vb,Vrhs=setup(m); room=M+1-8.4
def alpha(n): return min([1.0]+[c(t)/n[t] for t in n if n[t]>0])
t0=min(t for t in range(8,30) if c(t)>0)
iv={}
for t1 in range(t0,tB+1):
  for t2 in range(t1,min(t1+W,tB+1)):
    best=(0,)
    for la in [x/4 for x in range(0,80)]:
      al=2**-la; n={}; used=0
      for t in range(t1,t2+1):
        q=int(c(t)/al); q=max(0,min(q,int((room-used)//(t+.5)))); n[t]=q; used+=q*(t+.5)
      if sum(n.values())==0: continue
      v=alpha(n)*value(n,short,L,LD)
      if v>best[0]: best=(v,n)
    iv[(t1,t2)]=best[0]
dp={t0-1:0}
for t in range(t0,tB+1):
  dp[t]=max([dp[t-1]]+[dp[t1-1]+iv[(t1,t)] for t1 in range(t0,t+1) if (t1,t) in iv])
print(M,dp[tB],flush=True)

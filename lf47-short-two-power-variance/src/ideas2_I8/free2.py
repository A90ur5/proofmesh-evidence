# free bands, properly weighted over M: triple with max M has room M+1-8.4 bits
import sys,math,pickle
from adv import *
m=int(sys.argv[1]); short=hist(pickle.load(open(f"short{m}.pkl","rb")))
L,LD,Vb,Vrhs=setup(m)
Sw=sum((m-M)*((M+1)**3-M**3) for M in range(m))
cache={}
def G(t,n):
    if (t,n) not in cache: cache[(t,n)]=value({t:n},short,L,LD) if n>0 else 0
    return cache[(t,n)]
for tf in [int(x) for x in sys.argv[2].split(",")]:
    best=(0,)
    for t in range(tf,int(L)+1):
        v=sum((m-M)*((M+1)**3-M**3)*G(t,int(max(0,M+1-8.4)//(t+.5))) for M in range(m))/Sw
        if v>best[0]: best=(v,t)
    print(f"m={m} tf={tf}: free value={best[0]:.1f} at t={best[1]} (budget {Vb:.1f})",flush=True)

# Latin layer c = (lam*a+mu*b) mod q, coords<m. Count collapse-relation edges inside layer:
# axis lines (excluded by construction), shift (a+s,b+s,c+s), skew (a,b,c)~(t,b+t,c+t), and b<->c-swapped versions
import sys
m=256;q=257
best=None
for lam in range(2,12):
  for mu in range(2,12):
    if (lam+mu)%q==1: continue
    pts={}
    for a in range(m):
      for b in range(m):
        c=(lam*a+mu*b)%q
        if c<m: pts[(a,b,c)]=1
    deg={}
    E=0
    for (a,b,c) in pts:
      for t in range(m):
        for P in ((t,b+t,c+t),(t,c+t,b+t)):
          if P!=(a,b,c) and P in pts: E+=1; deg[(a,b,c)]=deg.get((a,b,c),0)+1
      # shift
      for s in range(1,m):
        if (a+s,b+s,c+s) in pts: E+=1; deg[(a,b,c)]=deg.get((a,b,c),0)+1
    # greedy independent set
    order=sorted(pts,key=lambda x:deg.get(x,0)); 
    print(lam,mu,"layer",len(pts),"edges",E,"maxdeg",max(deg.values()) if deg else 0, flush=True)
    if lam*mu>20: sys.exit()

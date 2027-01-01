# I8 adversary: long-order primes concentrated on a set A of weight fraction alpha.
# Profile n_t = #long primes of size ~2^(t+0.5) per A-triple, t in bands.
# k=1: alpha*n_t <= c_t (first moments exact, c_t = sum_{p in [2^t,2^t+1)} 1/p ~ ln((t+1)/t))
# k=2: additionally alpha*n_t*n_s <= c_t*c_s (t!=s), alpha*n_t(n_t-1) <= c_t^2.
# value per A-triple: E_{X_S real}[ sum_{e|X_S} sum_{g long-subset, g>1} H/(eg) 1[H<eg<=D] ]
import math, pickle, sys, random
from math import comb, log2, log
def setup(m):
    L=log2((20*m)**4); LD=2*L+m/16+4
    Sw=sum((m-M)*((M+1)**3-M**3) for M in range(m))
    H=(20*m)**4
    Vb=0.6e-11*m**3*H/Sw          # budget in tau-units (H/d)
    Vrhs=(1/80)*(11/12)*(m**3/4e8-1/20000)*H/Sw
    return L,LD,Vb,Vrhs
def cband(t): return log((t+1)/t)
def gpoly(n):  # dict log2size->count over nonempty multisubsets
    poly={0.0:1}
    for t,k in n.items():
        if k==0: continue
        new={}
        for s,c in poly.items():
            for j in range(k+1):
                key=round(s+j*(t+0.5),3); new[key]=new.get(key,0)+c*comb(k,j)
        poly=new
    poly.pop(0.0,None); return poly
def hist(short):
    h={}
    for divs in short:
        for le in divs:
            k=round(le*4)/4; h[k]=h.get(k,0)+1/len(short)
    return sorted(h.items())
def value(n,short,L,LD):
    poly=gpoly(n); tot=0
    for le,w in short:
        for lg,c in poly.items():
            s=le+lg
            if L<s<=LD: tot+=w*c*2**(L-s)
    return tot
def alpha(n,k):
    a=min((cband(t)/k_ for t,k_ in n.items() if k_>0),default=1)
    if k>=2:
        ts=[t for t in n if n[t]>0]
        for i,t in enumerate(ts):
            if n[t]>1: a=min(a,cband(t)**2/(n[t]*(n[t]-1)))
            for s in ts[i+1:]: a=min(a,cband(t)*cband(s)/(n[t]*n[s]))
    return min(a,1.0)
def search(m,k,short,tmin,tmax,iters=4000,seed=0):
    L,LD,Vb,Vrhs=setup(m); random.seed(seed)
    room=m-7-8.4
    best=(0,None)
    for start in range(tmin,tmax+1):
        n={t:0 for t in range(tmin,tmax+1)}; n[start]=int(room//(start+.5))
        cur=alpha(n,k)*value(n,short,L,LD)
        for it in range(iters//(tmax-tmin+1)):
            n2=dict(n); t=random.randrange(tmin,tmax+1); s=random.randrange(tmin,tmax+1)
            d=random.choice([1,1,2,3])
            n2[t]=max(0,n2[t]-d); 
            used=sum(k_*(tt+.5) for tt,k_ in n2.items())
            add=int((room-used)//(s+.5)); n2[s]+=add
            if random.random()<0.3: n2[s]=max(0,n2[s]-random.randrange(3))
            v=alpha(n2,k)*value(n2,short,L,LD)
            if v>=cur: n,cur=n2,v
        if cur>best[0]: best=(cur,{t:k_ for t,k_ in n.items() if k_})
    return best,Vb,Vrhs
if __name__=="__main__":
    m=int(sys.argv[1]); k=int(sys.argv[2]); ns=int(sys.argv[3]) if len(sys.argv)>3 else 300
    short=hist(pickle.load(open(f"short{m}.pkl","rb"))[:ns])
    print("hist bins",len(short))
    tmin=math.ceil(log2(2*m+1)); tmax=int(sys.argv[4]) if len(sys.argv)>4 else 26
    (v,n),Vb,Vrhs=search(m,k,short,tmin,tmax)
    print(f"m={m} k={k} adv={v:.1f} budget(0.6e-11m^3)={Vb:.1f} RHS={Vrhs:.1f} ratio={v/Vb:.2f} profile={n} alpha={alpha(n,k):.3g}")

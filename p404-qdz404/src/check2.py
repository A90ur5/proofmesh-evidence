#!/usr/bin/env python3
# Independent second implementation (pure Python big-int bitsets, split at index 20 as in planner guidance).
# usage: check2.py u [u ...]   -> prints bad classes mod 125 for each u
import sys
M=5**17; N=5**12; FULL=(1<<N)-1
import os
NT=int(os.environ.get('NT','45'))  # test hook: only terms i<NT
def bad_classes(u, verbose=False):
    c=5**17-44+5**8*u
    # literal ascFactorial: c(c+1)...(c+i-1), exact integers
    t=[1]
    for i in range(44): t.append(t[-1]*(c+i))
    assert len(t)==45
    t=[x%M for x in t]
    for i in range(20,45): assert t[i]%5**5==0
    # tail set T ⊆ Z/5^12 of sums of subsets of {t_i/5^5 : 20<=i<45}
    T=1
    for i in range(20,NT):
        s=(t[i]//5**5)%N
        if s: T|=((T<<s)|(T>>(N-s)))&FULL
    # prefix subsets
    U=0; npre=0
    sums=[0]*(1<<20)
    for m in range(1,1<<20):
        low=m&-m
        sums[m]=(sums[m^low]+t[low.bit_length()-1])%M
    for m in range(1<<20):
        s=sums[m]
        d=(1822-s)%M
        if d%5**5: continue
        npre+=1
        k=(d//5**5)%N      # need tau ≡ k+5y (mod 5^12), tau in T
        # rotate T down by k: bit j of R = bit (j+k) mod N of T
        R=((T>>k)|(T<<(N-k)))&FULL if k else T
        U|=R
    del sums
    # y covered iff bit 5y of U set
    bad=set(); nbad_y=0; per={}
    b=U.to_bytes((N+7)//8,'little')
    for y in range(5**11):
        j=5*y
        if not (b[j>>3]>>(j&7))&1:
            bad.add(y%125); nbad_y+=1; per[y%125]=per.get(y%125,0)+1
    if verbose: print(f"u={u}: prefix masks={npre} |T|={bin(T).count('1')} uncovered y={nbad_y}")
    if verbose and per and os.environ.get('PER'): print('per-class', sorted(per.items()))
    return sorted(bad)
if __name__=="__main__":
    for a in sys.argv[1:]:
        u=int(a); r=bad_classes(u,True)
        print(f"u={u} nbad={len(r)} bad={r}",flush=True)

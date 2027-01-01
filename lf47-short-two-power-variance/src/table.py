#!/usr/bin/env python3
# Build the zone2 computer-upper-bound table from ub2/ub outputs. Exact RHS ratios (Fractions).
# Also recomputes the global no-hit terms g1, g2 (ub2.c lines 185-187) to check the printed values and to
# replace the broken g2 of the older ub.c run (ub28.out, negative g2 from pow(1+x,r)-1-r*x cancellation).
import re, sys, math, os
from fractions import Fraction as Fr
D = os.path.dirname(os.path.abspath(__file__)) + '/..'
pat = re.compile(r'^(\d+) Z1 .*\| Z2 lhs>=(\S+) rhs=(\S+) ratio=.*UPPER: sieved (\S+) \+ U1 (\S+) \+ U2 (\S+) \+ nohit (\S+)/(\S+) = (\S+) of rhs')
def parse(fn):
    out = []
    for line in open(fn):
        mm = pat.match(line)
        if mm:
            g = mm.groups(); out.append(dict(m=int(g[0]), sieved=float(g[3]), U1=float(g[4]), U2=float(g[5]), g1=float(g[6]), g2=float(g[7]), u=float(g[8])))
    return out
def rhs(m): return Fr(11, 12) * (Fr(m**3, 400000000) - Fr(1, 20000)) / 80
def nohit(m, m0, plim):
    H = float((20*m0)**4) if m0 else float((20*m)**4)
    lH0 = math.log2(float((20*m0)**4)); lP = math.log2(plim); eps = 3.0/plim; x = (1+eps)/plim
    g1 = g2 = 0.0
    for M in range(m):
        cnt = 3.0*M*M + 3.0*M + 1; w = m - M
        rhoH = max(2**(1/8)/(lH0-0.125), 1.0/lH0)
        g1 += cnt*w*(1+eps)*(M+1)*rhoH/H
        r = math.floor((M+1)/lP); g2 += cnt*w*(r*(r-1)/2*x*x*(1+1e-6) if r >= 2 else 0)
    r2 = float(rhs(m)); return g1/r2, g2/r2
SAFE = Fr(1000001, 1000000)   # safety factor for floating-point rounding (audit: actual bound < 1e-9 relative)
rows = []
# per-m runs: (file, MLO of the run (H0 for lH0), plim, fix_g2)
perm = [('out/zone2_blocks/chk256.out', 256, 2**28, False), ('out/zone2_blocks/ub28.out', 256, 2**28, True), ('out/zone2_blocks/ub512.out', 500, 2**28, False)]
seen = set()
for fn, mlo, plim, fix in perm:
    p = os.path.join(D, fn)
    if not os.path.exists(p): continue
    for r in parse(p):
        if r['m'] in seen: continue
        # H in per-m mode is H(m) itself; lH0 uses H(MLO)
        H = float((20*r['m'])**4); lH0 = math.log2(float((20*mlo)**4)); lP = 28.0; eps = 3.0/plim; x = (1+eps)/plim
        g1 = g2 = 0.0
        for M in range(r['m']):
            cnt = 3.0*M*M+3.0*M+1; w = r['m']-M; rhoH = max(2**(1/8)/(lH0-0.125), 1.0/lH0)
            g1 += cnt*w*(1+eps)*(M+1)*rhoH/H; rr = math.floor((M+1)/lP); g2 += cnt*w*(rr*(rr-1)/2*x*x*(1+1e-6) if rr >= 2 else 0)
        r2 = float(rhs(r['m'])); g1, g2 = g1/r2, g2/r2
        u = r['u'] - r['g2'] + g2 if fix else r['u']
        rows.append(('per-m', r['m'], r['m'], r['sieved'], r['U1'], r['U2'], r['g1'], g2 if fix else r['g2'], u, Fr(1), Fr(u).limit_denominator(10**9), fn, g1, g2))
        seen.add(r['m'])
blocks = [('out/zone2_blocks/blk367.out', 301, 367), ('out/zone2_blocks/blk449.out', 368, 449), ('out/zone2_blocks/blk499.out', 450, 499),
          ('out/zone2_blocks/blk690.out', 513, 690), ('out/zone2_blocks/blk930.out', 691, 930), ('out/zone2_blocks/blk1023.out', 931, 1023)]
for fn, m0, m1 in blocks:
    p = os.path.join(D, fn)
    if not os.path.exists(p): continue
    for r in parse(p):
        H = float((20*m0)**4); lH0 = math.log2(H); lP = 28.0; eps = 3.0/2**28; x = (1+eps)/2**28
        g1 = g2 = 0.0
        for M in range(m1):
            cnt = 3.0*M*M+3.0*M+1; w = m1-M; rhoH = max(2**(1/8)/(lH0-0.125), 1.0/lH0)
            g1 += cnt*w*(1+eps)*(M+1)*rhoH/H; rr = math.floor((M+1)/lP); g2 += cnt*w*(rr*(rr-1)/2*x*x*(1+1e-6) if rr >= 2 else 0)
        r2 = float(rhs(m1)); g1, g2 = g1/r2, g2/r2
        ratio = rhs(m1)/rhs(m0)
        rows.append(('block', m0, m1, r['sieved'], r['U1'], r['U2'], r['g1'], r['g2'], r['u'], ratio, Fr(r['u']).limit_denominator(10**9)*ratio, fn, g1, g2))
rows.sort(key=lambda t: t[1])
print('%-6s %5s %5s %8s %8s %9s %8s %9s %8s %13s %9s %s' % ('kind','m0','m1','sieved','U1','U2','nohitG1','nohitG2','u','RHS1/RHS0','product','check(g1,g2 recomputed)'))
for k, m0, m1, s, u1, u2, g1, g2, u, ratio, prod, fn, g1c, g2c in rows:
    if k == 'per-m': prod = Fr(u).limit_denominator(10**9)
    sumc = s+u1+u2+g1+g2
    print('%-6s %5d %5d %8.5f %8.5f %9.6f %8.5f %9.6f %8.5f %13.9f %9.5f  g1 %.5f g2 %.6f sum %.5f %s %s' % (k, m0, m1, s, u1, u2, g1, g2, u, float(ratio), float(prod), g1c, g2c, sumc,
          'OK' if float(prod*SAFE) < 1 else 'FAIL', os.path.basename(fn)))
covered = set()
for k, m0, m1, *rest in rows:
    prod = rest[7] if k == 'block' else Fr(rest[5]).limit_denominator(10**9)
    if float(prod*SAFE) < 1: covered.update(range(m0, m1+1))
gaps = [m for m in range(256, 1024) if m not in covered]
def ranges(L):
    out = []; 
    for m in L:
        if out and out[-1][1] == m-1: out[-1][1] = m
        else: out.append([m, m])
    return out
print('covered m in [256,1023]:', len(covered & set(range(256, 1024))), 'of 768; gaps:', ranges(gaps))

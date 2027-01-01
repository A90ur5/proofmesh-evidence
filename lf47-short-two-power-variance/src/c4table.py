#!/usr/bin/env python3
# Table of the C4a / C4b block upper bounds from c4blk outputs (RAWB lines). usage: c4table.py DIR
# For m0 <= m <= m1: C4x(m) <= (block sum) and budget_x * RHS(m) >= budget_x * RHS(m0); so a block is closed when
# (block sum) * (1 + 1e-6) <= budget_x * RHS(m0). RHS(m0) is recomputed here exactly (Fractions) and compared.
import sys, glob, os, re
from fractions import Fraction as Fr
rows = []
for f in sorted(glob.glob(os.path.join(sys.argv[1], 'blk_*.out'))):
    for l in open(f):
        if l.startswith('RAWB'):
            t = l.split(); m0, m1, K0, K1 = map(int, t[1:5]); A, QP, ca, cb, U1, U2, G2, rhs = map(float, t[5:13])
            rows.append((m0, m1, K0, K1, A, QP, ca, cb, U1, U2, G2, rhs, os.path.basename(f)))
rows.sort()
print("%5s %5s %5s %5s | %9s %9s | %9s %9s %9s %9s %9s | %7s %7s | %s" % ("m0","m1","K0","K1","C4a_UB","use(0.20)","C4b_siev","U1","U2","G2","C4b_UB","use(.15)","maxuse","file"))
cov = set(); worst = (0, None)
for (m0, m1, K0, K1, A, QP, ca, cb, U1, U2, G2, rhs, fn) in rows:
    pot = Fr(11, 12) * (Fr(m0**3, 400000000) - Fr(1, 20000)); R = pot / 80
    assert abs(float(R) / rhs - 1) < 1e-8, (m0, float(R), rhs)
    R = float(R); ua = ca * (1 + 1e-6) / R; ub = (cb + U1 + U2 + G2) * (1 + 1e-6) / R
    ra, rb = ua / 0.20, ub / 0.15
    worst = max(worst, (max(ra, rb), (m0, m1)))
    print("%5d %5d %5d %5d | %9.5f %9.4f | %9.5f %9.5f %9.6f %9.6f %9.5f | %7.4f %7.4f | %s" % (m0, m1, K0, K1, ua, ra, cb / R, U1 / R, U2 / R, G2 / R, ub, rb, max(ra, rb), fn))
    cov |= set(range(m0, m1 + 1))
gaps = sorted(set(range(256, 1024)) - cov)
print("covered m in [256,1023]: %d of 768; gaps: %s" % (len(cov & set(range(256, 1024))), gaps[:20]))
print("largest use of a budget: %.4f in block %s" % worst)

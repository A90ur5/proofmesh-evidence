#!/usr/bin/env python3
# Exact zone2-type sum for small m (brute-force factorisation), to test ub2.c's UPPER direction.
# usage: exact_small.py m H0M   -> prints sum_{a,b,c<m} (m-max) * sum_{d | X, d odd, d > (20*H0M)^4} d/phi(d)^2 and ratio to rhs(m)
import sys, math, random
from math import gcd
def is_prime(n):
    if n < 2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % p == 0: return n == p
    d = n-1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37,41):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True
def rho(n):
    if n % 2 == 0: return 2
    while True:
        y = random.randrange(1, n); c = random.randrange(1, n); m = 128; g = r = q = 1
        while g == 1:
            x = y
            for _ in range(r): y = (y*y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r-k)): y = (y*y + c) % n; q = q*abs(x-y) % n
                g = gcd(q, n); k += m
            r *= 2
        if g == n:
            g = 1
            while g == 1: ys = (ys*ys + c) % n; g = gcd(abs(x-ys), n)
        if g != n: return g
def factor(n, out):
    if n == 1: return
    for p in (3,5,7,11,13,17,19,23,29,31,37,41,43,47):
        while n % p == 0: out[p] = out.get(p, 0)+1; n //= p
    if n == 1: return
    if is_prime(n): out[n] = out.get(n, 0)+1; return
    d = rho(n); factor(d, out); factor(n//d, out)
m = int(sys.argv[1]); H = (20*int(sys.argv[2]))**4
cache = {}
def z2(X):
    X = abs(X)
    if X == 0: return 0.0
    while X % 2 == 0: X //= 2
    if X in cache: return cache[X]
    fac = {}; factor(X, fac)
    divs = [(1, 1.0)]
    for p, e in fac.items():
        new = []
        for d, f in divs:
            pe = 1
            for j in range(1, e+1):
                pe *= p; new.append((d*pe, f * pe / (pe//p*(p-1))**2))
        divs += new
    s = sum(f for d, f in divs if d > H); cache[X] = s; return s
tot = 0.0
for a in range(m):
    for b in range(m):
        for c in range(b, m):
            w = (m - max(a, b, c)) * (2 if b < c else 1)
            tot += w * z2(1 + 2**a - 2**b - 2**c)
rhs = 11/12*(m**3/4e8 - 1/20000)/80
print("m=%d H0M=%s LHS=%.12e rhs=%.12e ratio=%.6f" % (m, sys.argv[2], tot, rhs, tot/rhs))

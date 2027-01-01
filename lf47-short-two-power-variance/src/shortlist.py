# Build the list of "short" primes from the factordb factorisations of 2^k - 1, k = 1..1024.
# usage: python3 shortlist.py fdb_2k-1_factors.txt OUT_short.txt [KMAXFILE]
#   checks: every k = 1..1024 present with status FF or P (k=1: Unit); every listed factor below 2^64 is prime
#   (deterministic Miller-Rabin), every larger factor passes a 12-base strong probable-prime test, the product of the listed factors equals 2^k - 1 exactly.
#   OUT: lines "ord p" for every prime p < 2^62 with ord_p(2) <= 1024 (= every prime factor < 2^62 of some 2^k-1, k <= 1024).
import sys
def isprime(n):
    if n < 2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % p == 0: return n == p
    d = n-1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):   # deterministic for n < 3.3e24
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True
def order(p, k):  # ord_p(2), knowing p | 2^k - 1
    o = k
    for q in sorted(set(f for f in range(2, k+1) if k % f == 0 and all(f % r for r in range(2, int(f**.5)+1)))):
        while o % q == 0 and pow(2, o//q, p) == 1: o //= q
    return o
rows = {}
for l in open(sys.argv[1]):
    t = l.split(); k = int(t[0]); rows[k] = (t[1], t[2:])
bad = [k for k in range(1, 1025) if k not in rows or (rows[k][0] not in ('FF', 'P') and k != 1)]
print("k missing or not fully factored:", bad)
short = {}
nf = 0; nbig = [0]
for k in range(2, 1025):
    if k not in rows: continue
    st, fs = rows[k]; prod = 1
    for f in fs:
        p, e = f.split('^'); p = int(p); e = int(e); prod *= p**e; nf += 1
        if not isprime(p): print("NOT PRIME" if p < 2**64 else "NOT PRP", k, p)   # >= 2^64: strong probable-prime test, 12 bases
        if p >= 2**64: nbig[0] += 1
        if p < 2**62:
            o = order(p, k); assert pow(2, o, p) == 1
            short[p] = o
    if prod != 2**k - 1: print("PRODUCT MISMATCH k=", k)
print("factors read", nf, "of which >= 2^64 (PRP-tested only):", nbig[0], "distinct primes < 2^62 of order <= 1024:", len(short))
with open(sys.argv[2], 'w') as out:
    for p in sorted(short): out.write("%d %d\n" % (short[p], p))

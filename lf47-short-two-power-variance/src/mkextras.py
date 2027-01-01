# extras list for c4blk: union of data/pf34.txt, data/ex62.txt and data/short_primes_ord_le_1024.txt.
# Every entry is re-tested prime (deterministic Miller-Rabin, valid below 3.3e24) and must be < 2^62.
# usage: python3 src/mkextras.py > data/extras_c4blk.txt      (output lines "0 p"; c4blk ignores the first field)
import sys
def isprime(n):
    if n < 2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % p == 0: return n == p
    d = n-1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True
S = set()
for f in ('data/pf34.txt', 'data/ex62.txt', 'data/short_primes_ord_le_1024.txt'):
    for l in open(f):
        a, b = l.split()
        p = int(b) if f != 'data/short_primes_ord_le_1024.txt' else int(b)
        S.add(p)
bad = [p for p in S if not isprime(p) or p >= 2**62]
if bad: sys.exit("bad entries: %s" % bad[:10])
for p in sorted(S): print(0, p)
print("extras: %d primes, all verified" % len(S), file=sys.stderr)

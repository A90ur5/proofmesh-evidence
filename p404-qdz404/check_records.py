#!/usr/bin/env python3
"""Check the published records file without recomputing anything.
Each record = (u: uint32, nbad: uint32, badmask: 2 x uint64), little-endian, 24 bytes, chunks in order 0..249.
Confirms: every u < 5^9 with 5 ∤ u appears exactly once, nothing else appears, and every nbad = 0 / mask = 0."""
import lzma, struct, sys, os
p = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results', 'records_all.bin.xz')
data = lzma.open(p).read()
assert len(data) % 24 == 0
seen = bytearray(5**9)
bad = 0
for off in range(0, len(data), 24):
    u, nbad, m0, m1 = struct.unpack_from('<IIQQ', data, off)
    assert u < 5**9 and u % 5 != 0, u
    assert not seen[u], f'duplicate u={u}'
    seen[u] = 1
    if nbad or m0 or m1: bad += 1; print('u', u, 'nbad', nbad)
missing = sum(1 for u in range(5**9) if u % 5 and not seen[u])
print(f'records: {len(data)//24}  missing centres: {missing}  centres with bad classes: {bad}')
sys.exit(0 if (missing == 0 and bad == 0 and len(data)//24 == 4 * 5**8) else 1)

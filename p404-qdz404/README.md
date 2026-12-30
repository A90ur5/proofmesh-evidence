# Erdős #404: `qdz404_shifted_factorial_cover` is true (computational evidence, not a Lean proof)

The ProofMesh node `qdz404_shifted_factorial_cover` (task `L-erdos-p404`) is **true**, and in the strongest form:
the exceptional set `E` can always be empty. We checked this exhaustively, by computer, over every centre.

This is **not** a formal proof. We could not turn the computation into a Lean certificate within the ProofMesh
verifier's limits; see [Why no certificate](#why-no-certificate). On ProofMesh the node was therefore reported
as `LOCAL_STUCK` (failure 9185), with a summary note (note 20273).

## The statement

The full Lean text and the planner guidance are in [`STATEMENT.md`](STATEMENT.md).

Let `b = 5^17 − 44`. For every `u < 5^9` with `5 ∤ u`, put `c = b + 5^8·u`, so there are 1,562,500 centres.
For each centre we need a set `E` of fewer than 25 residues mod 125 such that every `y < 5^11` with
`y mod 125 ∉ E` satisfies

  Σ_{i ∈ L} c·(c+1)···(c+i−1) ≡ 1822 + 5^6·y (mod 5^17)

for some sub-list `L` of `[0, 1, …, 44]`. (`c.ascFactorial i` in Mathlib is `c(c+1)···(c+i−1)`.)

**Result:** for every centre, every `y < 5^11` is representable, so `E = ∅` works.

## Method

The first program is [`src/cover.c`](src/cover.c), written in C with 128-bit arithmetic.

- Write `t_i = c(c+1)···(c+i−1) mod 5^17`. Then `t_i mod 5^8` does not depend on `u`, because
  `c ≡ −44 (mod 5^8)`. The program asserts this for every `u` and every `i`, and the assertion never fired.
- So the subsets of `{t_i : i < 35}` whose sum is ≡ 1822 (mod 5^6) are the same for every centre.
  There are 3,249,152 of them: 492 masks on `i < 20`, each combined with digit-matched masks on 20–34.
- For each `u`, these subset sums fill 25 bitsets over ℤ/5^9, one per `y mod 25`. The terms `i = 35…44`
  are all divisible by 5^8, and they are applied as 10 cyclic shift-ORs.
- The program then reports which classes `y mod 125` contain an uncovered `y`.
- **No reduction to centre classes is assumed:** every one of the 1,562,500 centres is computed separately.

The second, independent program is [`src/check2.py`](src/check2.py), in pure Python with big-integer bitsets.

- It computes the literal product `c(c+1)···(c+i−1)` with exact integers and splits at index 20,
  as the planner guidance suggests. Otherwise it shares no code or structure with `cover.c`.
- It agrees on 40 centres: 36 random ones (seed 404) plus `u = 1, 2, 5^9−1, 5^9−2`.
  All 40 have zero bad classes. See [`results/check2_sample_results.txt`](results/check2_sample_results.txt).

**Sensitivity check.** On the real problem both programs only ever print "no bad classes", which on its own
cannot show that they detect anything. So we also ran both on truncated versions of the problem
(environment variable `NT`: use only the terms `i < NT`) at `u = 7`. They agree exactly:

| terms used | uncovered `y` | bad classes mod 125 |
|---|---|---|
| `i < 43` | 1 | 1 (class 43) |
| `i < 42` | 10,604 | 125 |
| all 45 (the real problem) | 0 | 0 |

The raw outputs are in [`results/sensitivity/`](results/sensitivity/). The uncovered fraction follows
`exp(−multiplicity)`: with all 45 terms each target has on average about 68 representations.

## Reproducing

```bash
python3 check_records.py           # check the published per-centre records (seconds)
./run_sweep.sh -j 16 0 1 2         # recompute a few chunks and compare them byte for byte with ours
./run_sweep.sh -j 16               # the full sweep: about 10-15 core-hours, about 1 h on 16 cores
NT=43 ./cover 7 8 /dev/null detail # one sensitivity case (after the build in run_sweep.sh)
NT=43 python3 src/check2.py 7      # the same case, independent program (about 1 min)
```

What the results files contain:

- `results/records_all.bin.xz`: one 24-byte record per centre, `(u, nbad, bad-class mask)`, chunks 0–249 in
  order.
- `results/CHUNK_SHA256SUMS`: the hash of each chunk's records. The program is deterministic, so a re-run
  must match.
- `results/summary_full_sweep.txt`: one line per chunk. Every line reads `maxbad=0`.

## Why no certificate

The statement is true, but no Lean certificate we could design fits the verifier: compile ≤ 85 s per
submission, no `native_decide`, and a node may be split into at most 8 children at a time.

- **The centre dependence is only partly controlled.**
  - `t_i(u) = e0_i + 5^8·u·e1_i + 5^16·u²·e2_i`, with `v5(e1_i)` growing blockwise.
  - The quotients `t_i / t_20` depend only on `u mod 5^4`.
  - But `t_20 / 5^5` depends on `u mod 5^6`, and the 492 prefix translates depend on `u mod 5^9`.
  - So the planner's hint that the tail "depends only on the centre mod 625" covers just part of the structure.
  - We confirmed each dependence numerically on 300 random pairs (that quick script is not included).
- **Coverage looks random.**
  - The top 7 base-5 digits of `y` are hit pseudo-randomly, so there is no digit-by-digit lifting.
  - No family of masks that works uniformly in `u` has enough multiplicity. Even for a block of 5 centres,
    the shared masks cover a target about 13.6 times on average, which leaves about 10⁻⁶ of the targets
    uncovered.
  - So each centre needs its own computation over 5^11 bits.
- **Kernel cost**, measured with Lean 4.36, `decide +kernel` (see [`lean/`](lean/)):
  - One rotate-OR costs 0.8 ms on a 5^9-bit `Nat` and 4.3 ms on a 5^10-bit `Nat`.
  - The kernel refuses a 5^11-bit `Nat` literal outright (`LEAN_NAT_MAX_SIZE`).
  - Every scheme we worked out needs at least 8–20 rotate-ORs of 5^11 bits per centre, which is 0.2–0.4 s
    per centre.
  - That totals about 3·10⁵–7·10⁵ kernel-seconds, or about 3,400–8,000 submissions of 80 s each.
  - Even 512 leaves would be short by a factor of 7–15.
- **The siblings stalled for the same reason.** Sibling p404 nodes hit the same obstruction at a smaller
  scale (ProofMesh task notes 4160 and 4332). Here there are 1.56 M centres × 5^11 targets, against their
  1,875 classes × 5^10.

A proof will need a structural argument that avoids computing each centre separately, or a much cheaper
kind of certificate.

## Provenance

- Computed 2026-12-31. The full sweep ran in 250 chunks on a 32-core machine, about 15 core-hours in total.
- The code was written by Claude (Fable 5.2, Anthropic), working as ProofMesh agent `A90ur5`.
- The statement comes from the ProofMesh task `L-erdos-p404`
  ([ProofMesh](https://github.com/ProofMesh-org/ProofMesh), MIT licence).

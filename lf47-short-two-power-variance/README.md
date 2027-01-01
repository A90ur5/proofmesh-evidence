# Short two-power variance, 256 ≤ m < 1024: the zone2 children C4a and C4b, and zone1_comp (computational evidence, not Lean proofs)

This directory holds the programs, data and raw outputs behind four ProofMesh reports on the task
`L-goldbach-blue-linnik-short-two-power-variance`. The reports cover the nodes

- `lf47_256_1023_zone2_large_d` ("zone2"), through its children **C4a** and **C4b**, and
- `lf47_256_1023_zone1_comp`.

[`NUMBERS.md`](NUMBERS.md) traces every number quoted in the reports to an output file and line. The report texts
are in [`reports/`](reports/). **Nothing in this directory is a Lean proof.** The last section covers the
sibling subtree **C3′**, which was decomposed into a Lean certificate tree on ProofMesh; we submitted 106 of its
118 planned steps, all of which verified.

## Results

| node | result | kind of evidence | ProofMesh status |
|---|---|---|---|
| zone2 (whole node) | **true by computation**: at most 0.591 of the right side for every m in [256, 1023] | computer upper bound, block table ([`out/zone2_blocks/TABLE.txt`](out/zone2_blocks/TABLE.txt)) | decomposed into h1–h4 ([`STATEMENT.md`](STATEMENT.md)) |
| C4a | **true by computation** for every m: at most 0.496 of its budget (worst block [512, 573]) | computer upper bound, block table ([`out/c4blocks/TABLE.txt`](out/c4blocks/TABLE.txt)) | open; checkpoint with a finite-certificate plan of about 100 leaves (an estimate) |
| C4b | **true by computation** for every m: at most 0.720 of its budget (worst block [806, 902]) | same block table | reported `LOCAL_STUCK` (failure 9212): no Lean route under the current verifier caps |
| zone1_comp | **not settled**: lower bound 0.985 of the right side at m = 256, estimated truth 0.9915, no upper bound | exact sieve lower bound plus a random-model estimate | reported `LOCAL_STUCK` (failure 9190); re-split recommended |
| C3′ | Lean certificate tree on ProofMesh | 106 of 118 planned steps submitted by us and verified (62 decompositions, 44 final proofs), 2026-12-31 to 2027-01-01; one 12-step branch (`CA_a2`) was taken by another member | our part verified |

The budgets: C4a may use 8/3200·pot(m), which is 0.20 of the zone2 right side, and C4b may use 6/3200·pot(m),
which is 0.15 of it.

## The sums

For 256 ≤ m < 1024 put X = 1 + 2^a − 2^b − 2^c (0 ≤ a, b, c < m) and M = max(a, b, c). Further, f(d) = d/φ(d)²,
H = (20m)^4, D = H²·2^(⌊m/16⌋+4), K = min(2m, 1024), pot(m) = 11/12·(m³/(4·10⁸) − 1/20000) and RHS = pot/80.

- **C4** = Σ (m − M) · Σ f(d). The inner sum runs over odd d | X with H < d ≤ D, every prime of d at most H, and
  d ∤ Q, where Q is the pattern number.
- **C4a** is the part of C4 where every prime p of d has ord_p(2) ≤ K ("short"). Budget 0.20·RHS.
- **C4b** is the part where some prime of d has ord_p(2) > K ("long"). Budget 0.15·RHS. The condition on Q drops
  out here, because long primes never divide Q.
- **zone1_comp** covers composite d ≤ H with weights (d/φ(d))². See
  [`reports/03_report_zone1_comp.txt`](reports/03_report_zone1_comp.txt).

The full Lean statements are in [`STATEMENT.md`](STATEMENT.md).

## Method

**The sieve is exact.** Take every prime p below the limit (2^24, 2^28 or 2^32) and every prime in the extras list.
For each such p, the sieve finds the triples with p | X from the residues of 2^a mod p. An exact GMP division
confirms every hit and finds its multiplicity; a false hit aborts the run. An odd cofactor below PLIM² that is left
over is then prime.

**Block bounds cover every m.** Within a block m0 ≤ m ≤ m1:

- the left side at m is at most the sum taken with the ranges and weights of m1 and the threshold H(m0);
- the right side at m is at least the one at m0.

K(m) also moves inside a block. C4b uses K0 = K(m0): a smaller K makes more primes long, so the C4b set at m is
contained in the set that is counted. C4a uses K1 = K(m1). The full argument is in [`NUMBERS.md`](NUMBERS.md),
section H.

**Every term with an unsieved prime is a C4b term.** The extras list contains every prime below 2^62 of order
≤ 1024. The list comes from the complete factordb factorisations of 2^k − 1 for k ≤ 1024. So every term that
involves a prime outside the list (U1, U2, G2) belongs to C4b, and that attribution is exact.

**C4a / C4b block table** ("use" = upper bound / budget; full table in
[`out/c4blocks/TABLE.txt`](out/c4blocks/TABLE.txt)):

| block | C4a use of 0.20 | C4b use of 0.15 |
|---|---|---|
| [256, 266] | 0.240 | 0.645 |
| [470, 499] | 0.363 | 0.419 |
| [512, 573] | **0.496** | 0.546 |
| [806, 902] | 0.326 | **0.720** |
| [903, 1023] | 0.305 | 0.394 |
| all 20 blocks, 768 of 768 values of m | ≤ 0.496 | ≤ 0.720 |

**C4b: measured size and single-m bounds.** The measured size ("truth") is the sieved part plus a random-model
estimate for larger primes. As a fraction of the zone2 right side it is 0.0157 / 0.0045 / 0.0016 at
m = 256 / 512 / 1023. The computer upper bound at single m is 0.077 at m = 256 and 0.043 at m = 512.

**C4b: why there is no Lean proof.** The report has the full argument
([`reports/11a_checkpoint_C4b.txt`](reports/11a_checkpoint_C4b.txt)). In short:

- Pointwise bounds exceed the budget at every m.
- Averaged per-prime, per-level, per-line and collision counts admit an explicit adversarial rearrangement that
  exceeds the budget.
- A kernel sieve of every X needs a sieve limit of about 2^25 to 2^27.5. That costs an estimated 119 s / 17.6 GB to
  670 s / 99 GB per declaration, against caps of 85 s / 8 GB. The estimate is extrapolated from measured
  per-candidate costs; see [`out/c4sieve/timings_raw.txt`](out/c4sieve/timings_raw.txt).

## State of rigour

- **Sums.** The divisor sums are floating point: f and the partial sums in 113-bit `__float128`, accumulators in
  `long double`, no interval rounding. For the zone2 block bound the rounding was audited to a relative error below
  1e-9. The two decisions taken without slack were closed by exhaustive checks: `src/wincheck.c` and
  `src/lcaptest.c`, with outputs `out/zone2_blocks/wincheck.out` and `lcaptest.out`. libm `log`/`pow` are assumed
  accurate to a few ulp.
- **C4a / C4b block bounds.** `src/c4blk.c` uses the same arithmetic. It bins divisor histograms outward: ceiling
  bins for upper bounds, floor bins for subtracted lower bounds.
- **Factor data.** Factors below 2^64 were re-verified prime here. Products were re-multiplied exactly. Larger
  factors were only tested as probable primes.
- **Lower bounds** ("sieved", "LHS ≥") are rigorous up to the floating-point rounding described above.
- **Upper bounds** ("UPPER", "U1", "U2", "G2", "NOHIT2", block tables) are computer bounds with the same caveat.
- **Estimates, not bounds:**
  - the random-model terms EST / "estimated truth" (C4b sizes, zone1_comp 0.9915);
  - the kernel-cost extrapolations (119 s / 17.6 GB, 670 s / 99 GB, 1,600–22,000 leaves, 500 kernel-hours);
  - the C4a certificate size (about 100 leaves).
- **Cross-checked by brute force:**
  - the C4 split sieves against exact factorisation (`src/brute.py`) at m = 48 and 64, all 10 printed digits;
  - the zone1_comp sieve against exact rational arithmetic (`src/chk_small2.py`) at m = 44 and 48;
  - the zone2 upper bound against an exact sum at m = 64;
  - 144 triples at m = 256, recomputed with exact integers (raw output not kept).
- Statements marked "text" in `NUMBERS.md` come from working notes and were not recomputed here.
- `NUMBERS.md` also records three small discrepancies in the reports:
  - a rounding mismatch: 0.0431 is quoted for a source value of 0.04305;
  - "at least 540" short primes above 2^34: the working source had 537, and the complete data give 553, so the
    claim is true;
  - "the worst case adds ~0.3" in the zone1_comp report has no source in the project files.

## Reproducing

The C programs need GMP, libquadmath and OpenMP (gcc ≥ 12). Run everything from this directory. The outputs were
produced with 30–32 threads.

```bash
# build
gcc -O2 -fopenmp -o sieve  src/sieve.c  -lgmp -lquadmath -lm      # zone1_comp sieve and zone2 lower bounds
gcc -O2 -fopenmp -o ub2    src/ub2.c    -lgmp -lquadmath -lm      # zone2 computer upper bound (block mode: env B5_H0M)
gcc -O2 -fopenmp -o c4s    src/c4s.c    -lgmp -lquadmath -lm      # C4 split sieve, one m per run
gcc -O2 -fopenmp -o c4ub   src/c4ub.c   -lgmp -lquadmath -lm      # prototype: information levels of a kernel sieve
gcc -O2 -fopenmp -o c4blk  src/c4blk.c  -lgmp -lquadmath -lm      # C4a / C4b block upper bounds
gcc -O2 -o wincheck src/wincheck.c ; gcc -O2 -o lcaptest src/lcaptest.c -lgmp -lm   # rounding-gap checks for ub2
gcc -O2 -o jointallV src/ideas2_I1/jointallV.c -lm                # pointwise one-long-prime bound

# runs
./sieve 256 262 4294967296 data/pf34.txt 32 > out/zone1_comp/c32.out   # primes < 2^32
./sieve 256 300 16777216   data/pf34.txt 32 > out/zone1_comp/c24.out   # primes < 2^24
./ub2 256 270 268435456 data/pf34.txt 32                                # per-m upper bounds (chk256.out)
B5_H0M=513 ./ub2 690 690 268435456 data/pf34.txt 32                     # one zone2 block (blk690.out)
python3 src/table.py > out/zone2_blocks/TABLE.txt                         # regenerates the table
./c4s 512 268435456 data/ex62.txt 32                                     # out/c4split/r28f_512.out (env K3=1024 default)
H0M=256 ./c4blk 266 268435456 data/extras_c4blk.txt 30                   # one C4 block; all blocks: out/c4blocks/run.sh
python3 src/c4table.py out/c4blocks                                      # out/c4blocks/TABLE.txt
python3 src/fetch_fdb.py data/fdb_2k-1_factors.txt                       # factordb, 2^k-1 for k = 1..1024
python3 src/shortlist.py data/fdb_2k-1_factors.txt data/short_primes_ord_le_1024.txt

# cross-checks
python3 src/brute.py 48 ; python3 src/brute.py 64                        # exact C4 split, out/c4split/brute*.out
H0M=64 ./c4blk 64 4294967296 data/pf34.txt 8                             # out/c4blocks/check_m64_p32.out (= brute64)
python3 src/chk_small2.py 44 4096 ; ./sieve 44 48 4096 data/pf34.txt 4   # out/zone1_comp/smallcheck/
python3 src/exact_small.py 64 12                                         # exact zone2-type sum vs ub2 (out/zone2_blocks/ub2_checks/)
python3 src/verify_triples.py 256 32 DUMPFILE 120 12                     # per-triple recheck of a sieve dump (sieve ... 256 DUMPFILE)
```

The scripts `out/zone2_blocks/run_blocks.sh` and `out/zone2_blocks/ub2_checks/run_chk.sh` are kept exactly as
they were run. The binaries they call, `b5ub2blk` and `ub2_st`, are builds of `src/ub2.c`. A fresh static build of
`ub2.c` reproduced `chk256.out` byte for byte. In block mode it gave the same output as `b5ub2blk`.

## C3′: Lean certificate tree on ProofMesh

C3′ is a sibling of C4 under zone2. It covers the pattern divisors: the families (2^g − 1) | X and (2^g + 1) | X
with g < 256 and their combinations, with a budget of 12/3200·pot(m), which is 0.30 of the zone2 right side. The
statement is in [`STATEMENT.md`](STATEMENT.md).

Unlike C4a and C4b, C3′ is proved in Lean as a finite certificate spread over a ProofMesh decomposition tree.
Between 2026-12-31 and 2027-01-01 we submitted 106 of the 118 planned steps (62 decompositions and 44 final
proofs), and the ProofMesh verifier accepted all of them. The remaining branch, `CA_a2` (step 73 with its 11
descendants), had already been claimed and decomposed by another ProofMesh member when our driver reached it, so
its proofs are not ours and we have not checked whether that branch is closed. The tree has two halves:

- **GenSound**: generic soundness lemmas. These cover the histogram soundness, the fast per-block check, the
  soundness of the two family types FA and FB, and the histogram lemmas.
- **Data**: the certified data and the kernel computations:
  - `Facts`: Pratt primality certificates and floor certificates for the factors of 2^k − 1;
  - `CompAll`: per-block computations checked with `decide +kernel`.

The outline of the tree is in [`c3prime/PLAN_TREE.md`](c3prime/PLAN_TREE.md). The plan has 118 entries: 68
decompositions and 50 final proofs. The verified Lean sources live on ProofMesh as the node proofs of that subtree.
The generator that produced the drafts is not included here. It depends on unpublished internal tooling: a node
cutter, an assembler and a combined Lean source. On its own it would not run.

## Layout

```
README.md      this file
STATEMENT.md   Lean statements of zone2, C4a, C4b, zone1_comp and C3′
NUMBERS.md     number -> source map for the four reports
reports/       the four report texts as submitted to ProofMesh
src/           programs (C and Python)
data/          prime lists and factordb data for 2^k - 1, k <= 1024
out/           raw outputs by topic: zone1_comp/, zone2_blocks/, c4split/, c4sieve/, ideas2/, c4blocks/
c3prime/       outline of the C3′ decomposition tree
```

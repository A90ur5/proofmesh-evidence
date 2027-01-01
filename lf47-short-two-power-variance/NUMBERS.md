# NUMBERS: where every number quoted in the four ProofMesh reports comes from

Reports covered (the texts are reproduced in [`reports/`](reports/)):

| tag | report | file |
|---|---|---|
| [11b] | failure report for child C4b (LOCAL_STUCK) | [`reports/11b_report_C4b.txt`](reports/11b_report_C4b.txt) |
| [11a] | checkpoint comment for child C4b | [`reports/11a_checkpoint_C4b.txt`](reports/11a_checkpoint_C4b.txt) |
| [11c] | checkpoint comment for child C4a | [`reports/11c_checkpoint_C4a.txt`](reports/11c_checkpoint_C4a.txt) |
| [03] | failure report for zone1_comp (LOCAL_STUCK) | [`reports/03_report_zone1_comp.txt`](reports/03_report_zone1_comp.txt) |

Conventions. "RHS" = right side of the zone2 node, pot(m)/80 with pot(m) = 11/12 (m^3/(4e8) - 1/20000); the C4a budget is 8/3200 pot = 0.20 RHS and the C4b budget 6/3200 pot = 0.15 RHS. "file:N" = line N of that file (paths relative to this directory). OK = the quoted number agrees with the source after rounding; NOTE = agrees but needs a caveat; MISMATCH = does not agree. Sources marked "text" are working notes of the project, not program output; their numbers were not re-derived here unless stated.

## A. C4b: measured size ("truth"), fraction of zone2 RHS

Source reports: [11b], [11a]

```text
Truth = sieved lower bound (C4b column of the S3 split, all primes < 2^28 plus the extras list) + random-model
estimate EST for unsieved primes q in (PLIM, H]. The EST part is an ESTIMATE, not a bound.
  m=256  0.0157 = 0.012605 (out/c4split/r28f_256.out:5) + 0.003049 (r28f_256.out:9) = 0.015654      OK
  m=300  0.0117 = 0.009346 (out/c4split/r28_300.out:3, S1 = S3 for m < 512) + 0.002325 (:6) = 0.01167 OK
  m=400  0.0071 = 0.005726 (out/c4split/r28_400.out:3) + 0.001358 (:6) = 0.00708                      OK
  m=512  0.0045 = 0.003654 (out/c4split/r28f_512.out:5) + 0.000833 (:9) = 0.004487                   OK
  m=700  0.0026 = 0.002194 (out/c4split/r28_700.out:5) + 0.000449 (:7) = 0.002643                    OK
  m=1023 0.0016 = 0.001165 (out/c4split/r24_1023.out:5) + 0.000422 (:8) = 0.001587 (primes < 2^24)   OK
  Summary table: out/c4split/slack.txt:3-8 (column C4a_S3 C4b_S3), built by src/collect.py.
  [11a] "falls roughly like m^-1.6": ln(0.01565/0.001587)/ln(1023/256) = 1.65.                      OK
  [11b] "slack 10x to 95x": budget/truth 9.6 (m=256) .. 94.5 (m=1023), out/c4split/slack.txt:3,8.   OK (9.6 quoted as 10)
```

## B. C4b: computer upper bounds at single m, fraction of zone2 RHS

Source reports: [11b], [11a]

```text
Upper bound = C4b sieved + U1 + U2 + NOHIT2 (worst-case terms for the unsieved cofactor; floating point).
  m=256  0.0772 = 0.012605 + 0.063897 + 0.0003385 + 0.0003709 = 0.077212 (out/c4split/r28f_256.out:5,9)   OK
  m=512  0.0431 = 0.003654 + 0.031699 + 0.004157 + 0.003536 = 0.043046 (out/c4split/r28f_512.out:5,9)
         MISMATCH (rounding only): the source sum is 0.04305, which rounds to 0.0430, not 0.0431 (0.0431 is the
         sum of the four terms rounded to 4 digits). Harmless: either value is far below 0.15.
  m=700  0.046  = 0.002194 + 0.022957 + 0.01183 + 0.009445 = 0.046426 (out/c4split/r28_700.out:5,7)         NOTE:
         this run predates a fix that drops extra primes above H from the divisor sets (effect about 1e-6 relative,
         measured at m=256 and 512 by r28 vs r28f).
  These per-m bounds are superseded for "every m" by the block table in section H (all m in [256,1023]).
```

## C. Whole zone2: computer upper bound

Source reports: [11b], [11a]

```text
  "at most 0.591 of RHS for every m in [256,1023]": out/zone2_blocks/TABLE.txt:63 (block [513,690], product
  0.59059, the largest of all rows); coverage line TABLE.txt:66 ("768 of 768; gaps: []"). Raw block outputs
  out/zone2_blocks/blk*.out, per-m outputs chk256.out, ub28.out, ub512.out; program src/ub2.c; table builder
  src/table.py (it replaces the negative g2 of the older ub.c run ub28.out by the closed form, see its header).    OK
```

## D. C4b: why the methods fail

Source reports: [11b], [11a]

```text
  Pointwise bound, one long prime: 0.204 / 0.200 / 0.166 RHS at m = 256 / 512 / 1023
      out/ideas2/jaV256.out:1 (0.2042), jaV512.out:1 (0.2004), jaV1023.out:1 (0.1659); program
      src/ideas2_I1/jointallV.c with table src/ideas2_I1/pfext.txt.                                      NOTE:
      computed for "short" = order <= 2m with short primes of order <= 1022 only; m=512 sampled 1/4, m=1023 1/48
      (text ideas2 I1, revision 2). It is an upper bound of that class, used to show the pointwise method exceeds
      0.15 RHS; the small differences of definition do not change that conclusion at m=256 and 512.
  Pointwise, two or more long primes: "1.5 (two primes) to 180 (four primes) times a budget of 0.2 RHS per triple
      at m=256": text (ideas2 I1, revision 1, item 5): 91/H (k=2), 1.1e3/H (k=3), 1.1e4/H (k=4) per triple
      against about 62/H; 91/62 = 1.47, 1.1e4/62 = 177.                                                   OK (text)
      "a budget of 0.2 RHS" is the round-2 budget 0.6e-11 m^3 = 0.21 RHS, not the frozen 0.15.
  Averaged data, global counts: 2.9 / 2.9 / 4.9 x a budget of 0.2 RHS at m = 256 / 512 / 1023: text (ideas2 I8,
      post 1: V = 182 = 2.86 V_b at m=256, 20283 = 4.9 V_b at m=1023; the 512 value appears only in the
      revision-2 summary). The totals are not printed in a saved output.                               NOTE (text)
  Averaged data, exact per-level counts: 0.75 / 0.64 / 1.10: text (ideas2 I8, revision 1: 47.7, 331, 4521 tau
      units against 63.9 / ~517 / 4103). Per-shell values in out/ideas2/sh256.out, sh512.out, sh1023.out
      (src/ideas2_I8/shell.py); the weighted totals are not printed in a saved output.             NOTE (text)
  "Rankin's trick loses 30": text (project board, A8: per-pattern Rankin x29 on 2^180-1 at m=256, B3 the same,
      A3 33-37x). Measured on the pattern part, not on C4b itself.                                     NOTE (text)
  "Exponential sums reach only p < m^2/log^2 m": analytic statement (character-sum bound), no number quoted.
  Kernel sieve, cost per candidate 18.5 us and 2.7 KB: out/c4sieve/timings_raw.txt:14, file n_11_0
      (2^11*480 = 983040 wheel candidates near 2^24): 18.40 s and 3150 MB, minus the 0.2 s / 463 MB baseline
      (timings_raw.txt:3): 18.5 us and 2.73 KB per candidate.                                         OK (measured)
  Sieve limit 2^25 (m=256) and 2^27.5 (m=1023): out/c4sieve/r256_full.out (P1=2^25: C4UB 0.18553 <= 0.233),
      r1023_s128.out (sampled); text c4sieve report section 2. [11b] says "about sqrt(H)": sqrt(H) is 2^24.6 at
      m=256 but 2^28.6 at m=1023, so "about sqrt(H)" is loose at the top; the numbers are those of c4sieve. NOTE
  119 s / 17.6 GB (m=256) and 670 s / 99 GB (m=1023): EXTRAPOLATION = candidates x per-candidate cost; candidates
      = 0.192 (wheel 30030 density) x 2^25 = 6.4e6 and x 2^27.5 = 3.6e7: 6.44e6 x 18.5 us = 119 s, x 2.73 KB =
      17.6 GB; 3.64e7 x 18.5 us = 673 s, x 2.73 KB = 99 GB.                                     OK (extrapolated)
  5.4e8 values of X: 5.37e8 triples (one pass, b<=c symmetry), text c4sieve report section 4.             OK
  0.26 to 4 ms per X: 0.26 ms measured (remainder-tree pipeline, timings_raw.txt r_* lines; c4sieve section 1);
      3-4 ms is an ESTIMATE for the (8,4) class version (c4sieve section 4).                             NOTE
  1,600 to 22,000 leaves: 5.37e8 x 0.26 ms / 85 s = 1,640; 5.37e8 x 3.5 ms / 85 s = 22,100.     OK (estimate)
  [11a] "some 500 kernel-hours": 22,000 x 85 s = 519 h (estimate).                                        OK
  [11b] "caps near 100 GB / 15 min per declaration": from 99 GB and 670 s (11 min), rounded up.           OK
```

## E. Cross-checks quoted

Source reports: [11b], [03]

```text
  "Brute-force cross-checks at m=48 and 64 agree to 10 digits" (C4 split): brute.py output
      out/c4split/brute48.out:3, brute64.out:3 (RAW lines). The c4s runs that were compared were not kept; this
      pack reproduces the comparison with src/c4blk.c: out/c4blocks/check_m48_p24.out (primes < 2^24) and
      out/c4blocks/check_m64_p32.out (primes < 2^32). RAWB fields 5-8 (A, QP = C3, C4a, C4b sieved) at
      check_m48_p24.out:8 and check_m64_p32.out:8 equal brute.py's RAW fields 1, 2, 4, 5 (A, C3, C4a_S1, C4b_S1;
      S1 = S3 for m < 512) at brute48.out:3 and brute64.out:3 to all 10 printed digits.     OK (reproduced here)
  zone1_comp "exact-rational brute force of the whole sum at small m": src/chk_small2.py (Fractions) vs
      src/sieve.c at m=44 and 48, primes < 4096: out/zone1_comp/smallcheck/ (reproduced here; see section G). OK
  zone1_comp "144 triples at m=256 (0 mismatches)": text (lead's board post); src/verify_triples.py is the
      checker; its raw output was not kept.                                                      NOTE (text)
  ub2.c upper direction at m=64 (H0 = H(12)): out/zone2_blocks/ub2_checks/m64_ub2.txt (sieved 265.9 / 278.0 /
      281.5 and UPPER 1005 / 679 / 617 rhs at PLIM 2^16 / 2^18 / 2^20); exact value 284.806 rhs recomputed here:
      out/zone2_blocks/ub2_checks/exact_small_64_12.out:1 (src/exact_small.py 64 12). Lower <= exact <= upper. OK
```

## F. C4a

Source reports: [11c]

```text
  Measured size 0.038 / 0.036 / 0.043 / 0.049 / 0.041 / 0.028 at m = 256 / 300 / 400 / 512 / 700 / 1023:
      out/c4split/slack.txt:3-8 column C4a_S3 (0.0379, 0.0359, 0.0427, 0.0493, 0.0413, 0.0276); raw
      r28f_256.out:5, r28_300.out:3, r28_400.out:3, r28f_512.out:5, r28_700.out:5, r24_1023.out:5.          OK
  Slack 4.1x (m=512) to 7.3x: slack.txt:6 and :8 (8/6 columns).                                         OK
  Degenerate lines 0.0175 at m=512: out/c4split/r28f_512.out:8 (C4 = 0.017474, all of it C4a).            OK
  "At least 1970 short primes <= H, of which at least 540 above 2^34": the working source (c4split report,
      section 5) had about 1971 and 537 (ECM data, incomplete), so "at least 540" was not supported by it when
      written; the complete factordb data (section I) give 1987 and 553, so the statement is true.        NOTE
  "factordb lists 2^k - 1 as completely factored for every k <= 1024": data/fdb_status_256_1024.txt
      (k = 256..1024) and data/fdb_2k-1_factors.txt (k = 1..1024): 1009 FF, 14 P (k a Mersenne exponent:
      2^k - 1 itself prime), k = 1 "Unit"; see section I.                                                 OK
  "sum of k^2 about 7e8": 6.97e8 = sum of ord_p(2)^2 over the 1987 short primes <= H(1023) (section I).     OK
  "about 100 leaf nodes": ESTIMATE (c4split report section 5: "on the order of 10^2 nodes").
```

## G. zone1_comp

Source reports: [03]

```text
  LHS >= 4.061724519e11, RHS 4.123378342e11, ratio 0.98505: out/zone1_comp/c32.out:3                     OK
  m=257..262 ratios 0.97951, 0.97386, 0.96830, 0.96266, 0.95710, 0.95153: c32.out:4-9                    OK
  m=300 with primes < 2^24: 0.7506: out/zone1_comp/c24.out:47 (0.75055)                                  OK
  Random-model estimate +0.00649 RHS at m=256: c32.out:2 (ESTIMATE)                                       OK
  Predicted step 2^24 -> 2^32 +0.01752: c24.out:2 (0.02401) - c32.out:2 (0.00649) = 0.01752                 OK
  Measured step +0.01763: c32.out:3 (0.98505) - c24.out:3 (0.96742) = 0.01763                              OK
  Estimated truth 0.9915: 0.98505 + 0.00649 = 0.99154 (ESTIMATE)                                           OK
  "families (2^g-1) | X alone give 0.38 of RHS at m=256": text (project board, early post: ">= 38% of its
      RHS at m=256"); not re-derived here.                                                         NOTE (text)
  "the worst case adds ~0.3": NO SOURCE FOUND in the project files (not re-derived).                  NOTE
  "zone1_elem truly uses ~1-3% of H/128 (provable ~12%)": text (board, A1: truth 0.003-0.008 pot of 0.25 pot
      = 1.2-3.2%; provable 12.7%).                                                                OK (text)
  "comp ratio ~0.71 at m=256" after re-split (elem H/640, comp 7H/320): 0.9915 x 0.5/0.70 = 0.708 (text, board
      and replan report).                                                                         OK
  Small-m exact check (reproduced in this pack, primes < 4096 plus pf34): src/sieve.c
      out/zone1_comp/smallcheck/sieve_44_48_p4096.out lines "44"/"48" (Z1 1.951188615e7 / 3.115205932e7,
      Z2 3.837705843e-8 / 1.045493191e-7) against exact rationals src/chk_small2.py
      chk_small2_44_48_p4096.out:1-2 (19511886.1479 / 31152059.3215, 3.8377058428e-8 / 1.0454931909e-7):
      equal to all printed digits.                                                                 OK
```

## H. C4a and C4b upper bounds for every m (blocks)

*new in this pack*

```text
Program src/c4blk.c, script out/c4blocks/run.sh, outputs out/c4blocks/blk_<m0>_<m1>.out (+ .err), table
out/c4blocks/TABLE.txt built by src/c4table.py. Primes < 2^28 (block [903,1023]: < 2^29) plus data/extras_c4blk.txt.
Why a block bounds every m in it (m0 <= m <= m1):
  - range a,b,c < m is contained in a,b,c < m1, and the weight m - M <= m1 - M (all terms >= 0);
  - d > H(m) >= H0 = H(m0), and every prime of d is <= H(m) <= H1 = H(m1); d <= D and d <= B are dropped;
  - a prime d is never in C4 (it would need p <= H(m) < d = p), so only composite or prime-power d matter;
  - K(m) = min(2m, 1024) lies in [K0, K1] with K0 = K(m0), K1 = K(m1). C4b uses K0: "some prime of order > K(m)"
    implies "some prime of order > K0", so the C4b set at m is inside the set counted (a smaller K makes more primes
    long). C4a uses K1: "all primes of order <= K(m)" implies "all primes of order <= K1". For m0 >= 512 both are 1024;
  - the right side at m is at least the one at m0 (pot is increasing), so the table divides by RHS(m0);
  - every prime outside the sieve list is long (the list holds every prime < 2^62 of order <= 1024), so all
    terms with an unsieved prime (U1, U2, G2) are C4b terms and none is a C4a term.
Each value is multiplied by (1 + 1e-6) for rounding, as in the zone2 block table, before comparison.
Result (out/c4blocks/TABLE.txt; "use" = upper bound / budget, fractions of RHS(m0)):
     m0    m1    K0    K1 |    C4a_UB use(0.20) |  C4b_siev        U1        U2        G2    C4b_UB | use(.15)  maxuse | file
    256   266   512   532 |   0.04805    0.2403 |   0.01555   0.08030  0.000441  0.000474   0.09677 |  0.6451  0.6451 | blk_256_266.out
    267   278   534   556 |   0.04762    0.2381 |   0.01446   0.07795  0.000525  0.000552   0.09349 |  0.6233  0.6233 | blk_267_278.out
    279   291   558   582 |   0.04735    0.2368 |   0.01339   0.07524  0.000628  0.000646   0.08990 |  0.5993  0.5993 | blk_279_291.out
    292   305   584   610 |   0.04845    0.2422 |   0.01255   0.07265  0.000753  0.000758   0.08672 |  0.5781  0.5781 | blk_292_305.out
    306   320   612   640 |   0.04950    0.2475 |   0.01167   0.06987  0.000903  0.000891   0.08333 |  0.5555  0.5555 | blk_306_320.out
    321   336   642   672 |   0.04990    0.2495 |   0.01073   0.06676  0.001083  0.001048   0.07963 |  0.5308  0.5308 | blk_321_336.out
    337   354   674   708 |   0.05111    0.2555 |   0.00990   0.06451  0.001323  0.001256   0.07699 |  0.5133  0.5133 | blk_337_354.out
    355   373   710   746 |   0.05482    0.2741 |   0.00921   0.06164  0.001598  0.001489   0.07394 |  0.4929  0.4929 | blk_355_373.out
    374   394   748   788 |   0.05943    0.2971 |   0.00866   0.05905  0.001958  0.001791   0.07146 |  0.4764  0.4764 | blk_374_394.out
    395   417   790   834 |   0.06205    0.3102 |   0.00793   0.05660  0.002406  0.002163   0.06910 |  0.4607  0.4607 | blk_395_417.out
    418   442   836   884 |   0.06741    0.3370 |   0.00726   0.05345  0.002964  0.002620   0.06630 |  0.4420  0.4420 | blk_418_442.out
    443   469   886   938 |   0.07060    0.3530 |   0.00657   0.05061  0.003652  0.003177   0.06401 |  0.4267  0.4267 | blk_443_469.out
    470   499   940   998 |   0.07266    0.3633 |   0.00596   0.04840  0.004557  0.003901   0.06282 |  0.4188  0.4188 | blk_470_499.out
    500   511  1000  1022 |   0.05690    0.2845 |   0.00443   0.03665  0.004407  0.003751   0.04923 |  0.3282  0.3282 | blk_500_511.out
    512   573  1024  1024 |   0.09910    0.4955 |   0.00668   0.05955  0.008525  0.007072   0.08183 |  0.5455  0.5455 | blk_512_573.out
    574   642  1024  1024 |   0.09196    0.4598 |   0.00559   0.05272  0.012436  0.010086   0.08083 |  0.5389  0.5389 | blk_574_642.out
    643   719  1024  1024 |   0.08136    0.4068 |   0.00457   0.04644  0.018055  0.014357   0.08342 |  0.5562  0.5562 | blk_643_719.out
    720   805  1024  1024 |   0.07296    0.3648 |   0.00390   0.04211  0.026096  0.020390   0.09249 |  0.6166  0.6166 | blk_720_805.out
    806   902  1024  1024 |   0.06520    0.3260 |   0.00332   0.03773  0.037808  0.029083   0.10794 |  0.7196  0.7196 | blk_806_902.out
    903  1023  1024  1024 |   0.06089    0.3045 |   0.00305   0.03206  0.013616  0.010337   0.05907 |  0.3938  0.3938 | blk_903_1023.out
  covered m in [256,1023]: 768 of 768; gaps: []
  largest use of a budget: 0.7196 in block (806, 902)
  Every block closes both budgets; worst C4a 0.496 of its budget (block [512,573]), worst C4b 0.720 of its budget
  (block [806,902]). No run hit the exponent cap (expcap 0 in every .err), none aborted.
  Sanity check of the program at a single m: out/c4blocks/check_m256_p28.out (m0 = m1 = 256) gives C4a 0.038061,
  C4b sieved 0.012779, U1 0.063874 against c4s 0.037888, 0.012605, 0.063897 (out/c4split/r28f_256.out:5,9): the
  differences come from the 16 added short primes and from outward binning (upper minus lower histogram on sets with
  >= 4.2M divisors), and go in the safe direction.
```

## I. Short-prime data (factordb)

*new in this pack*

```text
  data/fdb_status_256_1024.txt: one line "k status nfactors" for every k = 256..1024 (769 lines, no gaps or
      duplicates); status FF for all k except 521 and 607 (status P: 2^521-1 and 2^607-1 are prime).
  data/fdb_2k-1_factors.txt: full factor lists for k = 1..1024 (fetched 2026-12-31, src/fetch_fdb.py); statuses
      agree with the file above on k = 256..1024. src/shortlist.py checks: no k missing or incomplete; the product
      of the listed factors equals 2^k - 1 exactly for every k; all 11705 listed factors pass the primality test
      (deterministic below 2^64; the 2144 factors >= 2^64 are strong probable primes to 12 bases); output
      data/short_primes_ord_le_1024.txt = 2061 primes < 2^62 with ord_p(2) <= 1024.
  Short primes <= H(1023) = 1.75e17: 1987, of which 553 above 2^34; sum of ord^2 = 6.97e8.
  Short primes for S3 at m=256 (p <= H(256), ord <= 512): 952; at m=512 (p <= H(512), ord <= 1024): 1918.
  The lists used by the earlier per-m runs (data/pf34.txt: primes < 2^34 of order <= 1022; data/ex62.txt: plus
      ECM-found primes) miss 31 short primes >= 2^28, 16 of them <= H(1023) (orders 229..1010); the earlier per-m
      C4a/C4b split (sections A, B, F) therefore counted those few primes as unsieved, on the C4b side. The block
      bounds of section H use data/extras_c4blk.txt = pf34 + ex62 + the factordb list (3868 primes, all re-tested,
      src/mkextras.py), so every short prime <= H is sieved there.
```

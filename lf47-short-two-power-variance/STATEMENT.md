# Node statements (ProofMesh task `L-goldbach-blue-linnik-short-two-power-variance`)

All nodes below are version 1. The Lean texts are copied verbatim from the ProofMesh node records.
Common notation: `X = 1 + 2^a − 2^b − 2^c`, `H = (20m)^4`, `pot(m) = 11/12·(m³/(4·10⁸) − 1/20000)`.

## `lf47_256_1023_zone2_large_d` (the zone2 node)

```lean
∀ m : ℕ, 256 ≤ m → m < 1024 →
  let H := (20 * m) ^ 4
  let B := min ((20 * m + 19) ^ 64) (2 ^ m)
  (∑ a ∈ Finset.range m, ∑ b ∈ Finset.range m, ∑ c ∈ Finset.range m,
    ((m - max a (max b c) : ℕ) : ℝ) *
    (let X : ℤ := 1 + 2 ^ a - 2 ^ b - 2 ^ c
     ∑ d ∈ X.natAbs.divisors.filter (fun d => ¬ 2 ∣ d ∧ H < d ∧ d ≤ B),
       (d : ℝ) / (d.totient : ℝ) ^ 2)) ≤
  ((1 : ℝ) / 80) * ((11 : ℝ) / 12 * ((m : ℝ) ^ 3 / (4 * 10 ^ 8) - (1 : ℝ) / 20000))
```

Imports declared by the node: `Mathlib`

Planner guidance (verbatim):

> Large-divisor Zone 2 tail bound (H = (20m)^4 < d <= min((20m+19)^64, 2^m)) for 256 <= m < 1024, directly mirroring lf47_zone2_large_d on 1024 <= m < 2^28. Layers, t, coeff, and 2^(t+L)*d > H are eliminated. Allocated budget is 1/4 * pot(m) (1/80 before factor 20), with >340x headroom at m = 256 and >25000x at m = 1023.

### How the node was split

We decomposed it into four children by the divisor `d` (budgets in units of `pot(m)/3200`; the node's right
side `pot/80` is 40 units). `D = H²·2^(⌊m/16⌋+4)`; `Q` is the pattern number built from `g1 = gcd(|a−b|, c)`,
`g2 = gcd(|a−c|, b)`, `g3 = gcd(a, |b−c|)` (see the C4a statement below for its exact definition).

| hole | divisors `d` | budget |
|---|---|---|
| h1 | some prime of `d` is `> H` | 6 |
| h2 | every prime `≤ H`, `d > D` | 2 |
| h3 = C3 | every prime `≤ H`, `d ≤ D`, `d ∣ Q` | 18 |
| h4 = C4 | every prime `≤ H`, `d ≤ D`, `d ∤ Q` | 14 |

C4 was then split into C4a (budget 8, 0.20 of the zone2 right side) and C4b (budget 6, 0.15) by the
multiplicative order of 2 modulo the primes of `d`, with `K = min(2m, 1024)`: a prime `p` is *short* if
`p ∣ 2^k − 1` for some `1 ≤ k ≤ K`, and *long* otherwise. C3 was split into C3′ (budget 12) and a remainder
C3res (budget 6).

## C4a (`micro_bcc28e1f9c9e181d_1`, child h1 of C4): all primes of `d` short

```lean
∀ m : ℕ, 256 ≤ m → m < 1024 →
  let H := (20 * m) ^ 4
  let B := min ((20 * m + 19) ^ 64) (2 ^ m)
  let D := H ^ 2 * 2 ^ (m / 16 + 4)
  (∑ a ∈ Finset.range m, ∑ b ∈ Finset.range m, ∑ c ∈ Finset.range m,
    ((m - max a (max b c) : ℕ) : ℝ) *
    (let X : ℤ := 1 + 2 ^ a - 2 ^ b - 2 ^ c
     let g1 := Nat.gcd (Nat.dist a b) c
     let g2 := Nat.gcd (Nat.dist a c) b
     let g3 := Nat.gcd a (Nat.dist b c)
     let Q1 := if g1 < 256 then 2 ^ g1 - 1 else 1
     let Q2 := if g2 < 256 then 2 ^ g2 - 1 else 1
     let Q3 := if 0 < g3 ∧ g3 < 256 ∧ Odd (a / g3) ∧ Odd (Nat.dist b c / g3) then 2 ^ g3 + 1 else 1
     let Q := Nat.lcm (Nat.lcm Q1 Q2) Q3
     ∑ d ∈ X.natAbs.divisors.filter
         (fun d => (¬ 2 ∣ d ∧ H < d ∧ d ≤ B) ∧ (∀ p ∈ d.primeFactors, p ≤ H) ∧ d ≤ D ∧ ¬ d ∣ Q ∧
           ∀ p ∈ d.primeFactors, ∃ k ∈ Finset.Icc 1 (min (2 * m) 1024), p ∣ 2 ^ k - 1),
       (d : ℝ) / (d.totient : ℝ) ^ 2)) ≤
  ((8 : ℝ) / 3200) * ((11 : ℝ) / 12 * ((m : ℝ) ^ 3 / (4 * 10 ^ 8) - (1 : ℝ) / 20000))
```

## C4b (`micro_bcc28e1f9c9e181d_2`, child h2 of C4): some prime of `d` long

```lean
(∀ m : ℕ, 256 ≤ m → m < 1024 →
    let H := (20 * m) ^ 4
    let B := min ((20 * m + 19) ^ 64) (2 ^ m)
    let D := H ^ 2 * 2 ^ (m / 16 + 4)
    (∑ a ∈ Finset.range m, ∑ b ∈ Finset.range m, ∑ c ∈ Finset.range m,
      ((m - max a (max b c) : ℕ) : ℝ) *
      (let X : ℤ := 1 + 2 ^ a - 2 ^ b - 2 ^ c
       ∑ d ∈ X.natAbs.divisors.filter
           (fun d => (¬ 2 ∣ d ∧ H < d ∧ d ≤ B) ∧ (∀ p ∈ d.primeFactors, p ≤ H) ∧ d ≤ D ∧
             ∃ p ∈ d.primeFactors, ∀ k ∈ Finset.Icc 1 (min (2 * m) 1024), ¬ p ∣ 2 ^ k - 1),
         (d : ℝ) / (d.totient : ℝ) ^ 2)) ≤
    ((6 : ℝ) / 3200) * ((11 : ℝ) / 12 * ((m : ℝ) ^ 3 / (4 * 10 ^ 8) - (1 : ℝ) / 20000)))
```

Imports declared by the node: `Mathlib.Algebra.Order.BigOperators.GroupWithZero.Finset`, `Mathlib.Algebra.Order.Field.GeomSum`, `Mathlib.Basic.Real.Basic`, `Mathlib.Data.Nat.Dist`, `Mathlib.Data.Nat.Factorization.Basic`, `Mathlib.Data.Nat.Totient`, `Mathlib.NumberTheory.ArithmeticFunction.Zeta`, `Mathlib.NumberTheory.Divisors`, `Mathlib.Tactic.FieldSimp`, `Mathlib.Tactic.GCongr`, `Mathlib.Tactic.Linarith`, `Mathlib.Tactic.LinearCombination`, `Mathlib.Tactic.NormNum`, `Mathlib.Tactic.Positivity`, `Mathlib.Tactic.Push`, `Mathlib.Tactic.Ring`

## `lf47_256_1023_zone1_comp`

```lean
∀ m : ℕ, 256 ≤ m → m < 1024 →
  let H := (20 * m) ^ 4
  let E := fun d : ℕ =>
    d.primeFactors.card = 1 ∨
    d ≤ m ^ 3 / 2000000 ∨
    (d ≤ m ^ 4 / 10000000 ∧ ∀ k ∈ Finset.Icc 1 (m - 1), ¬ d ∣ 2 ^ k - 1)
  (∑ a ∈ Finset.range m, ∑ b ∈ Finset.range m, ∑ c ∈ Finset.range m,
    ((m - max a (max b c) : ℕ) : ℝ) *
    (let X : ℤ := 1 + 2 ^ a - 2 ^ b - 2 ^ c
     ∑ d ∈ X.natAbs.divisors.filter (fun d => (¬ 2 ∣ d ∧ 65 ≤ d ∧ d ≤ H) ∧ ¬ E d),
       ((d : ℝ) / (d.totient : ℝ)) ^ 2)) ≤
  ((H : ℝ) * (1 / 64)) * ((11 : ℝ) / 12 * ((m : ℝ) ^ 3 / (4 * 10 ^ 8) - (1 : ℝ) / 20000))
```

Planner guidance (verbatim):

> Composite residual core of Zone 1 (65 <= d <= H, omega(d) >= 2, excluding small and long-order quartic ranges) for 256 <= m < 1024, directly mirroring lf47_zone1_composite_core on 1024 <= m < 2^28. Layers, t = v_2(|X|), coeff, and 2^(t+L)*d > H are eliminated. Allocated budget is 1/2 * pot(m) (H/64 before 32/H), with >14x headroom at m = 256 and >800x at m = 1023.

## C3′ (`micro_0944021ea0141488_1`, child h1 of C3)

```lean
(∀ m : ℕ, 256 ≤ m → m < 1024 →
  let H := (20 * m) ^ 4
  let B := min ((20 * m + 19) ^ 64) (2 ^ m)
  let D := H ^ 2 * 2 ^ (m / 16 + 4)
  (∑ a ∈ Finset.range m, ∑ b ∈ Finset.range m, ∑ c ∈ Finset.range m,
    ((m - max a (max b c) : ℕ) : ℝ) *
    (let X : ℤ := 1 + 2 ^ a - 2 ^ b - 2 ^ c
     let g1 := Nat.gcd (Nat.dist a b) c
     let g2 := Nat.gcd (Nat.dist a c) b
     let g3 := Nat.gcd a (Nat.dist b c)
     let Q1 := if g1 < 256 then 2 ^ g1 - 1 else 1
     let Q2 := if g2 < 256 then 2 ^ g2 - 1 else 1
     let Q3 := if 0 < g3 ∧ g3 < 256 ∧ Odd (a / g3) ∧ Odd (Nat.dist b c / g3) then 2 ^ g3 + 1 else 1
     ∑ d ∈ X.natAbs.divisors.filter
         (fun d => (¬ 2 ∣ d ∧ H < d ∧ d ≤ B) ∧ (∀ p ∈ d.primeFactors, p ≤ H) ∧ d ≤ D ∧
           (d ∣ Q1 ∨ d ∣ Q2 ∨ d ∣ Q3 ∨ (a = b + c ∧ d ∣ Nat.lcm Q1 Q2) ∨
            (b = a + c ∧ d ∣ Nat.lcm Q1 Q3) ∨ (c = a + b ∧ d ∣ Nat.lcm Q2 Q3))),
       (d : ℝ) / (d.totient : ℝ) ^ 2)) ≤
  ((12 : ℝ) / 3200) * ((11 : ℝ) / 12 * ((m : ℝ) ^ 3 / (4 * 10 ^ 8) - (1 : ℝ) / 20000)))
```

Imports declared by the node: `Mathlib.Algebra.Order.BigOperators.Group.Finset`, `Mathlib.Algebra.Order.BigOperators.GroupWithZero.Finset`, `Mathlib.Algebra.Order.Field.GeomSum`, `Mathlib.Algebra.Ring.GeomSum`, `Mathlib.Basic.Real.Basic`, `Mathlib.Data.Int.CardIntervalMod`, `Mathlib.Data.List.Forall2`, `Mathlib.Data.Nat.Dist`, `Mathlib.Data.Nat.Factorization.Basic`, `Mathlib.Data.Nat.GCD.BigOperators`, `Mathlib.Data.Nat.ModEq`, `Mathlib.Data.Nat.Totient`, `Mathlib.FieldTheory.Finite.Basic`, `Mathlib.NumberTheory.ArithmeticFunction.Zeta`, `Mathlib.NumberTheory.Divisors`, `Mathlib.NumberTheory.LucasPrimality`, `Mathlib.Tactic.FieldSimp`, `Mathlib.Tactic.GCongr`, `Mathlib.Tactic.Linarith`, `Mathlib.Tactic.LinearCombination`, `Mathlib.Tactic.NormNum`, `Mathlib.Tactic.Positivity`, `Mathlib.Tactic.Primality.Lucas`, `Mathlib.Tactic.Push`, `Mathlib.Tactic.Ring`

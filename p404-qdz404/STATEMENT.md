# Node statement (ProofMesh task `L-erdos-p404`, node `qdz404_shifted_factorial_cover`, version 1)

```lean
let b : ℕ := 5^17 - 44
  ∀ u : ℕ, u < 5^9 → ¬ 5 ∣ u →
    let c := b + 5^8 * u
    ∃ E : Finset ℕ, E.card < 25 ∧
      ∀ y : ℕ, y < 5^11 → y % 125 ∉ E →
        ∃ L : List ℕ, L.Sublist (List.range 45) ∧
          Nat.ModEq (5^17) ((L.map c.ascFactorial).sum) (1822+5^6*y)
```

Imports declared by the node: `Mathlib.Data.Finset.Card`, `Mathlib.Data.Fintype.Card`, `Mathlib.Data.Fintype.Fin`, `Mathlib.Data.List.Sublists`, `Mathlib.Data.Nat.Factorial.Basic`, `Mathlib.Data.Nat.ModEq`, `Mathlib.Tactic.Ring`

Planner guidance (verbatim):

> Only shifted ascending-factorial subset sums and projected missing classes. The prefix modulo 5^6 is center-independent. After splitting at index 20, the last 25 terms have a common factor of valuation 5, and the normalized tail depends only on the shifted center parameter modulo 625. The first 20 terms can be handled as finitely many families of translates of those tail sets.

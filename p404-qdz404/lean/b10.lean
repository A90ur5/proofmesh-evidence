import Mathlib.Data.Nat.ModEq
namespace Q
def MASK : ℕ := 2^1953125 - 1
def step (X s : ℕ) : ℕ := Nat.land (Nat.lor X (Nat.lor (Nat.shiftLeft X s) (Nat.shiftRight X (Nat.sub 1953125 s)))) MASK
def run : List ℕ → ℕ → ℕ := List.rec (motive := fun _ => ℕ → ℕ) (fun X => X) (fun s _ r X => r (step X s))
def SH : List ℕ := [281783, 1193708, 1777198, 1682472, 1601752, 132345, 534919, 247294, 1039003, 1595854]
theorem t : Nat.ble 1 (run SH 1) = true := by decide +kernel
end Q

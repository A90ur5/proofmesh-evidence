import Mathlib.Data.Nat.ModEq
namespace Q
def MASK : ℕ := 2^48828125 - 1
def step (X s : ℕ) : ℕ := Nat.land (Nat.lor X (Nat.lor (Nat.shiftLeft X s) (Nat.shiftRight X (Nat.sub 48828125 s)))) MASK
def run : List ℕ → ℕ → ℕ := List.rec (motive := fun _ => ℕ → ℕ) (fun X => X) (fun s _ r X => r (step X s))
def SH : List ℕ := [3795099, 6146152, 5695664, 24230157, 11347010, 44944847, 20678688, 16883470, 40664225, 14241764, 40721776, 2398098, 39003942, 45717658, 10628895, 28901751, 42847087, 26409474, 48520520, 34162939]
theorem t : Nat.ble 1 (run SH 1) = true := by decide +kernel
end Q

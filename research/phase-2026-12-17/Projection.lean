import Mathlib.Data.Rat.Lemmas
import Mathlib.Algebra.Order.Field.Rat
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

namespace Projection
open Finset
variable {ι : Type} (s : Finset ι)

theorem rowShift (x y : ι → ℚ) (p m : ℚ) (hp : p ≠ 0)
    (hs : (s.card : ℚ) = p) :
    (∑ i ∈ s, (x i-m)*(y i-m)) -
      ((∑ i ∈ s, (x i-m))*(∑ i ∈ s, (y i-m)))/p =
    (∑ i ∈ s, x i*y i) - ((∑ i ∈ s, x i)*(∑ i ∈ s, y i))/p := by
  simp only [sub_mul, mul_sub, sum_sub_distrib, sum_const, nsmul_eq_mul,
    ← sum_mul, ← mul_sum, hs]
  field_simp
  ring

theorem globalMean (x y : ι → ℚ) (p a : ℚ) (hp : p ≠ 0)
    (hs : (s.card : ℚ) = p) (hx : ∑ i ∈ s, x i = a) (hy : ∑ i ∈ s, y i = a) :
    (∑ i ∈ s, (x i-a/p)*(y i-a/p)) = (∑ i ∈ s, x i*y i)-a^2/p := by
  have h := rowShift s x y p (a/p) hp hs
  simp only [sum_sub_distrib, sum_const, nsmul_eq_mul, hx, hy, hs] at h
  rw [show p*(a/p) = a by field_simp] at h
  simpa [pow_two] using h

theorem correction (x y : ι → ℚ)
    (he : (∑ i ∈ s, (x i)^2) = ∑ i ∈ s, (y i)^2) :
    (∑ i ∈ s, |x i*y i|) ≤ ∑ i ∈ s, (x i)^2 := by
  have h : (∑ i ∈ s, 2*|x i*y i|) ≤ ∑ i ∈ s, ((x i)^2+(y i)^2) := by
    apply sum_le_sum
    intro i _
    rcases le_total 0 (x i*y i) with ht|ht
    · rw [abs_of_nonneg ht]
      nlinarith [sq_nonneg (x i-y i)]
    · rw [abs_of_nonpos ht]
      nlinarith [sq_nonneg (x i+y i)]
  rw [← mul_sum, sum_add_distrib] at h
  linarith

theorem centeredTest (b w : ι → ℚ) (m : ℚ) (hw : ∑ i ∈ s, w i = 0) :
    (∑ i ∈ s, w i*b i) = ∑ i ∈ s, w i*(b i-m) := by
  simp only [mul_sub, sum_sub_distrib, ← sum_mul, hw, zero_mul, sub_zero]

theorem positiveMargin {rho g b e t : ℚ}
    (hr : 0 < rho) (hid : b = rho*(g-1)+e)
    (hb : -t ≤ b) (he : e ≤ rho*(1-77/10000)-t) :
    77/10000 ≤ g := by
  apply (mul_le_mul_iff_right₀ hr).mp
  linarith

#print axioms rowShift
#print axioms globalMean
#print axioms correction
#print axioms centeredTest
#print axioms positiveMargin
end Projection

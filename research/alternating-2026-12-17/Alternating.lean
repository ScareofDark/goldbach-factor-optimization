import Mathlib.Data.Rat.Lemmas
import Mathlib.Algebra.Order.Field.Rat
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

namespace Alternating
open Finset
variable {ι : Type} (s : Finset ι)

theorem rowCarry (a b t u c q : ℤ) :
    (a + 2*q*t) + (b + 2*q*u) - (a+b+2*q*c) = 2*q*(t+u-c) := by
  ring

theorem signCarry (t u c : ℤ) :
    (t + u + c) % 2 = (t + u - c) % 2 := by omega

theorem oddMultiple (d j : ℤ) :
    ((2*d+1)*j) % 2 = j % 2 := by
  rw [show (2*d+1)*j=2*(d*j)+j by ring]
  omega

theorem energy (x y : ι → ℚ) (h : ∑ i ∈ s, (x i)^2 = ∑ i ∈ s, (y i)^2) :
    2 * (∑ i ∈ s, ((x i-y i)/2)^2) =
      (∑ i ∈ s, (x i)^2) - ∑ i ∈ s, x i*y i := by
  have ht : 4*(∑ i ∈ s, ((x i-y i)/2)^2) =
      ∑ i ∈ s, ((x i)^2+(y i)^2-2*(x i*y i)) := by
    rw [mul_sum]
    exact sum_congr rfl fun i _ => by ring
  rw [sum_sub_distrib, sum_add_distrib, ← mul_sum] at ht
  linarith

theorem sineSplit (re im : ι → ℚ) :
    (∑ i ∈ s, ((re i)^2+(im i)^2)) - (∑ i ∈ s, ((re i)^2-(im i)^2))
      = 2*(∑ i ∈ s, (im i)^2) := by
  rw [sum_add_distrib, sum_sub_distrib]
  ring

theorem margins (p q : ℚ) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (hp' : p ≤ 1/2) (hq' : q ≤ 1/2) :
    0 ≤ 1-p-q ∧ p+q+(1-p-q)=1 ∧ p*1+q*0+(1-p-q)*0=p ∧
    p*0+q*1+(1-p-q)*0=q ∧ p*(1*0)+q*(0*1)+(1-p-q)*(0*0)=0 ∧
    0 ≤ p*q := by
  refine ⟨by linarith, by ring, by ring, by ring, by ring, mul_nonneg hp hq⟩

theorem permitted (m : ℚ) (hm : 2 < m) : 0 < 1/m ∧ 1/m < 1/2 := by
  have h : 0 < m := by linarith
  constructor
  · exact div_pos (by norm_num) h
  · rw [div_lt_div_iff₀ h (show (0:ℚ)<2 by norm_num)]
    linarith

theorem forbidden (m : ℚ) (h : 0 < m) (hm : m < 2) : 1 < 1/m+1/m := by
  rw [← add_div, lt_div_iff₀ h]
  linarith

theorem budget {d t e d0 corr g base err : ℚ}
    (he : 2*e=d-t) (hd : d=d0+corr)
    (ht : t=g-base+err) (hb : 984/1000 ≤ base)
    (hu : 2*e ≤ d0+98/100) (hr : err-corr ≤ 1/1000) :
    3/1000 ≤ g := by linarith

theorem lossTransfer {d d' t t' e e' g r r' : ℚ}
    (ha : 2*e=d-t) (hb : 2*e'=d'-t') (hd : d'-d=r) (ht : t'-t=r'-g) :
    2*(e'-e) = g + r - r' := by linarith

theorem price {g t m loss extra L : ℚ}
    (hl : 0 ≤ L) (ha : g-t ≤ 2*L*loss)
    (hb : loss - extra ≤ m) :
    g - t ≤ 2*L*(m+extra) := by
  exact ha.trans (mul_le_mul_of_nonneg_left (by linarith : loss ≤ m+extra) (by linarith))

#print axioms rowCarry
#print axioms signCarry
#print axioms oddMultiple
#print axioms energy
#print axioms sineSplit
#print axioms margins
#print axioms permitted
#print axioms forbidden
#print axioms budget
#print axioms lossTransfer
#print axioms price
end Alternating

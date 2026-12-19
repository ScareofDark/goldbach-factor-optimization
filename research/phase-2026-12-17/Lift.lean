import Mathlib.Data.Rat.Lemmas
import Mathlib.Algebra.Order.Field.Rat
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Data.Nat.GCD.Basic
import Mathlib.Data.Nat.Prime.Basic

namespace Lift
open Finset

theorem noWrap {a b n d : ℕ} (ha : a < n) (hb : b < n) (hn : n < d)
    (hc : (a+b)%d = n%d) : a+b = n := by
  rw [Nat.mod_eq_of_lt hn] at hc
  by_cases h : a+b < d
  · rwa [Nat.mod_eq_of_lt h] at hc
  have h₁ : d ≤ a+b := by omega
  rw [Nat.mod_eq_sub_mod h₁, Nat.mod_eq_of_lt (show a+b-d < d by omega)] at hc
  omega

theorem digitCarry (a b t u c p : ℕ) (hp : 0 < p) :
    (a+p*t)+(b+p*u)=a+b+p*c ↔ t+u=c := by
  rw [show (a+p*t)+(b+p*u)=a+b+p*(t+u) by ring]
  exact (Nat.add_left_cancel_iff).trans (Nat.mul_right_inj hp.ne')

theorem productPhase (a b s p : ℕ) (hp : p.Prime) (hs : ¬p ∣ s)
    (hn : ¬p ∣ a+b) : ¬p ∣ s*a+s*b := by
  rw [← Nat.mul_add]
  intro h
  rcases hp.dvd_mul.mp h with h|h
  · exact hs h
  · exact hn h

theorem slopeInvariance (p s a b u v : ℕ) (hp : p.Prime) (hs : ¬p ∣ s) :
    p ∣ u*(s*a)+v*(s*b) ↔ p ∣ u*a+v*b := by
  rw [show u*(s*a)+v*(s*b)=s*(u*a+v*b) by ring]
  constructor
  · intro h
    exact (hp.dvd_mul.mp h).resolve_left hs
  · exact fun h => dvd_mul_of_dvd_right h _

variable {ι : Type} (s : Finset ι)

theorem centerSplit (x y : ι → ℚ) (a b p : ℚ)
    (hx : ∑ i ∈ s, x i = a) (hy : ∑ i ∈ s, y i = b)
    (hs : (s.card : ℚ) = p) (hp : p ≠ 0) :
    (∑ i ∈ s, x i*y i) = a*b/p +
      ∑ i ∈ s, (x i-a/p)*(y i-b/p) := by
  simp only [sub_mul, mul_sub, sum_sub_distrib, sum_const, nsmul_eq_mul, ← sum_mul,
    ← mul_sum, hx, hy, hs]
  field_simp
  ring

theorem centerEmpty (x y : ι → ℚ) (a b p : ℚ)
    (hx : ∑ i ∈ s, x i = a) (hy : ∑ i ∈ s, y i = b)
    (hs : (s.card : ℚ) = p) (hp : p ≠ 0)
    (hzero : ∀ i ∈ s, x i*y i=0) :
    (∑ i ∈ s, (x i-a/p)*(y i-b/p)) = -(a*b/p) := by
  have h := centerSplit s x y a b p hx hy hs hp
  rw [sum_eq_zero hzero] at h
  linarith

theorem lowDeviation (x y : ι → ℚ) (h : ∀ i ∈ s, 0 ≤ x i*y i) :
    0 ≤ ∑ i ∈ s, x i*y i := sum_nonneg h

theorem lowQuadratic (x y : ι → ℚ)
    (hsq : ∑ i ∈ s, (x i)^2 = ∑ i ∈ s, (y i)^2) :
    -(∑ i ∈ s, (x i)^2) ≤ ∑ i ∈ s, x i*y i ∧
    (∑ i ∈ s, x i*y i) ≤ ∑ i ∈ s, (x i)^2 := by
  have h₁ : (∑ i ∈ s, (-(x i)^2-(y i)^2)) ≤ ∑ i ∈ s, 2*(x i*y i) :=
    sum_le_sum fun i _ => by nlinarith [sq_nonneg (x i+y i)]
  have h₂ : (∑ i ∈ s, 2*(x i*y i)) ≤ ∑ i ∈ s, ((x i)^2+(y i)^2) :=
    sum_le_sum fun i _ => by nlinarith [sq_nonneg (x i-y i)]
  rw [sum_sub_distrib, sum_neg_distrib, ← mul_sum] at h₁
  rw [sum_add_distrib, ← mul_sum] at h₂
  constructor <;> linarith

theorem deletePair (x y e : ℚ) (he : e^2=1) :
    ((1+e)*x)*((1-e)*y)=0 ∧ (e*x)*y+(-e*y)*x=0 ∧
      (e*x)*(-e*y)=-(x*y) := by
  have h : x*y*e^2 = x*y := by rw [he, mul_one]
  constructor
  · linarith
  constructor
  · ring
  · linarith

theorem transfer {base err corr kept total δ : ℚ}
    (hb : 0 < base) (hd : 0 < δ)
    (hk : kept = base+err+corr) (ht : kept ≤ total)
    (hc : -(1-δ)*base ≤ corr) (he : -δ*base/2 ≤ err) :
    0 < total := by
  nlinarith [mul_pos hd hb]

#print axioms noWrap
#print axioms digitCarry
#print axioms productPhase
#print axioms slopeInvariance
#print axioms centerSplit
#print axioms centerEmpty
#print axioms lowDeviation
#print axioms lowQuadratic
#print axioms deletePair
#print axioms transfer
end Lift

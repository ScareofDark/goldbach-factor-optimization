import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace Paired
open Finset

def state (x : ℝ) : Prop := x = 0 ∨ x = 1 ∨ x = 2
noncomputable def hit (x y : ℝ) : ℝ := if x = 0 ∧ y = 0 then 1 else 0
noncomputable def twiceMark (x : ℝ) : ℝ := x*(x-1)/2
noncomputable def score (x y : ℝ) : ℝ :=
  7 - 7*(x+y) + 6*(twiceMark x + twiceMark y) + 6*x*y - 2*x*y*(x+y-2)

theorem quadratic {x y : ℝ} (hx : state x) (hy : state y) :
    1 - x - y + (3/4)*x*y ≤ hit x y := by
  rcases hx with rfl|rfl|rfl <;> rcases hy with rfl|rfl|rfl <;> norm_num [hit]

theorem optimalCoefficient (k : ℝ)
    (h : ∀ x y : ℝ, state x → state y → 1 - x - y + k*x*y ≤ hit x y) :
    k ≤ 3/4 := by
  have h2 : state 2 := Or.inr (Or.inr rfl)
  have z := h 2 2 h2 h2
  norm_num [hit] at z
  linarith

theorem cubic {x y : ℝ} (hx : state x) (hy : state y) :
    score x y ≤ 8 * hit x y ∧ 8 * hit x y ≤ score x y + 1 := by
  rcases hx with rfl|rfl|rfl <;> rcases hy with rfl|rfl|rfl <;>
    norm_num [score, twiceMark, hit]

theorem sumCubic {ι : Type} (s : Finset ι) (w x y : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hx : ∀ i ∈ s, state (x i)) (hy : ∀ i ∈ s, state (y i)) :
    (∑ i ∈ s, w i * score (x i) (y i)) ≤ 8 * (∑ i ∈ s, w i * hit (x i) (y i)) ∧
    8 * (∑ i ∈ s, w i * hit (x i) (y i)) ≤
      (∑ i ∈ s, w i * score (x i) (y i)) + ∑ i ∈ s, w i := by
  rw [mul_sum, ← sum_add_distrib]
  constructor
  · refine sum_le_sum fun i hi => ?_
    rw [mul_left_comm]
    exact mul_le_mul_of_nonneg_left (cubic (hx i hi) (hy i hi)).1 (hw i hi)
  · refine sum_le_sum fun i hi => ?_
    rw [mul_left_comm]
    simpa only [mul_add, mul_one] using
      mul_le_mul_of_nonneg_left (cubic (hx i hi) (hy i hi)).2 (hw i hi)

-- The six masses are indexed by 00, 01, 02, 11, 12, 22 (both orientations combined).
def dataEq (g m t v r a b c d e h : ℝ) : Prop :=
  g = a+b+c+d+e+h ∧ m = b+2*c+2*d+3*e+4*h ∧ t = c+e+2*h ∧
  v = d+2*e+4*h ∧ r = e+4*h

def feasible (g m t v r h : ℝ) : Prop :=
  ∃ a b c d e : ℝ, 0 ≤ a ∧ 0 ≤ b ∧ 0 ≤ c ∧ 0 ≤ d ∧ 0 ≤ e ∧ 0 ≤ h ∧
    dataEq g m t v r a b c d e h

theorem recover {g m t v r a b c d e h : ℝ} (p : dataEq g m t v r a b c d e h) :
    a = g-m+t+v-r+h ∧ b = m-2*t-2*v+3*r-4*h ∧ c = t-r+2*h ∧
    d = v-2*r+4*h ∧ e = r-4*h := by
  obtain ⟨hg, hm, ht, hv, hr⟩ := p
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;> linarith

theorem interval (g m t v r h : ℝ) :
    feasible g m t v r h ↔
      0 ≤ h ∧ m-t-v+r-g ≤ h ∧ (r-t)/2 ≤ h ∧ (2*r-v)/4 ≤ h ∧
      h ≤ r/4 ∧ h ≤ (m-2*t-2*v+3*r)/4 := by
  constructor
  · rintro ⟨a,b,c,d,e,ha,hb,hc,hd,he,hh,p⟩
    obtain ⟨ea,eb,ec,ed,ee⟩ := recover p
    exact ⟨hh, by linarith, by linarith, by linarith, by linarith, by linarith⟩
  · rintro ⟨h0,h1,h2,h3,h4,h5⟩
    refine ⟨g-m+t+v-r+h, m-2*t-2*v+3*r-4*h, t-r+2*h, v-2*r+4*h, r-4*h,
      by linarith, by linarith, by linarith, by linarith, by linarith, h0, ?_⟩
    unfold dataEq
    refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;> ring

theorem width {g m t v r h k : ℝ} (p : feasible g m t v r h)
    (q : feasible g m t v r k) : 8*(k-h) ≤ g := by
  obtain ⟨h0,h1,h2,h3,_,_⟩ := (interval _ _ _ _ _ _).mp p
  obtain ⟨_,_,_,_,k1,k2⟩ := (interval _ _ _ _ _ _).mp q
  linarith

theorem sharp :
    feasible 8 16 4 8 4 0 ∧ feasible 8 16 4 8 4 1 := by
  norm_num [interval]

#print axioms quadratic
#print axioms optimalCoefficient
#print axioms cubic
#print axioms sumCubic
#print axioms recover
#print axioms interval
#print axioms width
#print axioms sharp
end Paired

import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace Capacity

-- The ordered 3 by 3 perturbation has zero row/column sums.  Its mixed
-- moments of degrees (1,1), (2,1), (1,2) also vanish.
theorem ordered (a b c d e f g h i r : ℝ) :
    (a-r)+(b+2*r)+(c-r)=a+b+c ∧
    (d+2*r)+(e-4*r)+(f+2*r)=d+e+f ∧
    (g-r)+(h+2*r)+(i-r)=g+h+i ∧
    (a-r)+(d+2*r)+(g-r)=a+d+g ∧
    (b+2*r)+(e-4*r)+(h+2*r)=b+e+h ∧
    (c-r)+(f+2*r)+(i-r)=c+f+i ∧
    (e-4*r)+2*(f+2*r)+2*(h+2*r)+4*(i-r)=e+2*f+2*h+4*i ∧
    (e-4*r)+2*(f+2*r)+4*(h+2*r)+8*(i-r)=e+2*f+4*h+8*i ∧
    (e-4*r)+4*(f+2*r)+2*(h+2*r)+8*(i-r)=e+4*f+2*h+8*i := by
  repeat' first | constructor | ring

theorem fourth (e f h i r : ℝ) :
    (e-4*r)+4*(f+2*r)+4*(h+2*r)+16*(i-r)=e+4*f+4*h+16*i-4*r := by
  ring

-- At least one of the two capacity conditions rules out any common t.
theorem impossible {a c d t : ℝ} (hc : 0 ≤ c) (hd : 0 ≤ d)
    (ht : 0 ≤ t) (h1 : c < 4*a) (h2 : d < 16*a)
    (p : 2*a ≤ (1-t)*c) (q : 4*a ≤ t^2*d) : False := by
  rcases le_total t (1/2) with h|h
  · have hh : 0 ≤ 1/4-t^2 := by nlinarith
    nlinarith [mul_nonneg hh hd]
  · nlinarith [mul_nonneg (sub_nonneg.mpr h) hc]

-- At t=1/2 ordered capacities: c01, c02, c11, c12, c22.
-- Apply the same statement to the transposed cell.
theorem half {a c d e f i : ℝ} (ha : 0 ≤ a)
    (hc : 4*a ≤ c) (hd : 2*a ≤ d) (he : 16*a ≤ e)
    (hf : 8*a ≤ 3*f) (hi : 4*a ≤ i) :
    0 ≤ c/2+2*a ∧ c/2+2*a ≤ c ∧ 0 ≤ d/2-a ∧ d/2-a ≤ d ∧
    0 ≤ e/4-4*a ∧ e/4-4*a ≤ e ∧ 0 ≤ f/4+2*a ∧ f/4+2*a ≤ f ∧
    0 ≤ i/4-a ∧ i/4-a ≤ i := by
  repeat' first | constructor | linarith

theorem realize {s cap target : ℝ} (hs : 0 ≤ s) (hc : 0 < cap)
    (hm : target ≤ cap) (he : s^2*cap = target) :
    s ≤ 1 ∧ ∀ x y : ℝ, (x*s)*(y*s)*cap=x*y*target := by
  constructor
  · by_contra hn
    have h : 1 < s := lt_of_not_ge hn
    have hd : 0 < s^2-1 := by nlinarith
    nlinarith [mul_pos hd hc]
  · intro x y
    rw [← he]
    ring

#print axioms ordered
#print axioms fourth
#print axioms impossible
#print axioms half
#print axioms realize
end Capacity

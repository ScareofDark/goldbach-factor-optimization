import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace Threshold

-- The six entries combine orientations, in order 00, 01, 02, 11, 12, 22.
def table (a b c d e h g m t v r : ℝ) : Prop :=
  g=a+b+c+d+e+h ∧ m=b+2*c+2*d+3*e+4*h ∧ t=c+e+2*h ∧
  v=d+2*e+4*h ∧ r=e+4*h

theorem score {a b c d e h g m t v r : ℝ} (p : table a b c d e h g m t v r) :
    4*(g-m+t)+3*v-2*r=4*a-d := by
  obtain ⟨hg,hm,ht,hv,hr⟩ := p
  linarith

theorem zeroPossible {a b c d e h g m t v r : ℝ}
    (p : table a b c d e h g m t v r) (ha : 0 ≤ a) (hb : 0 ≤ b) (he : 0 ≤ e) :
    (∃ b' c' d' e' h' : ℝ, 0 ≤ b' ∧ 0 ≤ c' ∧ 0 ≤ d' ∧ 0 ≤ e' ∧ 0 ≤ h' ∧
      table 0 b' c' d' e' h' g m t v r) ↔ a ≤ h ∧ 2*a ≤ c ∧ 4*a ≤ d := by
  obtain ⟨hg,hm,ht,hv,hr⟩ := p
  constructor
  · rintro ⟨b',c',d',e',h',_,hc',hd',_,hh',hg',hm',ht',hv',hr'⟩
    exact ⟨by linarith, by linarith, by linarith⟩
  · rintro ⟨h1,h2,h3⟩
    refine ⟨b+4*a,c-2*a,d-4*a,e+4*a,h-a, by linarith, by linarith,
      by linarith, by linarith, by linarith, ?_⟩
    unfold table
    refine ⟨?_,?_,?_,?_,?_⟩ <;> linarith

-- All entries are already divided by a positive reference mass.
theorem below {a d alpha : ℝ} (ha : 999/1000 ≤ a)
    (hd : d ≤ alpha^2+1/1000) (hp : 0 ≤ alpha) (hu : alpha ≤ 1997/1000) :
    0 < 4*a-d := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hu) (show 0 ≤ 1997/1000 + alpha by linarith)]

theorem above {a d c h alpha beta : ℝ} (ha : a ≤ 1001/1000)
    (hd : alpha^2-1/1000 ≤ d) (hc : 2*beta-1/1000 ≤ c)
    (hh : beta^2-1/1000 ≤ h) (hp : 2003/1000 ≤ alpha) (hq : 2 ≤ beta) :
    a ≤ h ∧ 2*a ≤ c ∧ 4*a ≤ d := by
  refine ⟨?_,by linarith,?_⟩
  · nlinarith [mul_nonneg (sub_nonneg.mpr hq) (show 0 ≤ beta+2 by linarith)]
  · nlinarith [mul_nonneg (sub_nonneg.mpr hp) (show 0 ≤ alpha+2003/1000 by linarith)]

theorem rounded {a d lo hi : ℝ} (ha : lo ≤ a) (hd : d ≤ hi)
    (hp : 0 < lo) (r : 1000*hi < 776*lo) :
    0 < a ∧ (806/1000)*a < a-d/4 := by
  exact ⟨by linarith, by linarith⟩

#print axioms score
#print axioms zeroPossible
#print axioms below
#print axioms above
#print axioms rounded
end Threshold

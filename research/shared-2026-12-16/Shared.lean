import Std

namespace Shared

def cut (X d : Nat) (m : Int) : Int :=
  if d ≤ X then m else 0

theorem paired (X r d : Nat) (m : Int) (hr : 1 ≤ r) :
    cut X d m + cut X (r*d) (-m) =
    if d ≤ X ∧ X < r*d then m else 0 := by
  have h : d ≤ r*d := by
    simpa using Nat.mul_le_mul_right d hr
  unfold cut
  split <;> split <;> split <;> omega

theorem pairedSum (X r : Nat) (hr : 1 ≤ r) (ds : List Nat) (m : Nat → Int) :
    (ds.map (fun d => cut X d (m d))).sum +
    (ds.map (fun d => cut X (r*d) (-m d))).sum =
    (ds.map (fun d => if d ≤ X ∧ X < r*d then m d else 0)).sum := by
  induction ds with
  | nil => simp
  | cons d ds ih =>
    simp only [List.map_cons, List.sum_cons]
    have h := paired X r d (m d) hr
    omega

theorem highLow (u v : Int) (a t X Y : Nat) (h : X ≤ Y) :
    (if a*X < t then u else 0) + (if a*Y < t then v-u else 0) =
    if a*X < t then (if a*Y < t then v else u) else 0 := by
  have h' := Nat.mul_le_mul_left a h
  by_cases h₁ : a*X < t
  · by_cases h₂ : a*Y < t <;> simp [h₁, h₂] <;> omega
  · have h₂ : ¬ a*Y < t := by omega
    simp [h₁,h₂]

theorem reflected (a b : Int) :
    (a+b)*(a+b) - (a-b)*(a-b) = 4*(a*b) := by
  simp only [Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub, Int.mul_comm b a]
  omega

theorem oddBound (a b : Int) :
    -((a-b)*(a-b)) ≤ 4*(a*b) := by
  have h : 0 ≤ (a+b)*(a+b) := by
    by_cases hp : 0 ≤ a+b
    · exact Int.mul_nonneg hp hp
    · have hn : 0 ≤ -(a+b) := by omega
      simpa only [Int.neg_mul, Int.mul_neg, Int.neg_neg] using Int.mul_nonneg hn hn
  have he := reflected a b
  omega

theorem squarePivot (p s h : Int) :
    (p*s+h)*(p*s+h) = p*(p*s*s + 2*s*h) + h*h := by
  rw [show 2*s = s+s by omega]
  simp only [Int.mul_add, Int.mul_comm, Int.mul_left_comm]
  <;> try omega

theorem prune (bound score best err actual incumbent : Int)
    (hl : bound ≤ score) (he : score-err ≤ actual)
    (hu : incumbent ≤ best+err) (ht : best+2*err < bound) :
    incumbent < actual := by omega

theorem transfer (major minor total den error margin : Int)
    (he : total ≥ den + major + minor - error)
    (hm : major ≥ -error) (hs : minor ≥ -den + margin)
    (h : 2*error < margin) : 0 < total := by omega

#print axioms paired
#print axioms pairedSum
#print axioms highLow
#print axioms reflected
#print axioms oddBound
#print axioms squarePivot
#print axioms prune
#print axioms transfer

end Shared

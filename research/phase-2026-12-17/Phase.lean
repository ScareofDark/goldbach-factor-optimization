import Mathlib.Data.Rat.Lemmas
import Mathlib.Algebra.Order.Field.Rat
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Data.Nat.GCD.Basic
import Mathlib.Data.Nat.Prime.Basic
import Mathlib.Data.Int.DivMod
import Mathlib.Tactic.NormNum

namespace Phase
open Finset

theorem gcdPair {a b p q : ℕ} (ha : 0 < a) (hb : 0 < b)
    (hp : p.Prime) (hq : q.Prime) (hb' : b < p) (ha' : a < q) :
    Nat.gcd a (p*a+q*b) = Nat.gcd b (p*a+q*b) := by
  have hqa : Nat.Coprime q a := hq.coprime_iff_not_dvd.mpr
    (fun h => (not_le_of_gt ha') (Nat.le_of_dvd ha h))
  have hpb : Nat.Coprime p b := hp.coprime_iff_not_dvd.mpr
    (fun h => (not_le_of_gt hb') (Nat.le_of_dvd hb h))
  calc
    _ = Nat.gcd a (q*b) := by rw [Nat.add_comm, Nat.gcd_add_mul_right_right]
    _ = Nat.gcd b a := by rw [Nat.gcd_comm a, hqa.gcd_mul_left_cancel]
    _ = Nat.gcd b (p*a) := by rw [Nat.gcd_comm b (p*a), hpb.gcd_mul_left_cancel, Nat.gcd_comm]
    _ = _ := by rw [Nat.gcd_add_mul_right_right]

theorem highPair {a b p q N : ℕ} (ha : 0 < a) (hb : 0 < b)
    (hp : p.Prime) (hq : q.Prime) (h : N = p*a+q*b)
    (hlarge : N < p*q) : Nat.gcd a N = Nat.gcd b N := by
  have ha' : a < q := by
    by_contra! hj
    have hx := Nat.mul_le_mul_left p hj
    omega
  have hb' : b < p := by
    by_contra! hj
    have hx := Nat.mul_le_mul_right q hj
    rw [Nat.mul_comm b q] at hx
    omega
  exact h.symm ▸ gcdPair ha hb hp hq hb' ha'

theorem entryUpper {e d : ℚ} (hd : 0 ≤ d) (hl : -d ≤ e) (hu : e ≤ d)
    (x y : ℚ) : e*x*y ≤ (d/2*x^2)+(d/2*y^2) := by
  rcases le_total 0 (x*y) with h|h
  · have ht := mul_le_mul_of_nonneg_right hu h
    have hm := mul_nonneg hd (sq_nonneg (x-y))
    nlinarith
  · have ht := mul_le_mul_of_nonpos_right hl h
    have hm := mul_nonneg hd (sq_nonneg (x+y))
    nlinarith

variable {ι : Type} (s : Finset ι)

def quad (A : ι → ι → ℚ) (x : ι → ℚ) : ℚ :=
  ∑ i ∈ s, ∑ j ∈ s, A i j * x i * x j

def dot (b x : ι → ℚ) : ℚ := ∑ i ∈ s, b i * x i

theorem boundError {d : ℚ} (hd : 0 ≤ d) (e : ι → ι → ℚ)
    (h : ∀ i ∈ s, ∀ j ∈ s, -d ≤ e i j ∧ e i j ≤ d)
    (x : ι → ℚ) :
    quad s e x ≤ s.card*d*(∑ i ∈ s, (x i)^2) := by
  calc
    _ ≤ ∑ i ∈ s, ∑ j ∈ s, (d/2*(x i)^2 + d/2*(x j)^2) :=
      sum_le_sum fun i hi => sum_le_sum fun j hj =>
        entryUpper hd (h i hi j hj).1 (h i hi j hj).2 _ _
    _ = _ := by
      simp only [sum_add_distrib, sum_const, nsmul_eq_mul, ← mul_sum]
      ring

theorem rankSquare (b x : ι → ℚ) (p : ℚ) :
    quad s (fun i j => b i * b j / p) x = dot s b x ^ 2 / p := by
  unfold quad dot
  rw [pow_two, div_eq_mul_inv, sum_mul, sum_mul]
  apply sum_congr rfl
  intro i _
  rw [mul_sum, sum_mul]
  apply sum_congr rfl
  intro j _
  ring

theorem subQuad (A B : ι → ι → ℚ) (x : ι → ℚ) :
    quad s (fun i j => A i j - B i j) x = quad s A x - quad s B x := by
  simp only [quad, sub_mul, sum_sub_distrib]

theorem schurStep {d p : ℚ} (hp : 0 < p) (hd : 0 ≤ d)
    (A J : ι → ι → ℚ) (b x : ι → ℚ) (t : ℚ)
    (herr : ∀ i ∈ s, ∀ j ∈ s,
      -d ≤ b i*b j/p-J i j ∧ b i*b j/p-J i j ≤ d) :
    (p*t+dot s b x)^2/p + (quad s (fun i j => A i j-J i j) x -
       s.card*d*(∑ i ∈ s, (x i)^2)) ≤ p*t^2 + 2*t*dot s b x + quad s A x := by
  have he := boundError s hd (fun i j => b i*b j/p-J i j) herr x
  rw [subQuad s (fun i j => b i*b j/p) J, rankSquare] at he
  rw [subQuad]
  have hsq : (p*t+dot s b x)^2/p = p*t^2 + 2*t*dot s b x + dot s b x ^ 2/p := by
    field_simp
    ring
  rw [hsq]
  linarith

theorem schurPositive {d p : ℚ} (hp : 0 < p) (hd : 0 ≤ d)
    (A J : ι → ι → ℚ) (b : ι → ℚ)
    (herr : ∀ i ∈ s, ∀ j ∈ s,
      -d ≤ b i*b j/p-J i j ∧ b i*b j/p-J i j ≤ d)
    (hrest : ∀ x, 0 ≤ quad s (fun i j => A i j-J i j) x - s.card*d*(∑ i ∈ s, (x i)^2))
    (t : ℚ) (x : ι → ℚ) :
    0 ≤ p*t^2 + 2*t*dot s b x + quad s A x := by
  exact le_trans (add_nonneg (div_nonneg (sq_nonneg _) hp.le) (hrest x))
    (schurStep s hp hd A J b x t herr)

theorem quotientBound (a b k : ℤ) (hb : 0 < b)
    (hlo : -b ≤ a-b*k) (hhi : a-b*k ≤ b) :
    -(1:ℚ) ≤ (a:ℚ)/b-k ∧ (a:ℚ)/b-k ≤ 1 := by
  have hb' : (0:ℚ) < b := by exact_mod_cast hb
  have h1 : -(b:ℚ) ≤ a-(b:ℚ)*k := by exact_mod_cast hlo
  have h2 : (a:ℚ)-(b:ℚ)*k ≤ b := by exact_mod_cast hhi
  constructor
  · rw [le_sub_iff_add_le, le_div_iff₀ hb']
    linarith
  · rw [sub_le_iff_le_add, div_le_iff₀ hb']
    linarith

theorem truncBound (a b : ℤ) (hb : 0 < b) :
    -(1:ℚ) ≤ (a:ℚ)/b-a.tdiv b ∧ (a:ℚ)/b-a.tdiv b ≤ 1 := by
  have hm : (a.tmod b).natAbs < b.natAbs := by
    rw [Int.natAbs_tmod]
    exact Nat.mod_lt _ (by omega)
  rw [Int.tmod_def] at hm
  exact quotientBound _ _ _ hb (by omega) (by omega)

theorem floorBound (a b : ℤ) (hb : 0 < b) :
    -(1:ℚ) ≤ (a:ℚ)/b-((a/b : ℤ):ℚ) ∧ (a:ℚ)/b-((a/b : ℤ):ℚ) ≤ 1 := by
  have hlo := Int.emod_nonneg a hb.ne'
  have hhi := Int.emod_lt_of_pos a hb
  rw [Int.emod_def] at hlo hhi
  exact quotientBound _ _ _ hb (by omega) (by omega)

theorem fixedProduct (u v p R M : ℤ) (hp : 0 < p) (hR : 0 < R)
    (hv : -M ≤ v ∧ v ≤ M) :
    let k := (u*R).tdiv p
    let j := k*v/R
    let d : ℚ := 2+((M/R:ℤ):ℚ);
    -d ≤ (u:ℚ)*v/p-j ∧ (u:ℚ)*v/p-j ≤ d := by
  let k := (u*R).tdiv p
  have ht : -(1:ℚ) ≤ ((u:ℚ)*R)/p-k ∧ ((u:ℚ)*R)/p-k ≤ 1 := by
    simpa only [k, Int.cast_mul] using truncBound (u*R) p hp
  have hf := floorBound (k*v) R hR
  rw [Int.cast_mul] at hf
  have hq := (floorBound M R hR).2
  have hr : (0:ℚ) < R := by exact_mod_cast hR
  have hp' : (0:ℚ) < p := by exact_mod_cast hp
  have hv' : -(M:ℚ) ≤ v ∧ (v:ℚ) ≤ M := by exact_mod_cast hv
  have hx : |((u:ℚ)*R/p-k)*v| ≤ M := by
    apply abs_le.mpr
    rcases le_total (0:ℚ) v with hv0|hv0
    · have a := mul_le_mul_of_nonneg_right ht.1 hv0
      have b := mul_le_mul_of_nonneg_right ht.2 hv0
      constructor <;> linarith
    · have a := mul_le_mul_of_nonpos_right ht.1 hv0
      have b := mul_le_mul_of_nonpos_right ht.2 hv0
      constructor <;> linarith
  have hi := div_le_div_of_nonneg_right (abs_le.mp hx).2 hr.le
  have lo := div_le_div_of_nonneg_right (abs_le.mp hx).1 hr.le
  have hid : ((u:ℚ)*R/p-k)*v/R = (u:ℚ)*v/p-(k:ℚ)*v/R := by
    field_simp
  rw [hid] at hi lo
  rw [neg_div] at lo
  change -(2+((M/R:ℤ):ℚ)) ≤ (u:ℚ)*v/p-((k*v/R:ℤ):ℚ) ∧
    (u:ℚ)*v/p-((k*v/R:ℤ):ℚ) ≤ 2+((M/R:ℤ):ℚ)
  constructor <;> linarith

section Certificate
variable [DecidableEq ι]

theorem diagQuad (r x : ι → ℚ) :
    quad s (fun i j => if i = j then r i else 0) x =
      ∑ i ∈ s, r i * (x i)^2 := by
  unfold quad
  apply sum_congr rfl
  intro i hi
  rw [sum_eq_single_of_mem i hi]
  · simp [sq, mul_assoc]
  · intro j _ hj
    simp [Ne.symm hj]

omit [DecidableEq ι] in
theorem addQuad (A B : ι → ι → ℚ) (x : ι → ℚ) :
    quad s (fun i j => A i j + B i j) x = quad s A x + quad s B x := by
  simp only [quad, add_mul, sum_add_distrib]

theorem splitQuad (i : ι) (hi : i ∉ s) (A : ι → ι → ℚ)
    (hs : ∀ j ∈ s, A i j = A j i) (x : ι → ℚ) :
    quad (insert i s) A x =
      A i i*(x i)^2 + 2*x i*dot s (fun j => A j i) x + quad s A x := by
  have hh : (∑ j ∈ s, A i j*x i*x j) = x i*dot s (fun j => A j i) x := by
    unfold dot
    rw [mul_sum]
    apply sum_congr rfl
    intro j hj
    rw [hs j hj]
    ring
  have ht : (∑ j ∈ s, A j i*x j*x i) = x i*dot s (fun j => A j i) x := by
    unfold dot
    rw [mul_sum]
    apply sum_congr rfl
    intro j _
    ring
  unfold quad
  simp only [sum_insert hi, sum_add_distrib, hh, ht]
  ring

inductive Valid : Finset ι → (ι → ι → ℚ) → Prop where
  | base (A : ι → ι → ℚ) : Valid ∅ A
  | step {s : Finset ι} {A : ι → ι → ℚ} (i : ι) (hi : i ∉ s)
      (hs : ∀ j ∈ s, A i j = A j i) (hp : 0 < A i i)
      (d : ℚ) (hd : 0 ≤ d) (J : ι → ι → ℚ)
      (he : ∀ j ∈ s, ∀ k ∈ s,
        -d ≤ A j i*A k i/A i i-J j k ∧ A j i*A k i/A i i-J j k ≤ d)
      (tail : Valid s (fun j k => A j k - J j k - if j = k then s.card*d else 0)) :
      Valid (insert i s) A

theorem validNonnegative (A : ι → ι → ℚ) (cert : Valid s A) (x : ι → ℚ) :
    0 ≤ quad s A x := by
  induction cert with
  | base => simp [quad]
  | @step s A i hi hs hp d hd J he _ ih =>
    rw [splitQuad s i hi A hs]
    have ht := ih
    rw [subQuad s (fun j k => A j k - J j k)
      (fun j k => if j = k then s.card*d else 0), diagQuad s (fun _ => s.card*d),
      ← mul_sum] at ht
    exact le_trans (add_nonneg (div_nonneg (sq_nonneg _) hp.le) ht)
      (schurStep s hp hd A J (fun j => A j i) x (x i) he)

theorem signLower (K : ι → ι → ℚ) (r x : ι → ℚ)
    (cert : Valid s (fun i j => K i j + if i = j then r i else 0))
    (hx : ∀ i ∈ s, (x i)^2 = 1) :
    -(∑ i ∈ s, r i) ≤ quad s K x := by
  have t := validNonnegative s _ cert x
  rw [addQuad s K (fun i j => if i = j then r i else 0), diagQuad] at t
  have h : (∑ i ∈ s, r i * (x i)^2) = ∑ i ∈ s, r i := by
    apply sum_congr rfl
    intro i hi
    rw [hx i hi, mul_one]
  rw [h] at t
  linarith

theorem signBudget (K : ι → ι → ℚ) (r x : ι → ℚ)
    (cert : Valid s (fun i j => K i j + if i = j then r i else 0))
    (hx : ∀ i ∈ s, (x i)^2 = 1)
    (C E den truth : ℚ) (hden : 0 < den)
    (ht : C+quad s K x-E ≤ truth)
    (hb : (∑ i ∈ s, r i) < C-E+den*930/1000) :
    -(93:ℚ)/100 < truth/den := by
  have h := signLower s K r x cert hx
  rw [lt_div_iff₀ hden]
  linarith
end Certificate

#print axioms gcdPair
#print axioms highPair
#print axioms entryUpper
#print axioms boundError
#print axioms rankSquare
#print axioms subQuad
#print axioms schurStep
#print axioms schurPositive
#print axioms quotientBound
#print axioms truncBound
#print axioms floorBound
#print axioms fixedProduct
#print axioms diagQuad
#print axioms addQuad
#print axioms splitQuad
#print axioms validNonnegative
#print axioms signLower
#print axioms signBudget
end Phase

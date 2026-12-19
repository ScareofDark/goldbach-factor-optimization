import Std

/- LD-L01. Integer numerators are allowed in the exact denominator formula.
   Counting uses the nonnegative representative of c modulo h. -/
namespace Shifted

theorem denominator (c b : Int) (h d : Nat) (hh : h ≠ 0) (hd : d ≠ 0) :
    let g := h.gcd d
    let v := c * ↑(d / g) + b * ↑(h / g)
    let z := (h / g) * d
    (mkRat c h + mkRat b d).den = z / v.natAbs.gcd z := by
  let g := h.gcd d
  have gp : 0 < g := Nat.gcd_pos_of_pos_right h (by omega)
  have dh : g * (h / g) = h := Nat.mul_div_cancel' (Nat.gcd_dvd_left h d)
  have dd : g * (d / g) = d := Nat.mul_div_cancel' (Nat.gcd_dvd_right h d)
  have hz : (h / g) * d ≠ 0 := Nat.mul_ne_zero (by
    intro he
    rw [he, Nat.mul_zero] at dh
    exact hh dh.symm) hd
  have eq : c * ↑d + b * ↑h = (g : Int) * (c * ↑(d / g) + b * ↑(h / g)) := by
    rw [Int.mul_add, Int.mul_left_comm (↑g) c, Int.mul_left_comm (↑g) b,
        ← Int.natCast_mul, ← Int.natCast_mul, dd, dh]
  have eqd : h * d = g * ((h / g) * d) := by rw [← Nat.mul_assoc, dh]
  dsimp only
  rw [Rat.mkRat_add_mkRat c b hh hd, eq, eqd, Rat.mkRat_mul_left (Nat.ne_of_gt gp),
      Rat.den_mkRat, if_neg hz, Nat.gcd_comm]

private theorem cancel {t n a : Nat} (q : t.gcd a = 1) (h : t ∣ n * a) : t ∣ n := by
  have e := Nat.dvd_gcd (Nat.dvd_mul_left t n) h
  rw [Nat.gcd_mul_left, q, Nat.mul_one] at e
  exact e

/-- For the actual gcd t, show that t divides d and that h/g is invertible mod t. -/
theorem divisor (c h d b : Nat) (hh : 0 < h) (hc : c.gcd h = 1) :
    let g := h.gcd d
    let a := h / g
    let v := c * (d / g) + b * a
    let t := v.gcd (a * d)
    t ∣ d ∧ t.gcd a = 1 := by
  let g := h.gcd d
  let a := h / g
  let e := d / g
  let v := c * e + b * a
  let t := v.gcd (a * d)
  have gp : 0 < g := Nat.gcd_pos_of_pos_left d hh
  have ha : g * a = h := Nat.mul_div_cancel' (Nat.gcd_dvd_left h d)
  have he : g * e = d := Nat.mul_div_cancel' (Nat.gcd_dvd_right h d)
  have ea : e.gcd a = 1 := by
    apply Nat.mul_left_cancel gp
    rw [← Nat.gcd_mul_left, he, ha, Nat.mul_one, Nat.gcd_comm]
  have qa : (v.gcd a) = 1 := by
    unfold v
    rw [Nat.gcd_add_mul_right_left]
    let j := (c * e).gcd a
    have ja : j ∣ a := Nat.gcd_dvd_right _ _
    have je : j.gcd e = 1 := by
      apply Nat.eq_one_of_dvd_one
      rw [← ea, Nat.gcd_comm e a]
      exact Nat.dvd_gcd (Nat.dvd_trans (Nat.gcd_dvd_left _ _) ja) (Nat.gcd_dvd_right _ _)
    have jh : j ∣ h := Nat.dvd_trans ja (ha ▸ Nat.dvd_mul_left a g)
    have jc : j ∣ c := cancel je (Nat.gcd_dvd_left _ _)
    exact Nat.eq_one_of_dvd_one (hc ▸ Nat.dvd_gcd jc jh)
  have tv : t ∣ v := Nat.gcd_dvd_left _ _
  have ta : t.gcd a = 1 := by
    apply Nat.eq_one_of_dvd_one
    rw [← qa]
    exact Nat.dvd_gcd (Nat.dvd_trans (Nat.gcd_dvd_left _ _) tv) (Nat.gcd_dvd_right _ _)
  have td : t ∣ a * d := Nat.gcd_dvd_right _ _
  rw [Nat.mul_comm] at td
  exact ⟨cancel ta td, ta⟩

private theorem sameBlock {t a z i j : Nat} (ht : 0 < t) (ha : t.gcd a = 1)
    (hi : t ∣ z + i * a) (hj : t ∣ z + j * a) (he : i / t = j / t) : i = j := by
  have step (u v : Nat) (hu : t ∣ z + u * a) (hv : t ∣ z + v * a)
      (eq : u / t = v / t) : u ≤ v := by
    have e := Nat.dvd_sub hu hv
    rw [Nat.add_sub_add_left, ← Nat.sub_mul] at e
    have f := cancel ha e
    have h1 := Nat.lt_div_mul_add (a := u) ht
    rw [eq] at h1
    have h2 := Nat.div_mul_le_self v t
    by_cases h : 0 < u - v
    · have := Nat.le_of_dvd h f
      omega
    · omega
  exact Nat.le_antisymm (step i j hi hj he) (step j i hj hi he.symm)

/-- Any list of distinct shifts in the indicated congruence class has length ≤ d/t. -/
theorem multiplicity (d t a z : Nat) (ht : 0 < t) (td : t ∣ d) (ha : t.gcd a = 1)
    (bs : List Nat) (hn : bs.Nodup) (hb : ∀ b ∈ bs, b < d ∧ t ∣ z + b * a) :
    bs.length ≤ d / t := by
  have nd : (bs.map (· / t)).Nodup := by
    induction bs with
    | nil => exact List.nodup_nil
    | cons i xs ih =>
      obtain ⟨hni, hns⟩ := List.nodup_cons.mp hn
      have hi := (hb i (by simp)).2
      have hx : ∀ j ∈ xs, j < d ∧ t ∣ z + j * a :=
        fun j hj => hb j (List.mem_cons_of_mem i hj)
      apply List.nodup_cons.mpr
      refine ⟨?_, ih hns hx⟩
      intro e
      obtain ⟨j, hj, hq⟩ := List.mem_map.mp e
      have eq := sameBlock ht ha (hx j hj).2 hi hq
      exact hni (eq ▸ hj)
  have sub : bs.map (· / t) ⊆ List.range (d / t) := by
    intro i hi
    obtain ⟨j, hj, rfl⟩ := List.mem_map.mp hi
    exact List.mem_range.mpr (Nat.div_lt_div_of_lt_of_dvd td (hb j hj).1)
  simpa using nd.length_le_of_subset sub

/-- A single fibre of the actual gcd in the counting proof. -/
theorem gcdFiber (c h d t : Nat) (hh : 0 < h) (hd : 0 < d) (hc : c.gcd h = 1)
    (bs : List Nat) (hn : bs.Nodup)
    (hb : ∀ b ∈ bs, b < d ∧
       (c * (d / h.gcd d) + b * (h / h.gcd d)).gcd ((h / h.gcd d) * d) = t) :
    bs.length ≤ d / t := by
  cases bs with
  | nil => exact Nat.zero_le _
  | cons b xs =>
    have et := (hb b (by simp)).2
    have q := divisor c h d b hh hc
    dsimp only at q
    rw [et] at q
    have ht : 0 < t := by
      by_cases ht0 : t = 0
      · have tdiv := q.1
        rw [ht0] at tdiv
        exact False.elim ((Nat.ne_of_gt hd) (Nat.eq_zero_of_zero_dvd tdiv))
      · omega
    apply multiplicity d t (h / h.gcd d) (c * (d / h.gcd d)) ht q.1 q.2 _ hn
    intro j hj
    obtain ⟨hj1,hj2⟩ := hb j hj
    exact ⟨hj1, hj2 ▸ Nat.gcd_dvd_left _ _⟩

end Shifted

#print axioms Shifted.denominator
#print axioms Shifted.divisor
#print axioms Shifted.multiplicity
#print axioms Shifted.gcdFiber

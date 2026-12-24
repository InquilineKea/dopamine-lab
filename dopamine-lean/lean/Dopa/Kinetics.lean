/-
  Dopa.Kinetics — the rate laws used by the dopamine model, and the algebraic
  facts about them that the simulator relies on.

  All statements are over an arbitrary linearly ordered field (see Dopa.Field),
  so they hold over ℝ.  Concentrations are *not* assumed non-negative by the
  type; positivity is a hypothesis wherever it is needed, which is exactly the
  point: the page shows the simulator's current values against these hypotheses.
-/
import Dopa.Field

namespace Dopa

universe u
variable {α : Type u} [LOField α]

open LOField

local notation:max a "⁻¹" => LOField.inv a

/-- A poor man's `ring`: expand products over sums, then AC-normalise. -/
local macro "field_ring" : tactic =>
  `(tactic| simp only [left_distrib, right_distrib, mul_one, one_mul,
      mul_zero, zero_mul, add_zero, zero_add, mul_assoc, mul_comm,
      mul_left_comm, add_assoc, add_comm, add_left_comm])

/-! ## Michaelis–Menten

`mm V K S = V·S/(K+S)`: irreversible one-substrate kinetics.  Used for AADC,
DAT, VMAT2, MAO, COMT and the tyrosine transporter. -/

def mm (V K S : α) : α := V * S / (K + S)

theorem mm_zero (V K : α) (hK : 0 < K) : mm V K 0 = (0:α) := by
  unfold mm
  rw [mul_zero, add_zero]
  rw [div_eq, zero_mul]

/-- The velocity is positive on positive substrate. -/
theorem mm_pos {V K S : α} (hV : 0 < V) (hK : 0 < K) (hS : 0 < S) :
    0 < mm V K S := div_pos (mul_pos hV hS) (add_pos hK hS)

theorem mm_nonneg {V K S : α} (hV : 0 < V) (hK : 0 < K) (hS : 0 ≤ S) :
    0 ≤ mm V K S := by
  unfold mm
  exact div_nonneg (mul_nonneg (le_of_lt hV) hS)
    (lt_of_lt_of_le hK (by have := add_le_add (le_refl K) hS; rwa [add_zero] at this))

/-- **Saturation bound.** The velocity never reaches `Vmax`, for any substrate
concentration `S ≥ 0`.  This is the bound the page checks live. -/
theorem mm_lt_vmax {V K S : α} (hV : 0 < V) (hK : 0 < K) (hS : 0 ≤ S) :
    mm V K S < V := by
  have hden : (0:α) < K + S := by
    have := add_le_add (le_refl K) hS; rw [add_zero] at this
    exact lt_of_lt_of_le hK this
  unfold mm
  rw [div_lt_iff hden, left_distrib]
  have h1 : V * S < V * K + V * S := by
    have := add_lt_add_right (V * S) (mul_pos hV hK)
    rwa [zero_add] at this
  exact h1

/-- **Monotone in substrate.** Strictly increasing in `S`. -/
theorem mm_strict_mono {V K a b : α} (hV : 0 < V) (hK : 0 < K)
    (ha : 0 ≤ a) (hab : a < b) : mm V K a < mm V K b := by
  have hda : (0:α) < K + a := by
    have := add_le_add (le_refl K) ha; rw [add_zero] at this
    exact lt_of_lt_of_le hK this
  have hdb : (0:α) < K + b := lt_trans hda (add_lt_add_left K hab)
  unfold mm
  rw [div_lt_div_iff hda hdb]
  -- V*a*(K+b) < V*b*(K+a)   ⟺   V*K*a < V*K*b
  have key : V * a * (K + b) + (V * K) * a = V * a * K + V * a * b + (V * K) * a := by
    field_ring
  have h : (V * K) * a < (V * K) * b := mul_lt_mul_of_pos_left hab (mul_pos hV hK)
  -- rewrite both sides into the shape  (common) + V*K*x
  have e1 : V * a * (K + b) = V * a * b + (V * K) * a := by field_ring
  have e2 : V * b * (K + a) = V * a * b + (V * K) * b := by field_ring
  rw [e1, e2]
  exact add_lt_add_left (V * a * b) h

/-- **Monotone in Vmax.** More transporter, more flux, at fixed substrate. -/
theorem mm_strict_mono_vmax {V W K S : α} (hK : 0 < K) (hS : 0 < S)
    (hVW : V < W) : mm V K S < mm W K S := by
  have hden : (0:α) < K + S := add_pos hK hS
  unfold mm
  rw [div_lt_div_iff hden hden]
  have h : V * S * (K + S) < W * S * (K + S) :=
    mul_lt_mul_of_pos_right (mul_lt_mul_of_pos_right hVW hS) hden
  exact h

/-- **Antitone in Km.** Higher Km (weaker affinity) means lower flux. -/
theorem mm_strict_anti_km {V K L S : α} (hV : 0 < V) (hK : 0 < K) (hS : 0 < S)
    (hKL : K < L) : mm V L S < mm V K S := by
  have hdK : (0:α) < K + S := add_pos hK hS
  have hdL : (0:α) < L + S := add_pos (lt_trans hK hKL) hS
  unfold mm
  rw [div_lt_div_iff hdL hdK]
  have h : (V * S) * K < (V * S) * L := mul_lt_mul_of_pos_left hKL (mul_pos hV hS)
  have e1 : V * S * (K + S) = V * S * S + (V * S) * K := by field_ring
  have e2 : V * S * (L + S) = V * S * S + (V * S) * L := by field_ring
  rw [e1, e2]
  exact add_lt_add_left (V * S * S) h

/-! ## Uncompetitive substrate inhibition (tyrosine hydroxylase)

Textbook form `v(S) = V·S / (K + S·(1 + S/Ki))`.  Cleared of the nested
division this is `v(S) = V·Ki·S / (K·Ki + Ki·S + S²)`, which is the definition
used here. -/

def siVel (V K Ki S : α) : α := V * Ki * S / (K * Ki + Ki * S + S * S)

theorem siVel_den_pos {K Ki S : α} (hK : 0 < K) (hKi : 0 < Ki) (hS : 0 < S) :
    (0:α) < K * Ki + Ki * S + S * S :=
  add_pos (add_pos (mul_pos hK hKi) (mul_pos hKi hS)) (mul_pos hS hS)

theorem siVel_pos {V K Ki S : α} (hV : 0 < V) (hK : 0 < K) (hKi : 0 < Ki)
    (hS : 0 < S) : 0 < siVel V K Ki S :=
  div_pos (mul_pos (mul_pos hV hKi) hS) (siVel_den_pos hK hKi hS)

/-- The definition agrees with the textbook nested form. -/
theorem siVel_eq_textbook {V K Ki S : α} (hKi : 0 < Ki) (hK : 0 < K) (hS : 0 < S) :
    siVel V K Ki S = V * S / (K + S * (one + S / Ki)) := by
  have hd1 : (0:α) < K * Ki + Ki * S + S * S := siVel_den_pos hK hKi hS
  have hd2 : (0:α) < K + S * (one + S / Ki) := by
    have h1 : (0:α) < S / Ki := div_pos hS hKi
    have h2 : (0:α) < one + S / Ki := by
      have := add_lt_add zero_lt_one h1; rwa [add_zero] at this
    exact add_pos hK (mul_pos hS h2)
  unfold siVel
  rw [div_eq_div_iff hd1 hd2]
  -- V*Ki*S * (K + S*(1 + S/Ki)) = V*S * (K*Ki + Ki*S + S*S)
  have hsk : S / Ki * Ki = S := div_mul_cancel hKi
  have e : V * Ki * S * (K + S * (one + S / Ki))
      = V * S * (K * Ki) + V * S * (Ki * S) + V * S * ((S / Ki * Ki) * S) := by
    field_ring
  rw [e, hsk]
  field_ring

/-- **The symmetry of the tyrosine-hydroxylase velocity curve.**
Two substrate concentrations give *exactly* the same velocity precisely when
their product is `Km · Ki`.  (Here: the "if" direction; `S` and `T` positive.)

Consequence: the curve peaks at the geometric mean `√(Km·Ki)` and is
non-monotone, so a tyrosine concentration above the geometric mean is
indistinguishable, in velocity, from one below it. -/
theorem siVel_eq_of_mul_eq {V K Ki S T : α} (hK : 0 < K) (hKi : 0 < Ki)
    (hS : 0 < S) (hT : 0 < T) (h : T * S = K * Ki) :
    siVel V K Ki S = siVel V K Ki T := by
  have hd1 : (0:α) < K * Ki + Ki * S + S * S := siVel_den_pos hK hKi hS
  have hd2 : (0:α) < K * Ki + Ki * T + T * T := siVel_den_pos hK hKi hT
  unfold siVel
  rw [div_eq_div_iff hd1 hd2, ← h]
  -- with K*Ki replaced by T*S both sides become V*Ki*S*T*(S+Ki+T)
  field_ring

/-- The reflection partner of `S`. -/
theorem siVel_reflect {V K Ki S : α} (hK : 0 < K) (hKi : 0 < Ki) (hS : 0 < S) :
    siVel V K Ki S = siVel V K Ki (K * Ki / S) := by
  refine siVel_eq_of_mul_eq hK hKi hS (div_pos (mul_pos hK hKi) hS) ?_
  exact div_mul_cancel hS

/-- **Non-monotonicity**, as a corollary: whenever `S ≠ √(Km·Ki)` there is a
different concentration with the same velocity, so `siVel` is not injective
and therefore not strictly monotone on the positives. -/
theorem siVel_not_injective {V K Ki S : α} (hK : 0 < K) (hKi : 0 < Ki)
    (hS : 0 < S) (hne : S ≠ K * Ki / S) :
    ∃ T, 0 < T ∧ T ≠ S ∧ siVel V K Ki S = siVel V K Ki T :=
  ⟨K * Ki / S, div_pos (mul_pos hK hKi) hS, fun he => hne he.symm,
    siVel_reflect hK hKi hS⟩

/-! ## Hill functions (D2 autoreceptor feedback) -/

/-- `hillInhib K n S = Kⁿ/(Kⁿ+Sⁿ)` — the fraction of activity *remaining*. -/
def hillInhib (K S : α) (n : Nat) : α := npow K n / (npow K n + npow S n)

theorem hillInhib_pos {K S : α} (hK : 0 < K) (hS : 0 < S) (n : Nat) :
    0 < hillInhib K S n :=
  div_pos (npow_pos hK n) (add_pos (npow_pos hK n) (npow_pos hS n))

/-- **Bounded by one.** The feedback factor can only ever reduce activity. -/
theorem hillInhib_lt_one {K S : α} (hK : 0 < K) (hS : 0 < S) (n : Nat) (hn : 0 < n) :
    hillInhib K S n < one := by
  have hKn : (0:α) < npow K n := npow_pos hK n
  have hSn : (0:α) < npow S n := npow_pos hS n
  have hden : (0:α) < npow K n + npow S n := add_pos hKn hSn
  unfold hillInhib
  rw [div_lt_iff hden, one_mul]
  have := add_lt_add_left (npow K n) hSn
  rwa [add_zero] at this

/-- **Monotone decreasing in the signal.** More extracellular dopamine, less
tyrosine-hydroxylase activity and less release. -/
theorem hillInhib_strict_anti {K a b : α} (hK : 0 < K) (ha : 0 < a) (hab : a < b)
    (n : Nat) (hn : 0 < n) : hillInhib K b n < hillInhib K a n := by
  have hKn : (0:α) < npow K n := npow_pos hK n
  have han : (0:α) < npow a n := npow_pos ha n
  have hbn : (0:α) < npow b n := npow_pos hb_pos n
  have hpow : npow a n < npow b n := npow_lt_npow ha hab n hn
  have hda : (0:α) < npow K n + npow a n := add_pos hKn han
  have hdb : (0:α) < npow K n + npow b n := add_pos hKn hbn
  unfold hillInhib
  rw [div_lt_div_iff hdb hda]
  have h : npow K n * npow a n < npow K n * npow b n :=
    mul_lt_mul_of_pos_left hpow hKn
  have e1 : npow K n * (npow K n + npow a n)
      = npow K n * npow K n + npow K n * npow a n := by field_ring
  have e2 : npow K n * (npow K n + npow b n)
      = npow K n * npow K n + npow K n * npow b n := by field_ring
  rw [e1, e2]
  exact add_lt_add_left (npow K n * npow K n) h
where hb_pos : (0:α) < b := lt_trans ha hab

/-- `hillInhib` is positive at `S = 0` too (it equals 1 there), which the
strict version cannot say. -/
theorem hillInhib_pos' {K S : α} (hK : 0 < K) (hS : 0 ≤ S) (n : Nat) :
    0 < hillInhib K S n :=
  div_pos (npow_pos hK n) (pos_add_of_nonneg (npow_pos hK n) (npow_nonneg hS n))

theorem siVel_den_pos' {K Ki S : α} (hK : 0 < K) (hKi : 0 < Ki) (hS : 0 ≤ S) :
    (0:α) < K * Ki + Ki * S + S * S :=
  pos_add_of_nonneg
    (pos_add_of_nonneg (mul_pos hK hKi) (mul_nonneg (le_of_lt hKi) hS))
    (mul_nonneg hS hS)

end Dopa

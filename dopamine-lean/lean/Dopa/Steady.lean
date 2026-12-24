/-
  Dopa.Steady — steady states of the two reduced loops the simulator exposes,
  and the D2 autoreceptor contraction bound.

  Both reductions are one-dimensional:

    cleft:      d(eda)/dt = R - Vmax·eda/(Km + eda)
    synthesis:  d(x)/dt   = k - Vmax·x/(Km + x)

  which is the same equation twice, so one set of theorems covers both.
-/
import Dopa.Kinetics

namespace Dopa

universe u
variable {α : Type u} [LOField α]

open LOField

local notation:max a "⁻¹" => LOField.inv a

local macro "field_ring" : tactic =>
  `(tactic| simp only [left_distrib, right_distrib, mul_one, one_mul,
      mul_zero, zero_mul, add_zero, zero_add, mul_assoc, mul_comm,
      mul_left_comm, add_assoc, add_comm, add_left_comm])

/-! ## The balance equation `mm V K x = k` -/

private theorem gap_key (x V k : α) : x * (V - k) + k * x = V * x := by
  rw [sub_eq, left_distrib, mul_neg, mul_comm x k, add_assoc, neg_add, add_zero]
  exact mul_comm x V

/-- Clearing the denominator in `V·x/(K+x) = k`. -/
theorem mm_eq_iff {V K k x : α} (hK : 0 < K) (hx : 0 ≤ x) :
    mm V K x = k ↔ x * (V - k) = k * K := by
  have hden : (0:α) < K + x := pos_add_of_nonneg hK hx
  unfold mm
  rw [div_eq_iff hden]
  constructor
  · intro h
    have h2 : x * (V - k) + k * x = k * K + k * x := by
      rw [gap_key, h, left_distrib]
    exact add_right_cancel h2
  · intro h
    rw [← gap_key x V k, h, left_distrib]

/-- The steady state of `dx/dt = k - V·x/(K+x)`: the only non-negative root. -/
def ss (k K V : α) : α := k * K / (V - k)

theorem ss_pos {k K V : α} (hk : 0 < k) (hK : 0 < K) (hkV : k < V) : 0 < ss k K V :=
  div_pos (mul_pos hk hK) (sub_pos.mpr hkV)

theorem ss_nonneg {k K V : α} (hk : 0 ≤ k) (hK : 0 < K) (hkV : k < V) : 0 ≤ ss k K V :=
  div_nonneg (mul_nonneg hk (le_of_lt hK)) (sub_pos.mpr hkV)

/-- `ss` really is a steady state: the flux balances there. -/
theorem mm_ss {k K V : α} (hk : 0 ≤ k) (hK : 0 < K) (hkV : k < V) :
    mm V K (ss k K V) = k := by
  have hVk : (0:α) < V - k := sub_pos.mpr hkV
  rw [mm_eq_iff hK (ss_nonneg hk hK hkV)]
  unfold ss
  exact div_mul_cancel hVk

/-- …and it is the only one. -/
theorem mm_ss_unique {k K V x : α} (hK : 0 < K) (hx : 0 ≤ x) (hkV : k < V)
    (h : mm V K x = k) : x = ss k K V := by
  have hVk : (0:α) < V - k := sub_pos.mpr hkV
  have h1 := (mm_eq_iff hK hx).mp h
  unfold ss
  rw [eq_comm, div_eq_iff hVk]
  exact h1.symm

/-- **No steady state once demand exceeds capacity.**  If the clearance `Vmax`
is at or below the input rate `k`, the balance can never be met at any
non-negative concentration: the compartment rises without bound. -/
theorem no_ss_of_saturated {k K V x : α} (hV : 0 < V) (hK : 0 < K) (hx : 0 ≤ x)
    (h : V ≤ k) : mm V K x < k :=
  lt_of_lt_of_le (mm_lt_vmax hV hK hx) h

/-- **The steady state falls as clearance capacity rises.**  Raising DAT `Vmax`
strictly lowers the steady-state cleft concentration; blocking DAT (lowering
`Vmax`) strictly raises it.  Both `Vmax` values must exceed the release rate,
or there is no steady state to compare (`no_ss_of_saturated`). -/
theorem ss_strict_anti_vmax {k K V W : α} (hk : 0 < k) (hK : 0 < K)
    (hkV : k < V) (hVW : V < W) : ss k K W < ss k K V := by
  have hVk : (0:α) < V - k := sub_pos.mpr hkV
  have hWk : (0:α) < W - k := sub_pos.mpr (lt_trans hkV hVW)
  have hlt : V - k < W - k := by
    rw [sub_eq, sub_eq]; exact add_lt_add_right (-k) hVW
  unfold ss
  rw [div_lt_div_iff hWk hVk]
  exact mul_lt_mul_of_pos_left hlt (mul_pos hk hK)

/-! ## The D2 autoreceptor map

`fb c K e` is the release rate the autoreceptor allows at cleft concentration
`e`, divided by the clearance rate constant: the right-hand side of the
fixed-point equation `e = fb c K e` whose solution is the self-consistent
cleft concentration under feedback.  `c` collects release strength and `K` is
the autoreceptor EC50. -/

def fb (c K e : α) : α := c * K / (K + e)

theorem fb_pos {c K e : α} (hc : 0 < c) (hK : 0 < K) (he : 0 ≤ e) : 0 < fb c K e :=
  div_pos (mul_pos hc hK) (pos_add_of_nonneg hK he)

/-- Feedback is inhibitory: more cleft dopamine, less allowed release. -/
theorem fb_strict_anti {c K a b : α} (hc : 0 < c) (hK : 0 < K) (ha : 0 ≤ a)
    (hab : a < b) : fb c K b < fb c K a := by
  have hA : (0:α) < K + a := pos_add_of_nonneg hK ha
  have hB : (0:α) < K + b := pos_add_of_nonneg hK (le_of_lt (lt_of_le_of_lt ha hab))
  unfold fb
  rw [div_lt_div_iff hB hA]
  exact mul_lt_mul_of_pos_left (add_lt_add_left K hab) (mul_pos hc hK)

/-- **The feedback fixed point is unique**, for every positive `c` and `K`.
This needs no contraction hypothesis: a strictly decreasing map can cross the
diagonal at most once.  (Existence is a separate matter and is NOT proved
here; it needs completeness of the ordered field, which this development does
not assume.) -/
theorem fb_fixed_unique {c K a b : α} (hc : 0 < c) (hK : 0 < K)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hfa : fb c K a = a) (hfb : fb c K b = b) : a = b := by
  rcases lt_trichotomy a b with h | h | h
  · exfalso
    have : fb c K b < fb c K a := fb_strict_anti hc hK ha h
    rw [hfa, hfb] at this
    exact lt_irrefl a (lt_trans h this)
  · exact h
  · exfalso
    have : fb c K a < fb c K b := fb_strict_anti hc hK hb h
    rw [hfa, hfb] at this
    exact lt_irrefl b (lt_trans h this)

/-- **The exact gap.**  With denominators cleared, the drop in allowed release
between `a` and `a + d` is exactly `c·K·d`.  Written additively so that no
cancellation of signed terms is needed. -/
theorem fb_gap {c K a d : α} (hK : 0 < K) (ha : 0 ≤ a) (hd : 0 ≤ d) :
    fb c K a * ((K + a) * (K + a + d))
      = fb c K (a + d) * ((K + a) * (K + a + d)) + c * K * d := by
  have hA : (0:α) < K + a := pos_add_of_nonneg hK ha
  have hB : (0:α) < K + (a + d) := pos_add_of_nonneg hK (add_nonneg ha hd)
  have hBassoc : K + a + d = K + (a + d) := add_assoc K a d
  have e1 : fb c K a * ((K + a) * (K + (a + d))) = c * K * (K + (a + d)) := by
    unfold fb; rw [div_mul_den hA]
  have e2 : fb c K (a + d) * ((K + a) * (K + (a + d))) = c * K * (K + a) := by
    unfold fb; rw [mul_comm (K + a) (K + (a + d)), div_mul_den hB]
  rw [hBassoc, e1, e2]
  -- goal: c * K * (K + (a + d)) = c * K * (K + a) + c * K * d
  field_ring

/-- **The contraction bound.**  The gap `c·K·d/((K+a)(K+a+d))` — which `fb_gap`
shows is exactly the drop in allowed release over a step of size `d` — is at
most `(c/K)·d`.  So `fb` is Lipschitz with constant `c/K` on the non-negative
half-line, and is a contraction whenever `c < K`. -/
theorem fb_lipschitz {c K a d : α} (hc : 0 ≤ c) (hK : 0 < K) (ha : 0 ≤ a)
    (hd : 0 ≤ d) :
    c * K * d / ((K + a) * (K + a + d)) ≤ c / K * d := by
  have hA : (0:α) < K + a := pos_add_of_nonneg hK ha
  have hB : (0:α) < K + a + d := pos_add_of_nonneg hA hd
  have hAB : (0:α) < (K + a) * (K + a + d) := mul_pos hA hB
  have hKA : K ≤ K + a := le_add_of_nonneg ha
  have hKB : K ≤ K + a + d := le_trans hKA (le_add_of_nonneg hd)
  have hsq : K * K ≤ (K + a) * (K + a + d) :=
    le_trans (mul_le_mul_of_nonneg_right hKA (le_of_lt hK))
      (mul_le_mul_of_nonneg_left hKB (le_of_lt hA))
  rw [div_mul_eq, div_le_div_iff hAB hK]
  -- goal: c * K * d * K ≤ c * d * ((K + a) * (K + a + d))
  have hcd : (0:α) ≤ c * d := mul_nonneg hc hd
  have step : c * d * (K * K) ≤ c * d * ((K + a) * (K + a + d)) :=
    mul_le_mul_of_nonneg_left hsq hcd
  have lhs : c * K * d * K = c * d * (K * K) := by field_ring
  rw [lhs]
  exact step

end Dopa

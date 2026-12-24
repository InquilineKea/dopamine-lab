/-
  Dopa.Integrator — the update the simulator actually performs, and what can be
  proved about it.

  Every compartment of the model has the form `dx/dt = inflow - x·rate`.  Holding
  `inflow` and `rate` fixed across a step, that linear equation has an exact
  solution, and the simulator uses it:

      x' = x·decay + (inflow/rate)·(1 - decay),      decay = exp(-rate·dt)

  `decay` is the only place `exp` appears, and the two theorems below need
  nothing about it beyond `0 ≤ decay ≤ 1`, which is all `exp(-rate·dt)` ever
  gives for `rate·dt ≥ 0`.  So they are proved here over the abstract field,
  with `decay` as a parameter.

  They describe one of the two branches of `stepExp` in js/engine.js.  Both
  assume `0 < rate`.  When a rate is zero the running code takes
  `x + inflow·dt` instead, and neither theorem says anything about that branch.
  Nor does Lean rule it out: `mkRates_physical` gives `0 ≤ rate`, not `0 < rate`,
  and the simulator does reach it (BH4 at full TH inhibition; BH4 and L-DOPA at
  full neuron loss).

  This is the one place where the formal layer reaches the integrator rather
  than only the vector field.  The continuous statement — that the flow leaves
  the non-negative orthant invariant — is still NOT proved (see Dopa.Model);
  the discrete statement below is, for a positive rate.
-/
import Dopa.Rates

namespace Dopa

universe u
variable {α : Type u} [LOField α]

open LOField

local notation:max a "⁻¹" => LOField.inv a

/-- One exact step of `dx/dt = inflow - x·rate` over a time in which `inflow`
and `rate` are held constant.  `decay` stands for `exp(-rate·dt)`. -/
def step (inflow rate x decay : α) : α :=
  x * decay + inflow / rate * (one - decay)

/-- **The exponential branch cannot produce a negative concentration.**  This
covers one of the two branches of the running code; a compartment whose rate is
zero is updated by the other one, which is not covered here.  For any step
size, from any non-negative state, with any non-negative inflow and any
positive rate.  The update is a convex combination of `x` and the local
equilibrium `inflow/rate`, both non-negative. -/
theorem step_nonneg {inflow rate x decay : α} (hin : 0 ≤ inflow) (hr : 0 < rate)
    (hx : 0 ≤ x) (h0 : 0 ≤ decay) (h1 : decay ≤ one) :
    0 ≤ step inflow rate x decay :=
  add_nonneg (mul_nonneg hx h0)
    (mul_nonneg (div_nonneg hin hr) (sub_nonneg.mpr h1))

private theorem add_sub_cancel' (a b : α) : a + (b - a) = b := by
  rw [sub_eq, add_comm b (-a), ← add_assoc, add_neg, zero_add]

/-- **The exponential branch does not drift off a steady state.**  If the
compartment is already balanced, the step returns it unchanged — exactly, at any
step size, and with no dependence on `decay`.  This is not special to the
exponential form: an Euler or Runge-Kutta step also leaves a balanced compartment
alone, because its derivative there is zero.  As with `step_nonneg`, the
zero-rate branch of the running code is not covered. -/
theorem step_fixed {inflow rate x decay : α} (hr : 0 < rate)
    (h : x * rate = inflow) : step inflow rate x decay = x := by
  have hq : inflow / rate = x := (div_eq_iff hr).mpr h.symm
  unfold step
  rw [hq, ← left_distrib, add_sub_cancel', mul_one]

/-! ## Two facts about the model that follow from the rate laws -/

private theorem sub_add_sub_self (a b : α) : (a - b) + (b - a) = 0 := by
  rw [sub_eq, sub_eq, add_assoc, ← add_assoc (-b), neg_add, zero_add, add_neg]

/-- **Total pterin is conserved by the vector field.**  Tyrosine hydroxylase
turns BH4 into BH2 and dihydropteridine reductase turns it back; nothing else
touches either, so the two derivatives sum to zero.  This is about the
derivatives, not about `step`: the integrator updates the two compartments
separately and does not preserve their sum exactly.  It follows from
`th_stoichiometry`: the model's two expressions for the TH flux, one as a drain
on BH4 and one as a source of L-DOPA, are the same number. -/
theorem pterin_conservation {p : Params α} {s : State α} (hp : p.Physical)
    (hs : s.Nonneg) :
    Model.dBh4 (mkRates p s) s + Model.dBh2 (mkRates p s) s = 0 := by
  unfold Model.dBh4 Model.dBh2
  rw [th_stoichiometry hp hs]
  exact sub_add_sub_self _ _

end Dopa

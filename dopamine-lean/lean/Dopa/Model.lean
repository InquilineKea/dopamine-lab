/-
  Dopa.Model — the vector field of the dopamine-terminal model, and the two
  structural properties the simulator depends on:

    * quasipositivity  (every efflux vanishes with its own compartment),
    * flux balance     (every internal flux is a source exactly once and a
                        sink exactly once).

  The model extends Best, Nijhout & Reed 2009 (Theor Biol Med Model 6:21) with
  an explicit DOPAL/DOPAC and 3-MT/HVA catabolic branch, amphetamine-driven
  reverse transport, and D2 feedback onto release as well as onto TH.

  Rates here are written in "per-concentration" form: a flux out of compartment
  x is `x * r` with `r ≥ 0`.  This is not a loss of generality for any of the
  rate laws used (Michaelis-Menten, Hill, mass action) because each of them
  already carries its own substrate as a factor; `mm_as_drain` below is the
  lemma that makes that explicit.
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

/-! ## Effluxes vanish with their compartment -/

/-- A Michaelis-Menten efflux is its own substrate times a non-negative rate.
This is what lets every efflux in the model be written as `x * r`. -/
theorem mm_as_drain {V K S : α} (hK : 0 < K) (hS : 0 ≤ S) :
    mm V K S = S * (V / (K + S)) := by
  have hden : (0:α) < K + S := by
    have h := add_le_add (le_refl K) hS; rw [add_zero] at h
    exact lt_of_lt_of_le hK h
  unfold mm
  rw [div_eq, div_eq]
  field_ring

theorem mm_rate_nonneg {V K S : α} (hV : 0 ≤ V) (hK : 0 < K) (hS : 0 ≤ S) :
    0 ≤ V / (K + S) := by
  have hden : (0:α) < K + S := by
    have h := add_le_add (le_refl K) hS; rw [add_zero] at h
    exact lt_of_lt_of_le hK h
  exact div_nonneg hV hden

/-- **Quasipositivity, the general step.**  If a compartment's derivative is
`inflow - x * rate` with `inflow ≥ 0` and `rate ≥ 0`, then on the face `x = 0`
the derivative is `≥ 0`, so the flow cannot push `x` below zero.

This is the hypothesis of the standard positive-invariance theorem for ODEs
(a locally Lipschitz field that is quasipositive leaves the non-negative
orthant invariant).  The invariance theorem itself is NOT proved here: it needs
ODE theory, which core Lean does not have.  What is proved is its hypothesis,
compartment by compartment. -/
theorem quasipos {inflow x rate : α} (hin : 0 ≤ inflow) (hr : 0 ≤ rate)
    (hx : x = 0) : 0 ≤ inflow - x * rate := by
  rw [hx, zero_mul, sub_eq, neg_zero, add_zero]
  exact hin

/-! ## The state and the fluxes -/

/-- The twelve compartments, in µM. -/
structure State (α : Type u) where
  tyr     : α   -- cytosolic tyrosine
  tyrpool : α   -- tyrosine committed to everything other than dopamine
  bh4     : α   -- tetrahydrobiopterin
  bh2     : α   -- dihydrobiopterin
  ldopa   : α   -- L-DOPA
  cda     : α   -- cytosolic dopamine
  vda     : α   -- vesicular dopamine
  eda     : α   -- extracellular (cleft) dopamine
  dopal   : α   -- DOPAL
  dopac   : α   -- DOPAC
  mt3     : α   -- 3-methoxytyramine
  hva     : α   -- homovanillic acid

/-- Per-concentration rates and zeroth-order inputs, all `≥ 0` on the physical
parameter set.  `rTH` and `rAADC` etc. are whatever the rate laws evaluate to
at the current state; the identities below hold for *any* values of them, which
is why they are structural rather than parameter-dependent. -/
structure Rates (α : Type u) where
  vTyrIn  : α   -- blood → cytosolic tyrosine (zeroth order in tyr)
  k1      : α   -- tyr → tyrpool
  km1     : α   -- tyrpool → tyr  (per µM of tyrpool)
  rTH     : α   -- tyr → L-DOPA, per µM tyr (carries bh4, cda, D2 factors)
  kTyrCat : α   -- tyr → out (other catabolism)
  rDRR    : α   -- bh2 → bh4, per µM bh2
  rAADC   : α   -- L-DOPA → cytosolic DA, per µM L-DOPA
  rMAT    : α   -- cda → vda (VMAT2), per µM cda
  kout    : α   -- vda → cda leak, per µM vda
  rMAO    : α   -- cda → DOPAL, per µM cda
  rRev    : α   -- cda → eda, amphetamine reverse transport, per µM cda
  rel     : α   -- vda → eda, exocytosis + vesicular leak, per µM vda
  rDAT    : α   -- eda → cda, per µM eda
  krem    : α   -- eda → out (glia, blood, diffusion), per µM eda
  rCOMT   : α   -- eda → 3-MT, per µM eda
  rALDH   : α   -- DOPAL → DOPAC, per µM DOPAL
  rCOMTd  : α   -- DOPAC → HVA, per µM DOPAC
  kdoOut  : α   -- DOPAC → out
  rMAOm   : α   -- 3-MT → HVA, per µM 3-MT
  kmtOut  : α   -- 3-MT → out
  khva    : α   -- HVA → out
  rBh4    : α   -- BH4 → BH2, per µM BH4 (the TH flux seen from the pterin side)
  vLdopa  : α   -- an oral L-DOPA load, straight into the L-DOPA compartment
  kPoolOut : α  -- tyrosine pool → protein synthesis and other sinks

namespace Rates

/-- Every rate non-negative: the physical region of parameter space. -/
structure Physical (p : Rates α) : Prop where
  vTyrIn  : 0 ≤ p.vTyrIn
  k1      : 0 ≤ p.k1
  km1     : 0 ≤ p.km1
  rTH     : 0 ≤ p.rTH
  kTyrCat : 0 ≤ p.kTyrCat
  rDRR    : 0 ≤ p.rDRR
  rAADC   : 0 ≤ p.rAADC
  rMAT    : 0 ≤ p.rMAT
  kout    : 0 ≤ p.kout
  rMAO    : 0 ≤ p.rMAO
  rRev    : 0 ≤ p.rRev
  rel     : 0 ≤ p.rel
  rDAT    : 0 ≤ p.rDAT
  krem    : 0 ≤ p.krem
  rCOMT   : 0 ≤ p.rCOMT
  rALDH   : 0 ≤ p.rALDH
  rCOMTd  : 0 ≤ p.rCOMTd
  kdoOut  : 0 ≤ p.kdoOut
  rMAOm   : 0 ≤ p.rMAOm
  kmtOut  : 0 ≤ p.kmtOut
  khva    : 0 ≤ p.khva
  rBh4    : 0 ≤ p.rBh4
  vLdopa  : 0 ≤ p.vLdopa
  kPoolOut : 0 ≤ p.kPoolOut

end Rates

/-- Every compartment non-negative. -/
structure State.Nonneg (s : State α) : Prop where
  tyr : 0 ≤ s.tyr
  tyrpool : 0 ≤ s.tyrpool
  bh4 : 0 ≤ s.bh4
  bh2 : 0 ≤ s.bh2
  ldopa : 0 ≤ s.ldopa
  cda : 0 ≤ s.cda
  vda : 0 ≤ s.vda
  eda : 0 ≤ s.eda
  dopal : 0 ≤ s.dopal
  dopac : 0 ≤ s.dopac
  mt3 : 0 ≤ s.mt3
  hva : 0 ≤ s.hva

/-! ## The vector field, compartment by compartment

Each is written `inflow - x * rate`, with the inflow listed first. -/

namespace Model

variable (p : Rates α) (s : State α)

def dTyr     : α := (p.vTyrIn + s.tyrpool * p.km1) - s.tyr * (p.k1 + p.rTH + p.kTyrCat)
def dTyrpool : α := (s.tyr * p.k1) - s.tyrpool * (p.km1 + p.kPoolOut)
def dBh4     : α := (s.bh2 * p.rDRR) - s.bh4 * p.rBh4
def dBh2     : α := (s.tyr * p.rTH) - s.bh2 * p.rDRR
def dLdopa   : α := (s.tyr * p.rTH + p.vLdopa) - s.ldopa * p.rAADC
def dCda     : α := (s.ldopa * p.rAADC + s.eda * p.rDAT + s.vda * p.kout)
                      - s.cda * (p.rMAT + p.rMAO + p.rRev)
def dVda     : α := (s.cda * p.rMAT) - s.vda * (p.kout + p.rel)
def dEda     : α := (s.vda * p.rel + s.cda * p.rRev)
                      - s.eda * (p.rDAT + p.krem + p.rCOMT)
def dDopal   : α := (s.cda * p.rMAO) - s.dopal * p.rALDH
def dDopac   : α := (s.dopal * p.rALDH) - s.dopac * (p.rCOMTd + p.kdoOut)
def dMt3     : α := (s.eda * p.rCOMT) - s.mt3 * (p.rMAOm + p.kmtOut)
def dHva     : α := (s.dopac * p.rCOMTd + s.mt3 * p.rMAOm) - s.hva * p.khva

end Model

open Model

/-! ## Quasipositivity of the dopamine pool -/

theorem dCda_nonneg_on_face {p : Rates α} {s : State α}
    (hp : p.Physical) (hs : s.Nonneg) (h0 : s.cda = 0) : 0 ≤ dCda p s :=
  quasipos
    (add_nonneg (add_nonneg (mul_nonneg hs.ldopa hp.rAADC) (mul_nonneg hs.eda hp.rDAT))
      (mul_nonneg hs.vda hp.kout))
    (add_nonneg (add_nonneg hp.rMAT hp.rMAO) hp.rRev) h0

theorem dVda_nonneg_on_face {p : Rates α} {s : State α}
    (hp : p.Physical) (hs : s.Nonneg) (h0 : s.vda = 0) : 0 ≤ dVda p s :=
  quasipos (mul_nonneg hs.cda hp.rMAT) (add_nonneg hp.kout hp.rel) h0

theorem dEda_nonneg_on_face {p : Rates α} {s : State α}
    (hp : p.Physical) (hs : s.Nonneg) (h0 : s.eda = 0) : 0 ≤ dEda p s :=
  quasipos (add_nonneg (mul_nonneg hs.vda hp.rel) (mul_nonneg hs.cda hp.rRev))
    (add_nonneg (add_nonneg hp.rDAT hp.krem) hp.rCOMT) h0

theorem dDopal_nonneg_on_face {p : Rates α} {s : State α}
    (hp : p.Physical) (hs : s.Nonneg) (h0 : s.dopal = 0) : 0 ≤ dDopal p s :=
  quasipos (mul_nonneg hs.cda hp.rMAO) hp.rALDH h0

theorem dDopac_nonneg_on_face {p : Rates α} {s : State α}
    (hp : p.Physical) (hs : s.Nonneg) (h0 : s.dopac = 0) : 0 ≤ dDopac p s :=
  quasipos (mul_nonneg hs.dopal hp.rALDH) (add_nonneg hp.rCOMTd hp.kdoOut) h0

theorem dMt3_nonneg_on_face {p : Rates α} {s : State α}
    (hp : p.Physical) (hs : s.Nonneg) (h0 : s.mt3 = 0) : 0 ≤ dMt3 p s :=
  quasipos (mul_nonneg hs.eda hp.rCOMT) (add_nonneg hp.rMAOm hp.kmtOut) h0

theorem dHva_nonneg_on_face {p : Rates α} {s : State α}
    (hp : p.Physical) (hs : s.Nonneg) (h0 : s.hva = 0) : 0 ≤ dHva p s :=
  quasipos (add_nonneg (mul_nonneg hs.dopac hp.rCOMTd) (mul_nonneg hs.mt3 hp.rMAOm))
    hp.khva h0

/-! ## Quasipositivity of the synthesis arm -/

theorem dTyr_nonneg_on_face {p : Rates α} {s : State α}
    (hp : p.Physical) (hs : s.Nonneg) (h0 : s.tyr = 0) : 0 ≤ dTyr p s :=
  quasipos (add_nonneg hp.vTyrIn (mul_nonneg hs.tyrpool hp.km1))
    (add_nonneg (add_nonneg hp.k1 hp.rTH) hp.kTyrCat) h0

theorem dTyrpool_nonneg_on_face {p : Rates α} {s : State α}
    (hp : p.Physical) (hs : s.Nonneg) (h0 : s.tyrpool = 0) : 0 ≤ dTyrpool p s :=
  quasipos (mul_nonneg hs.tyr hp.k1) (add_nonneg hp.km1 hp.kPoolOut) h0

theorem dBh2_nonneg_on_face {p : Rates α} {s : State α}
    (hp : p.Physical) (hs : s.Nonneg) (h0 : s.bh2 = 0) : 0 ≤ dBh2 p s :=
  quasipos (mul_nonneg hs.tyr hp.rTH) hp.rDRR h0

theorem dBh4_nonneg_on_face {p : Rates α} {s : State α}
    (hp : p.Physical) (hs : s.Nonneg) (h0 : s.bh4 = 0) : 0 ≤ dBh4 p s :=
  quasipos (mul_nonneg hs.bh2 hp.rDRR) hp.rBh4 h0

theorem dLdopa_nonneg_on_face {p : Rates α} {s : State α}
    (hp : p.Physical) (hs : s.Nonneg) (h0 : s.ldopa = 0) : 0 ≤ dLdopa p s :=
  quasipos (add_nonneg (mul_nonneg hs.tyr hp.rTH) hp.vLdopa) hp.rAADC h0

/-! ## Flux balance

Every internal flux of the dopamine pool is a source in exactly one
compartment and a sink in exactly one other.  Stated additively, so no
cancellation of signed terms is needed: total production equals total
consumption plus export.

NOTE what this does NOT do.  `production` and `consumption` are written out by
hand below and never mention `dCda`, `dVda` or any other derivative, so the
identity reduces to re-grouping the same monomials and holds whatever the
vector field says.  Deleting a term from one of the seven derivatives leaves
this theorem provable and still exactly zero.  The check that does catch such a
deletion is the flux residual the page computes live from `derivs`, not this
theorem.  `pterin_conservation` in Dopa.Integrator is the one conservation law
here that is stated over the derivative functions themselves.  The twelve
`_nonneg_on_face` theorems above mention them too, but only fix a sign.

The pool is {cda, vda, eda, DOPAL, DOPAC, 3-MT, HVA}; it is entered only
through AADC and left only through the four export routes. -/

/-- Sum of the production terms of the seven dopamine-pool compartments. -/
def production (p : Rates α) (s : State α) : α :=
  (s.ldopa * p.rAADC + s.eda * p.rDAT + s.vda * p.kout)
  + (s.cda * p.rMAT)
  + (s.vda * p.rel + s.cda * p.rRev)
  + (s.cda * p.rMAO)
  + (s.dopal * p.rALDH)
  + (s.eda * p.rCOMT)
  + (s.dopac * p.rCOMTd + s.mt3 * p.rMAOm)

/-- Sum of the consumption terms of the same seven compartments. -/
def consumption (p : Rates α) (s : State α) : α :=
  s.cda * (p.rMAT + p.rMAO + p.rRev)
  + s.vda * (p.kout + p.rel)
  + s.eda * (p.rDAT + p.krem + p.rCOMT)
  + s.dopal * p.rALDH
  + s.dopac * (p.rCOMTd + p.kdoOut)
  + s.mt3 * (p.rMAOm + p.kmtOut)
  + s.hva * p.khva

/-- Dopamine entering the pool: the AADC flux. -/
def poolInflux (p : Rates α) (s : State α) : α := s.ldopa * p.rAADC

/-- Dopamine-derived material leaving the pool: uptake by glia and blood and
diffusion out of the cleft, plus export of DOPAC, 3-MT and HVA. -/
def poolEfflux (p : Rates α) (s : State α) : α :=
  s.eda * p.krem + s.dopac * p.kdoOut + s.mt3 * p.kmtOut + s.hva * p.khva

/-- **Flux balance of the dopamine pool.**  Production plus efflux equals
consumption plus influx: every internal flux cancels. -/
theorem pool_flux_balance (p : Rates α) (s : State α) :
    production p s + poolEfflux p s = consumption p s + poolInflux p s := by
  unfold production consumption poolEfflux poolInflux
  field_ring

end Dopa

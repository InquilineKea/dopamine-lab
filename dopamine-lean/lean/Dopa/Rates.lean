/-
  Dopa.Rates — the concrete rate laws, and the theorem that makes the
  invariants of Dopa.Model non-vacuous: on the physical parameter region every
  rate in the model is non-negative.

  Without this file, `Rates.Physical` is an assumption.  With it, `Physical`
  is a consequence of the rate laws actually used, so the quasipositivity
  theorems say something about the model rather than about an arbitrary
  non-negative vector.

  Each law is one of four forms:
    satFrac K S        = S / (K + S)                      saturation fraction
    mmRate  V K S      = V / (K + S)                      Michaelis-Menten, per substrate
    siRate  V K Ki S   = V·Ki / (K·Ki + Ki·S + S²)        with substrate inhibition, per substrate
    hillInhib K S n    = Kⁿ / (Kⁿ + Sⁿ)                   Hill inhibition

  `mmRate` and `siRate` are the Michaelis-Menten and substrate-inhibition
  velocities divided by their own substrate; `mmRate_mul` and `siRate_mul`
  prove that, so writing an efflux as `S * rate` loses nothing.
-/
import Dopa.Model

namespace Dopa

universe u
variable {α : Type u} [LOField α]

open LOField

local notation:max a "⁻¹" => LOField.inv a

local macro "field_ring" : tactic =>
  `(tactic| simp only [left_distrib, right_distrib, mul_one, one_mul,
      mul_zero, zero_mul, add_zero, zero_add, mul_assoc, mul_comm,
      mul_left_comm, add_assoc, add_comm, add_left_comm])

/-! ## The four forms -/

/-- Fraction of an enzyme or transporter saturated by substrate `S`. -/
def satFrac (K S : α) : α := S / (K + S)

/-- Michaelis-Menten velocity divided by its own substrate. -/
def mmRate (V K S : α) : α := V / (K + S)

/-- Substrate-inhibition velocity divided by its own substrate. -/
def siRate (V K Ki S : α) : α := V * Ki / (K * Ki + Ki * S + S * S)

theorem satFrac_nonneg {K S : α} (hK : 0 < K) (hS : 0 ≤ S) : 0 ≤ satFrac K S :=
  div_nonneg hS (pos_add_of_nonneg hK hS)

theorem satFrac_lt_one {K S : α} (hK : 0 < K) (hS : 0 ≤ S) : satFrac K S < one := by
  have hden : (0:α) < K + S := pos_add_of_nonneg hK hS
  unfold satFrac
  rw [div_lt_iff hden, one_mul]
  have h := add_lt_add_right S hK
  rwa [zero_add] at h

theorem mmRate_nonneg {V K S : α} (hV : 0 ≤ V) (hK : 0 < K) (hS : 0 ≤ S) :
    0 ≤ mmRate V K S :=
  div_nonneg hV (pos_add_of_nonneg hK hS)

theorem siRate_nonneg {V K Ki S : α} (hV : 0 ≤ V) (hK : 0 < K) (hKi : 0 < Ki)
    (hS : 0 ≤ S) : 0 ≤ siRate V K Ki S :=
  div_nonneg (mul_nonneg hV (le_of_lt hKi)) (siVel_den_pos' hK hKi hS)

/-- Writing a Michaelis-Menten efflux as `S * rate` is exact. -/
theorem mmRate_mul (V K S : α) : mmRate V K S * S = mm V K S := by
  unfold mmRate mm; rw [div_mul_eq]

/-- Writing a substrate-inhibition efflux as `S * rate` is exact. -/
theorem siRate_mul (V K Ki S : α) : siRate V K Ki S * S = siVel V K Ki S := by
  unfold siRate siVel; rw [div_mul_eq]

/-- A receptor feedback factor: `fmin` at saturating ligand, `fmin + span` at
zero ligand, with Hill coefficient `n`. -/
def d2Factor (fmin span EC e : α) (n : Nat) : α := fmin + span * hillInhib EC e n

theorem d2Factor_nonneg {fmin span EC e : α} (hmin : 0 ≤ fmin) (hspan : 0 ≤ span)
    (hEC : 0 < EC) (he : 0 ≤ e) (n : Nat) : 0 ≤ d2Factor fmin span EC e n :=
  add_nonneg hmin (mul_nonneg hspan (le_of_lt (hillInhib_pos' hEC he n)))

/-! ## Parameters -/

/-- Effective parameters: drug effects are folded into the `vmax` fields
before they reach this record (reserpine lowers `vmaxMAT`, cocaine and
methylphenidate lower `vmaxDAT`, selegiline lowers `vmaxMAOB`, entacapone
lowers `vmaxCOMT`, AMPT lowers `vmaxTH`, neuron loss scales release and
uptake together).  `fire` is the current firing rate. -/
structure Params (α : Type u) where
  kTyr : α
  kiTyrSub : α
  kiCda : α
  kBh4 : α
  kBh2 : α
  kAADC : α
  kMAT : α
  kDAT : α
  kRev : α
  vmaxRev : α
  kMAOA : α
  kMAOB : α
  kALDH : α
  kCOMT : α
  kCOMTd : α
  kMAOm : α
  d2ec : α
  d2relEC : α
  vTyrIn : α
  k1 : α
  km1 : α
  kTyrCat : α
  vmaxTH : α
  vmaxDRR : α
  vmaxAADC : α
  vmaxMAT : α
  kout : α
  vmaxDAT : α
  vmaxMAOA : α
  vmaxMAOB : α
  vmaxALDH : α
  vmaxCOMT : α
  vmaxCOMTd : α
  vmaxMAOm : α
  krem : α
  kdoOut : α
  kmtOut : α
  khva : α
  fire : α
  pRel : α
  amph : α
  amphV : α
  vLdopa : α
  kPoolOut : α
  d2min : α
  d2span : α
  d2relMin : α
  d2relSpan : α

namespace Params

/-- The physical region: Michaelis constants and EC50s strictly positive,
every capacity and rate constant non-negative. -/
structure Physical (p : Params α) : Prop where
  kTyr : 0 < p.kTyr
  kiTyrSub : 0 < p.kiTyrSub
  kiCda : 0 < p.kiCda
  kBh4 : 0 < p.kBh4
  kBh2 : 0 < p.kBh2
  kAADC : 0 < p.kAADC
  kMAT : 0 < p.kMAT
  kDAT : 0 < p.kDAT
  kRev : 0 < p.kRev
  vmaxRev : 0 ≤ p.vmaxRev
  kMAOA : 0 < p.kMAOA
  kMAOB : 0 < p.kMAOB
  kALDH : 0 < p.kALDH
  kCOMT : 0 < p.kCOMT
  kCOMTd : 0 < p.kCOMTd
  kMAOm : 0 < p.kMAOm
  d2ec : 0 < p.d2ec
  d2relEC : 0 < p.d2relEC
  vTyrIn : 0 ≤ p.vTyrIn
  k1 : 0 ≤ p.k1
  km1 : 0 ≤ p.km1
  kTyrCat : 0 ≤ p.kTyrCat
  vmaxTH : 0 ≤ p.vmaxTH
  vmaxDRR : 0 ≤ p.vmaxDRR
  vmaxAADC : 0 ≤ p.vmaxAADC
  vmaxMAT : 0 ≤ p.vmaxMAT
  kout : 0 ≤ p.kout
  vmaxDAT : 0 ≤ p.vmaxDAT
  vmaxMAOA : 0 ≤ p.vmaxMAOA
  vmaxMAOB : 0 ≤ p.vmaxMAOB
  vmaxALDH : 0 ≤ p.vmaxALDH
  vmaxCOMT : 0 ≤ p.vmaxCOMT
  vmaxCOMTd : 0 ≤ p.vmaxCOMTd
  vmaxMAOm : 0 ≤ p.vmaxMAOm
  krem : 0 ≤ p.krem
  kdoOut : 0 ≤ p.kdoOut
  kmtOut : 0 ≤ p.kmtOut
  khva : 0 ≤ p.khva
  fire : 0 ≤ p.fire
  pRel : 0 ≤ p.pRel
  amph : 0 ≤ p.amph
  amphV : 0 ≤ p.amphV
  vLdopa : 0 ≤ p.vLdopa
  kPoolOut : 0 ≤ p.kPoolOut
  d2min : 0 ≤ p.d2min
  d2span : 0 ≤ p.d2span
  d2relMin : 0 ≤ p.d2relMin
  d2relSpan : 0 ≤ p.d2relSpan

end Params

/-! ## Building the rate vector

`thSi` is the tyrosine-hydroxylase rate per µM tyrosine before the BH4 and
autoreceptor factors.  Cytosolic dopamine inhibits TH competitively, as in
Best 2009: it raises the apparent Km rather than scaling Vmax. -/

/-- Apparent Km of tyrosine hydroxylase for tyrosine, raised by cytosolic
dopamine (competitive inhibition). -/
def kTyrApp (p : Params α) (s : State α) : α :=
  p.kTyr * (one + s.cda / p.kiCda)

theorem kTyrApp_pos {p : Params α} {s : State α} (hp : p.Physical) (hs : s.Nonneg) :
    0 < kTyrApp p s :=
  mul_pos hp.kTyr (pos_add_of_nonneg zero_lt_one (div_nonneg hs.cda hp.kiCda))

/-- Autoreceptor factor on synthesis. -/
def d2TH (p : Params α) (s : State α) : α :=
  d2Factor p.d2min p.d2span p.d2ec s.eda 4

/-- Autoreceptor factor on release probability. -/
def d2Rel (p : Params α) (s : State α) : α :=
  d2Factor p.d2relMin p.d2relSpan p.d2relEC s.eda 1

/-- Tyrosine hydroxylase, per µM tyrosine, without the BH4 factor. -/
def thCore (p : Params α) (s : State α) : α :=
  siRate p.vmaxTH (kTyrApp p s) p.kiTyrSub s.tyr * d2TH p s

theorem thCore_nonneg {p : Params α} {s : State α} (hp : p.Physical) (hs : s.Nonneg) :
    0 ≤ thCore p s :=
  mul_nonneg (siRate_nonneg hp.vmaxTH (kTyrApp_pos hp hs) hp.kiTyrSub hs.tyr)
    (d2Factor_nonneg hp.d2min hp.d2span hp.d2ec hs.eda 4)

/-- The full rate vector of the model. -/
def mkRates (p : Params α) (s : State α) : Rates α where
  vTyrIn  := p.vTyrIn
  k1      := p.k1
  km1     := p.km1
  rTH     := thCore p s * satFrac p.kBh4 s.bh4
  kTyrCat := p.kTyrCat
  rDRR    := mmRate p.vmaxDRR p.kBh2 s.bh2
  rAADC   := mmRate p.vmaxAADC p.kAADC s.ldopa
  rMAT    := mmRate p.vmaxMAT p.kMAT s.cda
  kout    := p.kout + p.amphV
  rMAO    := mmRate p.vmaxMAOA p.kMAOA s.cda + mmRate p.vmaxMAOB p.kMAOB s.cda
  rRev    := p.amph * mmRate p.vmaxRev p.kRev s.cda
  rel     := p.fire * p.pRel * d2Rel p s
  rDAT    := mmRate p.vmaxDAT p.kDAT s.eda
  krem    := p.krem
  rCOMT   := mmRate p.vmaxCOMT p.kCOMT s.eda
  rALDH   := mmRate p.vmaxALDH p.kALDH s.dopal
  rCOMTd  := mmRate p.vmaxCOMTd p.kCOMTd s.dopac
  kdoOut  := p.kdoOut
  rMAOm   := mmRate p.vmaxMAOm p.kMAOm s.mt3
  kmtOut  := p.kmtOut
  khva    := p.khva
  rBh4    := s.tyr * thCore p s / (p.kBh4 + s.bh4)
  vLdopa  := p.vLdopa
  kPoolOut := p.kPoolOut

/-- **BH4 is consumed exactly as fast as L-DOPA is made.**  The model carries
two separate expressions for the tyrosine hydroxylase flux, one as a drain on
tyrosine and L-DOPA (`tyr * rTH`) and one as a drain on BH4 (`bh4 * rBh4`);
this says they are the same number, so the stoichiometry is not broken. -/
theorem th_stoichiometry {p : Params α} {s : State α} (hp : p.Physical)
    (hs : s.Nonneg) :
    s.bh4 * (mkRates p s).rBh4 = s.tyr * (mkRates p s).rTH := by
  have hden : (0:α) < p.kBh4 + s.bh4 := pos_add_of_nonneg hp.kBh4 hs.bh4
  show s.bh4 * (s.tyr * thCore p s / (p.kBh4 + s.bh4))
      = s.tyr * (thCore p s * satFrac p.kBh4 s.bh4)
  unfold satFrac
  rw [div_eq, div_eq]
  field_ring

/-- **Every rate law in the model is non-negative on the physical parameter
region.**  This is what the quasipositivity theorems of `Dopa.Model` need. -/
theorem mkRates_physical {p : Params α} {s : State α} (hp : p.Physical)
    (hs : s.Nonneg) : (mkRates p s).Physical where
  vTyrIn := hp.vTyrIn
  k1 := hp.k1
  km1 := hp.km1
  rTH := mul_nonneg (thCore_nonneg hp hs) (satFrac_nonneg hp.kBh4 hs.bh4)
  kTyrCat := hp.kTyrCat
  rDRR := mmRate_nonneg hp.vmaxDRR hp.kBh2 hs.bh2
  rAADC := mmRate_nonneg hp.vmaxAADC hp.kAADC hs.ldopa
  rMAT := mmRate_nonneg hp.vmaxMAT hp.kMAT hs.cda
  kout := add_nonneg hp.kout hp.amphV
  rMAO := add_nonneg (mmRate_nonneg hp.vmaxMAOA hp.kMAOA hs.cda)
      (mmRate_nonneg hp.vmaxMAOB hp.kMAOB hs.cda)
  rRev := mul_nonneg hp.amph (mmRate_nonneg hp.vmaxRev hp.kRev hs.cda)
  rel := mul_nonneg (mul_nonneg hp.fire hp.pRel)
      (d2Factor_nonneg hp.d2relMin hp.d2relSpan hp.d2relEC hs.eda 1)
  rDAT := mmRate_nonneg hp.vmaxDAT hp.kDAT hs.eda
  krem := hp.krem
  rCOMT := mmRate_nonneg hp.vmaxCOMT hp.kCOMT hs.eda
  rALDH := mmRate_nonneg hp.vmaxALDH hp.kALDH hs.dopal
  rCOMTd := mmRate_nonneg hp.vmaxCOMTd hp.kCOMTd hs.dopac
  kdoOut := hp.kdoOut
  rMAOm := mmRate_nonneg hp.vmaxMAOm hp.kMAOm hs.mt3
  kmtOut := hp.kmtOut
  khva := hp.khva
  rBh4 := div_nonneg (mul_nonneg hs.tyr (thCore_nonneg hp hs))
      (pos_add_of_nonneg hp.kBh4 hs.bh4)
  vLdopa := hp.vLdopa
  kPoolOut := hp.kPoolOut

end Dopa

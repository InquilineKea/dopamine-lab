/-
  Dopa.Field — a linearly ordered field, axiomatised from scratch.

  Lean 4 core has no `Real`, and Mathlib is not available in this build
  environment (its binary cache host is unreachable from the sandbox), so the
  whole formal layer is parametric in an abstract linearly ordered field `α`.

  Every axiom below is a standard axiom of a linearly ordered field, so the
  real numbers are a model of them.  NOTE, and this is stated on the page too:
  this development does NOT formally instantiate `α := ℝ`; building ℝ needs
  Mathlib.  What the theorems establish is: the statement holds in every
  linearly ordered field, hence in ℝ.

  Nothing in this file mentions dopamine.
-/

namespace Dopa

universe u

class One (α : Type u) where
  one : α

export One (one)

/-- Axioms of a linearly ordered (commutative) field. `inv 0` is left
unconstrained, as usual. -/
class LOField (α : Type u) extends Add α, Mul α, Neg α, Sub α, Div α,
    LT α, LE α, Zero α, One α where
  -- additive abelian group
  addComm      : ∀ a b : α, a + b = b + a
  addAssoc     : ∀ a b c : α, a + b + c = a + (b + c)
  addZero      : ∀ a : α, a + 0 = a
  addNeg       : ∀ a : α, a + -a = 0
  subEq        : ∀ a b : α, a - b = a + -b
  -- multiplicative commutative monoid and distributivity
  mulComm      : ∀ a b : α, a * b = b * a
  mulAssoc     : ∀ a b c : α, a * b * c = a * (b * c)
  mulOne       : ∀ a : α, a * one = a
  leftDistrib  : ∀ a b c : α, a * (b + c) = a * b + a * c
  -- inverses
  inv          : α → α
  divEq        : ∀ a b : α, a / b = a * inv b
  mulInvCancel : ∀ a : α, a ≠ 0 → a * inv a = one
  -- linear order compatible with the operations
  ltTrans      : ∀ {a b c : α}, a < b → b < c → a < c
  ltIrrefl     : ∀ a : α, ¬ (a < a)
  ltTrichotomy : ∀ a b : α, a < b ∨ a = b ∨ b < a
  addLtAddRight: ∀ {a b : α} (c : α), a < b → a + c < b + c
  mulPos       : ∀ {a b : α}, 0 < a → 0 < b → 0 < a * b
  zeroLtOne    : (0 : α) < one
  leEq         : ∀ a b : α, (a ≤ b) = (a < b ∨ a = b)

variable {α : Type u} [LOField α]

open LOField

local notation:max a "⁻¹" => LOField.inv a

/-! ### Ring facts -/

theorem add_comm (a b : α) : a + b = b + a := LOField.addComm a b
theorem add_assoc (a b c : α) : a + b + c = a + (b + c) := LOField.addAssoc a b c
theorem add_zero (a : α) : a + 0 = a := LOField.addZero a
theorem add_neg (a : α) : a + -a = 0 := LOField.addNeg a
theorem mul_comm (a b : α) : a * b = b * a := LOField.mulComm a b
theorem mul_assoc (a b c : α) : a * b * c = a * (b * c) := LOField.mulAssoc a b c
theorem mul_one (a : α) : a * one = a := LOField.mulOne a
theorem left_distrib (a b c : α) : a * (b + c) = a * b + a * c := LOField.leftDistrib a b c

theorem zero_add (a : α) : (0:α) + a = a := by
  rw [add_comm]; exact add_zero a

theorem neg_add (a : α) : -a + a = (0:α) := by
  rw [add_comm]; exact add_neg a

theorem one_mul (a : α) : one * a = a := by
  rw [mul_comm]; exact mul_one a

theorem right_distrib (a b c : α) : (a + b) * c = a * c + b * c := by
  rw [mul_comm, left_distrib, mul_comm c a, mul_comm c b]

theorem mul_left_comm (a b c : α) : a * (b * c) = b * (a * c) := by
  rw [← mul_assoc, mul_comm a b, mul_assoc]

theorem add_left_comm (a b c : α) : a + (b + c) = b + (a + c) := by
  rw [← add_assoc, add_comm a b, add_assoc]

theorem add_left_cancel {a b c : α} (h : a + b = a + c) : b = c := by
  have h2 : -a + (a + b) = -a + (a + c) := by rw [h]
  rwa [← add_assoc, ← add_assoc, neg_add, zero_add, zero_add] at h2

theorem add_right_cancel {a b c : α} (h : a + c = b + c) : a = b := by
  apply add_left_cancel (a := c)
  rw [add_comm c a, add_comm c b]; exact h

theorem mul_zero (a : α) : a * 0 = (0:α) := by
  have h : a * 0 + a * 0 = a * 0 + 0 := by
    rw [← left_distrib, add_zero, add_zero]
  exact add_left_cancel h

theorem zero_mul (a : α) : (0:α) * a = 0 := by
  rw [mul_comm]; exact mul_zero a

theorem neg_mul (a b : α) : (-a) * b = -(a * b) := by
  have h : a * b + (-a) * b = a * b + -(a * b) := by
    rw [← right_distrib, add_neg, zero_mul, add_neg]
  exact add_left_cancel h

theorem mul_neg (a b : α) : a * (-b) = -(a * b) := by
  rw [mul_comm, neg_mul, mul_comm]

theorem neg_neg (a : α) : -(-a) = a := by
  apply add_left_cancel (a := -a)
  rw [add_neg, neg_add]

theorem sub_eq (a b : α) : a - b = a + -b := LOField.subEq a b

theorem sub_self (a : α) : a - a = (0:α) := by
  rw [sub_eq]; exact add_neg a

theorem neg_zero : -(0:α) = 0 := by
  apply add_left_cancel (a := (0:α)); rw [add_neg, add_zero]

theorem div_eq (a b : α) : a / b = a * b⁻¹ := LOField.divEq a b

theorem mul_inv_cancel {a : α} (h : a ≠ 0) : a * a⁻¹ = (one : α) :=
  LOField.mulInvCancel a h

theorem inv_mul_cancel {a : α} (h : a ≠ 0) : a⁻¹ * a = (one : α) := by
  rw [mul_comm]; exact mul_inv_cancel h

/-! ### Order facts -/

theorem lt_trans {a b c : α} : a < b → b < c → a < c := LOField.ltTrans
theorem lt_irrefl (a : α) : ¬ (a < a) := LOField.ltIrrefl a
theorem lt_trichotomy (a b : α) : a < b ∨ a = b ∨ b < a := LOField.ltTrichotomy a b
theorem add_lt_add_right {a b : α} (c : α) : a < b → a + c < b + c :=
  LOField.addLtAddRight c
theorem mul_pos {a b : α} : 0 < a → 0 < b → 0 < a * b := LOField.mulPos
theorem zero_lt_one : (0:α) < one := LOField.zeroLtOne

theorem le_iff {a b : α} : a ≤ b ↔ (a < b ∨ a = b) := by
  rw [LOField.leEq]

theorem le_of_lt {a b : α} (h : a < b) : a ≤ b := le_iff.mpr (Or.inl h)
theorem le_of_eq {a b : α} (h : a = b) : a ≤ b := le_iff.mpr (Or.inr h)
theorem le_refl (a : α) : a ≤ a := le_of_eq rfl

theorem ne_of_lt {a b : α} (h : a < b) : a ≠ b := by
  intro he; exact lt_irrefl a (he ▸ h)

theorem not_lt_of_lt {a b : α} (h : a < b) : ¬ (b < a) := fun h' => lt_irrefl a (lt_trans h h')

theorem ne_zero_of_pos {a : α} (h : 0 < a) : a ≠ 0 := fun he => lt_irrefl (0:α) (he ▸ h)

theorem add_lt_add_left {a b : α} (c : α) (h : a < b) : c + a < c + b := by
  rw [add_comm c a, add_comm c b]; exact add_lt_add_right c h

theorem add_lt_add {a b c d : α} (h₁ : a < b) (h₂ : c < d) : a + c < b + d :=
  lt_trans (add_lt_add_right c h₁) (add_lt_add_left b h₂)

theorem sub_pos {a b : α} : 0 < b - a ↔ a < b := by
  constructor
  · intro h
    have h2 := add_lt_add_right a h
    rwa [zero_add, sub_eq, add_assoc, neg_add, add_zero] at h2
  · intro h
    have h2 := add_lt_add_right (-a) h
    rwa [add_neg, ← sub_eq] at h2

theorem add_pos {a b : α} (ha : 0 < a) (hb : 0 < b) : 0 < a + b := by
  have h := add_lt_add ha hb; rwa [add_zero] at h

theorem neg_pos {a : α} (h : a < 0) : 0 < -a := by
  have h2 := add_lt_add_right (-a) h
  rwa [add_neg, zero_add] at h2

theorem pos_or_neg_of_ne_zero {a : α} (h : a ≠ 0) : 0 < a ∨ a < 0 := by
  rcases lt_trichotomy 0 a with h1 | h1 | h1
  · exact Or.inl h1
  · exact absurd h1.symm h
  · exact Or.inr h1

theorem mul_lt_mul_of_pos_left {a b c : α} (h : a < b) (hc : 0 < c) : c * a < c * b := by
  have hd : 0 < b - a := sub_pos.mpr h
  have h2 : 0 < c * (b - a) := mul_pos hc hd
  rw [sub_eq, left_distrib, mul_neg, ← sub_eq] at h2
  exact sub_pos.mp h2

theorem mul_lt_mul_of_pos_right {a b c : α} (h : a < b) (hc : 0 < c) : a * c < b * c := by
  rw [mul_comm a c, mul_comm b c]; exact mul_lt_mul_of_pos_left h hc

theorem lt_of_mul_lt_mul_right {a b c : α} (h : a * c < b * c) (hc : 0 < c) : a < b := by
  rcases lt_trichotomy a b with h1 | h1 | h1
  · exact h1
  · exact absurd (h1 ▸ h) (lt_irrefl (b * c))
  · exact absurd (lt_trans h (mul_lt_mul_of_pos_right h1 hc)) (lt_irrefl (a * c))

theorem eq_of_mul_eq_mul_right {a b c : α} (h : a * c = b * c) (hc : 0 < c) : a = b := by
  rcases lt_trichotomy a b with h1 | h1 | h1
  · exfalso
    have h2 : a * c < b * c := mul_lt_mul_of_pos_right h1 hc
    rw [h] at h2; exact lt_irrefl (b * c) h2
  · exact h1
  · exfalso
    have h2 : b * c < a * c := mul_lt_mul_of_pos_right h1 hc
    rw [h] at h2; exact lt_irrefl (b * c) h2

theorem inv_pos {a : α} (h : 0 < a) : 0 < a⁻¹ := by
  have hinv : a * a⁻¹ = (one : α) := mul_inv_cancel (ne_zero_of_pos h)
  rcases lt_trichotomy 0 (a⁻¹) with p | p | p
  · exact p
  · exfalso
    rw [← p, mul_zero] at hinv
    exact ne_of_lt (zero_lt_one (α := α)) hinv
  · exfalso
    have h2 : 0 < a * -(a⁻¹) := mul_pos h (neg_pos p)
    rw [mul_neg, hinv] at h2
    have h3 := add_lt_add_right (one : α) h2
    rw [zero_add, neg_add] at h3
    exact not_lt_of_lt (zero_lt_one (α := α)) h3

theorem div_pos {a b : α} (ha : 0 < a) (hb : 0 < b) : 0 < a / b := by
  rw [div_eq]; exact mul_pos ha (inv_pos hb)

/-- `(a / b) * b = a` when `b > 0`. -/
theorem div_mul_cancel {a b : α} (hb : 0 < b) : a / b * b = a := by
  rw [div_eq, mul_assoc, inv_mul_cancel (ne_zero_of_pos hb), mul_one]

/-- Clearing one denominator: `(a/b) * (b*d) = a*d`. -/
theorem div_mul_den {a b d : α} (hb : 0 < b) : a / b * (b * d) = a * d := by
  rw [← mul_assoc, div_mul_cancel hb]

theorem div_lt_div_of_lt {a b c d : α} (hb : 0 < b) (hd : 0 < d)
    (h : a / b < c / d) : a * d < c * b := by
  have h1 := mul_lt_mul_of_pos_right h (mul_pos hb hd)
  rw [div_mul_den hb, mul_comm b d, div_mul_den hd] at h1
  exact h1

theorem div_eq_div_of_eq {a b c d : α} (hb : 0 < b) (hd : 0 < d)
    (h : a / b = c / d) : a * d = c * b := by
  have h1 : a / b * (b * d) = c / d * (b * d) := by rw [h]
  rw [div_mul_den hb, mul_comm b d, div_mul_den hd] at h1
  exact h1

/-- The fundamental tool: comparing two fractions with positive denominators. -/
theorem div_lt_div_iff {a b c d : α} (hb : 0 < b) (hd : 0 < d) :
    a / b < c / d ↔ a * d < c * b := by
  refine ⟨div_lt_div_of_lt hb hd, fun h => ?_⟩
  rcases lt_trichotomy (a/b) (c/d) with p | p | p
  · exact p
  · exfalso
    have e : a * d = c * b := div_eq_div_of_eq hb hd p
    rw [e] at h; exact lt_irrefl (c*b) h
  · exfalso
    have e : c * b < a * d := div_lt_div_of_lt hd hb p
    exact lt_irrefl (a*d) (lt_trans h e)

theorem div_eq_div_iff {a b c d : α} (hb : 0 < b) (hd : 0 < d) :
    a / b = c / d ↔ a * d = c * b := by
  refine ⟨div_eq_div_of_eq hb hd, fun h => ?_⟩
  rcases lt_trichotomy (a/b) (c/d) with p | p | p
  · exfalso
    have e : a * d < c * b := div_lt_div_of_lt hb hd p
    rw [h] at e; exact lt_irrefl (c*b) e
  · exact p
  · exfalso
    have e : c * b < a * d := div_lt_div_of_lt hd hb p
    rw [h] at e; exact lt_irrefl (c*b) e

/-- `a / b = c` iff `a = c * b`, for `b > 0`. -/
theorem div_eq_iff {a b c : α} (hb : 0 < b) : a / b = c ↔ a = c * b := by
  constructor
  · intro h; rw [← h, div_mul_cancel hb]
  · intro h; rw [h, div_eq, mul_assoc, mul_inv_cancel (ne_zero_of_pos hb), mul_one]

theorem lt_div_iff {a b c : α} (hc : 0 < c) : a < b / c ↔ a * c < b := by
  constructor
  · intro h
    have h2 := mul_lt_mul_of_pos_right h hc
    rwa [div_mul_cancel hc] at h2
  · intro h
    have h2 := mul_lt_mul_of_pos_right h (inv_pos hc)
    rw [mul_assoc, mul_inv_cancel (ne_zero_of_pos hc), mul_one, ← div_eq] at h2
    exact h2

theorem div_lt_iff {a b c : α} (hc : 0 < c) : a / c < b ↔ a < b * c := by
  constructor
  · intro h
    have h2 := mul_lt_mul_of_pos_right h hc
    rwa [div_mul_cancel hc] at h2
  · intro h
    have h2 := mul_lt_mul_of_pos_right h (inv_pos hc)
    rw [mul_assoc, mul_inv_cancel (ne_zero_of_pos hc), mul_one, ← div_eq] at h2
    exact h2

/-! ### `≤` lemmas (only what the model needs) -/

theorem le_trans {a b c : α} (h₁ : a ≤ b) (h₂ : b ≤ c) : a ≤ c := by
  rcases le_iff.mp h₁ with p | p <;> rcases le_iff.mp h₂ with q | q
  · exact le_of_lt (lt_trans p q)
  · exact le_of_lt (q ▸ p)
  · exact le_of_lt (p ▸ q)
  · exact le_of_eq (p.trans q)

theorem add_le_add {a b c d : α} (h₁ : a ≤ b) (h₂ : c ≤ d) : a + c ≤ b + d := by
  rcases le_iff.mp h₁ with p | p <;> rcases le_iff.mp h₂ with q | q
  · exact le_of_lt (add_lt_add p q)
  · exact le_of_lt (q ▸ add_lt_add_right c p)
  · exact le_of_lt (p ▸ add_lt_add_left b q)
  · exact le_of_eq (by rw [p, q])

theorem add_nonneg {a b : α} (ha : 0 ≤ a) (hb : 0 ≤ b) : 0 ≤ a + b := by
  have h := add_le_add ha hb; rwa [add_zero] at h

theorem mul_nonneg {a b : α} (ha : 0 ≤ a) (hb : 0 ≤ b) : 0 ≤ a * b := by
  rcases le_iff.mp ha with p | p
  · rcases le_iff.mp hb with q | q
    · exact le_of_lt (mul_pos p q)
    · exact le_of_eq (by rw [← q, mul_zero])
  · exact le_of_eq (by rw [← p, zero_mul])

theorem div_nonneg {a b : α} (ha : 0 ≤ a) (hb : 0 < b) : 0 ≤ a / b := by
  rw [div_eq]; exact mul_nonneg ha (le_of_lt (inv_pos hb))

theorem lt_of_lt_of_le {a b c : α} (h₁ : a < b) (h₂ : b ≤ c) : a < c := by
  rcases le_iff.mp h₂ with p | p
  · exact lt_trans h₁ p
  · exact p ▸ h₁

theorem lt_of_le_of_lt {a b c : α} (h₁ : a ≤ b) (h₂ : b < c) : a < c := by
  rcases le_iff.mp h₁ with p | p
  · exact lt_trans p h₂
  · exact p ▸ h₂

theorem sub_nonneg {a b : α} : 0 ≤ b - a ↔ a ≤ b := by
  constructor
  · intro h
    rcases le_iff.mp h with p | p
    · exact le_of_lt (sub_pos.mp p)
    · refine le_of_eq ?_
      have h2 : b - a + a = 0 + a := by rw [← p]
      rw [sub_eq, add_assoc, neg_add, add_zero, zero_add] at h2
      exact h2.symm
  · intro h
    rcases le_iff.mp h with p | p
    · exact le_of_lt (sub_pos.mpr p)
    · exact le_of_eq (by rw [p, sub_self])

theorem mul_le_mul_of_nonneg_left {a b c : α} (h : a ≤ b) (hc : 0 ≤ c) : c * a ≤ c * b := by
  have hd : 0 ≤ b - a := sub_nonneg.mpr h
  have h2 : 0 ≤ c * (b - a) := mul_nonneg hc hd
  rw [sub_eq, left_distrib, mul_neg, ← sub_eq] at h2
  exact sub_nonneg.mp h2

theorem le_of_not_lt {a b : α} (h : ¬ (b < a)) : a ≤ b := by
  rcases lt_trichotomy a b with p | p | p
  · exact le_of_lt p
  · exact le_of_eq p
  · exact absurd p h

/-- Natural-number powers, used by the Hill equations. -/
def npow (a : α) : Nat → α
  | 0 => one
  | (n+1) => npow a n * a

theorem npow_pos {a : α} (h : 0 < a) : ∀ n, 0 < npow a n
  | 0 => zero_lt_one
  | (n+1) => mul_pos (npow_pos h n) h

theorem npow_lt_npow {a b : α} (ha : 0 < a) (h : a < b) :
    ∀ n, 0 < n → npow a n < npow b n
  | 1, _ => by
      show npow a 0 * a < npow b 0 * b
      show one * a < one * b
      rw [one_mul, one_mul]; exact h
  | (n+2), _ => by
      have ih : npow a (n+1) < npow b (n+1) := npow_lt_npow ha h (n+1) (Nat.succ_pos n)
      have hb : (0:α) < b := lt_trans ha h
      show npow a (n+1) * a < npow b (n+1) * b
      exact lt_trans
        (mul_lt_mul_of_pos_left h (npow_pos ha (n+1)))
        (mul_lt_mul_of_pos_right ih hb)

/-! ## Additions used by the model layer -/

theorem mul_le_mul_of_nonneg_right {a b c : α} (h : a ≤ b) (hc : 0 ≤ c) : a * c ≤ b * c := by
  rw [mul_comm a c, mul_comm b c]; exact mul_le_mul_of_nonneg_left h hc

theorem div_le_div_iff {a b c d : α} (hb : 0 < b) (hd : 0 < d) :
    a / b ≤ c / d ↔ a * d ≤ c * b := by
  rw [le_iff, le_iff, div_lt_div_iff hb hd, div_eq_div_iff hb hd]

theorem div_mul_eq {a b c : α} : a / b * c = a * c / b := by
  rw [div_eq, div_eq]
  simp only [mul_assoc, mul_comm, mul_left_comm]

theorem mul_sub (a b c : α) : a * (b - c) = a * b - a * c := by
  rw [sub_eq, left_distrib, mul_neg, ← sub_eq]

/-- `K ≤ K + a` for `a ≥ 0`: the shape that keeps turning up in denominators. -/
theorem le_add_of_nonneg {a b : α} (hb : 0 ≤ b) : a ≤ a + b := by
  have h := add_le_add (le_refl a) hb
  rwa [add_zero] at h

theorem pos_add_of_nonneg {a b : α} (ha : 0 < a) (hb : 0 ≤ b) : 0 < a + b :=
  lt_of_lt_of_le ha (le_add_of_nonneg hb)


theorem npow_nonneg {a : α} (h : 0 ≤ a) : ∀ n, 0 ≤ npow a n
  | 0 => le_of_lt zero_lt_one
  | (n+1) => mul_nonneg (npow_nonneg h n) h

end Dopa

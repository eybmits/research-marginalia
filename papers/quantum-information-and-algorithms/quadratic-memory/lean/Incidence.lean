import Std

/-!
# Binary quadratic directional derivatives and the incidence Gram matrix

Booleans represent the field with two elements. An arbitrary coordinate type
can be specialized to `Fin n`. The two endpoints of an edge are `x` and
`x + a`. Repeated edges remain separate positions in the input list.
-/

namespace DDP

variable {ι : Type}

def parity {α : Type} (f : α → Bool) : List α → Bool
  | [] => false
  | h :: t => xor (f h) (parity f t)

private theorem parity_zero {α : Type} (xs : List α) :
    parity (fun _ => false) xs = false := by
  induction xs with
  | nil => rfl
  | cons _ _ ih => simp [parity, ih]

private theorem xor_exchange (a b c d : Bool) :
    xor (xor a b) (xor c d) = xor (xor a c) (xor b d) := by
  cases a <;> cases b <;> cases c <;> cases d <;> rfl

private theorem parity_xor {α : Type} (f g : α → Bool) (xs : List α) :
    xor (parity f xs) (parity g xs) = parity (fun z => xor (f z) (g z)) xs := by
  induction xs with
  | nil => rfl
  | cons head tail ih =>
    simp only [parity, ← ih]
    exact xor_exchange _ _ _ _

structure Edge (ι : Type) where
  x : ι → Bool
  a : ι → Bool

def endpoint (e : Edge ι) (i : ι) : Bool := xor (e.x i) (e.a i)

def pairCoeff (e : Edge ι) (i j : ι) : Bool :=
  xor (e.a i && e.a j) (xor (e.a i && e.x j) (e.x i && e.a j))

private theorem expand_product (x y a b : Bool) :
    xor (x && y) (xor x a && xor y b) =
      xor (a && b) (xor (a && y) (x && b)) := by
  cases x <;> cases y <;> cases a <;> cases b <;> rfl

private theorem cancel_shift (x a : Bool) : xor x (xor x a) = a := by
  cases x <;> cases a <;> rfl

inductive Monomial (ι : Type)
  | linear (i : ι)
  | quadratic (i j : ι)

def evaluate (z : ι → Bool) : Monomial ι → Bool
  | .linear i => z i
  | .quadratic i j => z i && z j

def derivativeCoeff (e : Edge ι) : Monomial ι → Bool
  | .linear i => e.a i
  | .quadratic i j => pairCoeff e i j

/-- Equation (2). The list specifies the terms of a polynomial over F₂.
The evaluation difference is the sum of its selected derivative coefficients. -/
theorem quadratic_derivative (terms : List (Monomial ι)) (e : Edge ι) :
    xor (parity (evaluate e.x) terms) (parity (evaluate (endpoint e)) terms) =
      parity (derivativeCoeff e) terms := by
  rw [parity_xor]
  apply congrArg (fun f => parity f terms)
  funext t
  cases t with
  | linear i => exact cancel_shift _ _
  | quadratic i j => exact expand_product _ _ _ _

/-- `none` indexes the leading one in the augmented endpoint row (1,z). -/
def row (z : ι → Bool) : Option ι → Bool
  | none => true
  | some i => z i

/-- The (s,t) entry of RᵀR over F₂, summing over both endpoint rows per edge. -/
def gram (edges : List (Edge ι)) (s t : Option ι) : Bool :=
  parity (fun e => xor (row e.x s && row e.x t)
                       (row (endpoint e) s && row (endpoint e) t)) edges

private theorem gram_hom (es : List (Edge ι)) : gram es none none = false :=
  parity_zero es

private theorem gram_left (es : List (Edge ι)) (i : ι) :
    gram es none (some i) = parity (fun e => e.a i) es := by
  simp [gram, row, endpoint]

private theorem gram_right (es : List (Edge ι)) (i : ι) :
    gram es (some i) none = parity (fun e => e.a i) es := by
  simp [gram, row, endpoint]

private theorem gram_diag (es : List (Edge ι)) (i : ι) :
    gram es (some i) (some i) = parity (fun e => e.a i) es := by
  simp [gram, row, endpoint]

private theorem gram_pair (es : List (Edge ι)) (i j : ι) :
    gram es (some i) (some j) = parity (fun e => pairCoeff e i j) es := by
  unfold gram
  apply congrArg (fun f => parity f es)
  funext e
  exact expand_product _ _ _ _

/-- Appendix B1. The Gram matrix vanishes exactly when the sums of all
linear and off-diagonal quadratic derivative coefficients vanish.
An ordered pair i ≠ j is used for convenience; the Gram matrix is symmetric. -/
theorem gram_zero_iff_zero_derivative_sum (es : List (Edge ι)) :
    (∀ s t, gram es s t = false) ↔
      (∀ i, parity (fun e => e.a i) es = false) ∧
      (∀ i j, i ≠ j → parity (fun e => pairCoeff e i j) es = false) := by
  constructor
  · intro h
    exact ⟨fun i => (gram_left es i) ▸ h none (some i),
           fun i j _ => (gram_pair es i j) ▸ h (some i) (some j)⟩
  · rintro ⟨linear, quadratic⟩ s t
    cases s with
    | none =>
      cases t with
      | none => exact gram_hom es
      | some j => exact (gram_left es j).trans (linear j)
    | some i =>
      cases t with
      | none => exact (gram_right es i).trans (linear i)
      | some j =>
        by_cases h : i = j
        · subst j
          exact (gram_diag es i).trans (linear i)
        · exact (gram_pair es i j).trans (quadratic i j h)

#print axioms quadratic_derivative
#print axioms gram_zero_iff_zero_derivative_sum

end DDP

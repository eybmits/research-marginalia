module

public import Mathlib.Basic.Real.Basic
public import Mathlib.Algebra.BigOperators.Ring.Finset
public import Mathlib.Algebra.Order.BigOperators.Group.Finset
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.NormNum
public import Mathlib.Tactic.Ring

@[expose] public section

/-!
Scalar and finite-probability parts of the independent stream argument.

The proof below checks the PGM algebra, variance decomposition, the
partition tree's accumulation estimate, the weighted entropy telescoping
argument for reset mixtures, and the loss summation for the phase lower
bound. Quantum data processing, the matrix or geometric hypotheses of
these inequalities, and the existence of the simulation are treated in
the accompanying mathematical argument.
-/

namespace IndependentStream

open Finset

/-- S is the second moment of a real prediction, Q is the cross moment with
the prediction of the pretty-good resample, and V is the mean squared
measurement error on the tensor power. -/
theorem pgm_gap (S Q V : ℝ) (hV : 0 ≤ V) (hCS : S*S ≤ Q*(S+V))
    (hQ : 0 ≤ Q) :
    2*S - 2*Q ≤ 2*V := by
  by_cases h : 0 < S+V
  · have h' : (S-Q-V)*(S+V) ≤ 0 := by nlinarith [sq_nonneg V]
    have h'' : S-Q-V ≤ 0 := nonpos_of_mul_nonpos_left h' h
    linarith
  · linarith

#print axioms pgm_gap

section Probability

variable {Ω : Type*} (sample : Finset Ω) (p : Ω → ℝ)

/-- The weighted mean incurs the least squared error on a cell.
A cell need not have unit probability. -/
theorem centroid (x : Ω → ℝ) (m z : ℝ)
    (hp : ∀ i ∈ sample, 0 ≤ p i)
    (hm : ∑ i ∈ sample, p i * (x i - m) = 0) :
    ∑ i ∈ sample, p i * (x i - m)^2 ≤ ∑ i ∈ sample, p i * (x i - z)^2 := by
  have hn : 0 ≤ ∑ i ∈ sample, p i * (m-z)^2 :=
    sum_nonneg fun i hi => mul_nonneg (hp i hi) (sq_nonneg _)
  have he : ∑ i ∈ sample, p i * (x i - z)^2 =
      (∑ i ∈ sample, p i * (x i - m)^2) +
      (∑ i ∈ sample, p i * (x i - m)) * (2*(m-z)) +
      (∑ i ∈ sample, p i * (m-z)^2) := by
    rw [sum_mul, ← sum_add_distrib, ← sum_add_distrib]
    apply sum_congr rfl
    intro i _
    ring
  rw [he, hm, zero_mul, add_zero]
  exact le_add_of_nonneg_right hn

#print axioms centroid

/-- If every cell has centered error, its inner product with any
function of that cell's label vanishes. -/
theorem centered_cross {L : Type*} [Fintype L] [DecidableEq L]
    (label : Ω → L) (x : Ω → ℝ) (g : L → ℝ)
    (h : ∀ a : L, ∑ i ∈ sample, (if label i = a then p i * x i else 0) = 0) :
    ∑ i ∈ sample, p i * x i * g (label i) = 0 := by
  calc
    _ = ∑ i ∈ sample, ∑ a : L, (if label i = a then p i * x i else 0) * g a := by
      apply sum_congr rfl
      intro i _
      simp [ite_mul]
    _ = ∑ a : L, (∑ i ∈ sample, if label i = a then p i * x i else 0) * g a := by
      rw [sum_comm]
      apply sum_congr rfl
      intro a _
      rw [sum_mul]
    _ = 0 := by simp [h]

#print axioms centered_cross

/-- Each propagated residual is indexed by its creation time. Pairwise
weighted orthogonality turns the final loss into a sum of local losses. -/
theorem orthogonal_residuals (x : ℕ → Ω → ℝ)
    (h : ∀ i j : ℕ, i < j → ∑ s ∈ sample, p s * x i s * x j s = 0)
    (T : ℕ) :
    ∑ s ∈ sample, p s * (∑ i ∈ range T, x i s)^2 =
      ∑ i ∈ range T, ∑ s ∈ sample, p s * (x i s)^2 := by
  induction T with
  | zero => simp
  | succ T ih =>
    have cross : ∑ s ∈ sample, p s * (∑ i ∈ range T, x i s) * x T s = 0 := by
      simp only [mul_sum, sum_mul]
      rw [sum_comm]
      exact sum_eq_zero fun i hi => h i T (mem_range.mp hi)
    simp only [sum_range_succ]
    rw [← ih]
    calc
      _ = (∑ s ∈ sample, p s * (∑ i ∈ range T, x i s)^2) +
          (∑ s ∈ sample, p s * (x T s)^2) +
          2 * (∑ s ∈ sample, p s * (∑ i ∈ range T, x i s) * x T s) := by
        rw [mul_sum, ← sum_add_distrib, ← sum_add_distrib]
        apply sum_congr rfl
        intro s _
        ring
      _ = _ := by rw [cross, mul_zero, add_zero]

#print axioms orthogonal_residuals

end Probability

/-- The expected weight in the continuing part of each tree level
is at most half the preceding one. Overflow at that level costs at most
K times that weight. This gives a bound independent of tree depth. -/
theorem tree_budget (K : ℝ) (hK : 0 ≤ K) (mass overflow : ℕ → ℝ)
    (hroot : mass 0 ≤ 1) (hm : ∀ i, 0 ≤ mass i)
    (hchild : ∀ i, 2 * mass (i+1) ≤ mass i)
    (hcost : ∀ i, overflow i ≤ K * mass i) (depth : ℕ) :
    ∑ i ∈ range depth, overflow i ≤ 2*K := by
  have aux (n : ℕ) : (∑ i ∈ range n, overflow i) + 2*K*mass n ≤ 2*K := by
    induction n with
    | zero =>
      simp only [range_zero, sum_empty, zero_add]
      nlinarith
    | succ n ih =>
      rw [sum_range_succ]
      nlinarith [hcost n, mul_le_mul_of_nonneg_left (hchild n) hK]
  nlinarith [aux depth, mul_nonneg hK (hm depth)]

#print axioms tree_budget


/-- Shell j contributes at most (3/4)^j/8 to the ratio of
expected continuing weight. This follows by using the looser bounds
4*(1/4)^j also at j=0 and 2^(3j/2) ≤ 3^j in the tree proof. -/
theorem shell_mass (p ratio : ℕ → ℝ)
    (hp : ∀ i, 0 ≤ p i)
    (hm : ∀ i, p i ≤ 4 * (1/4:ℝ)^i)
    (hr : ∀ i, ratio i ≤ 3^i/32) (cut : ℕ) :
    ∑ i ∈ range cut, p i * ratio i ≤ 1/2 := by
  have ht (i : ℕ) : p i * ratio i ≤ (3/4:ℝ)^i / 8 := by
    calc
      _ ≤ p i * (3^i/32) := mul_le_mul_of_nonneg_left (hr i) (hp i)
      _ ≤ (4*(1/4:ℝ)^i)*(3^i/32) :=
        mul_le_mul_of_nonneg_right (hm i)
          (div_nonneg (pow_nonneg (by norm_num) _) (by norm_num))
      _ = (3/4:ℝ)^i / 8 := by
        rw [show (3/4:ℝ) = 1/4*3 by ring, mul_pow]
        ring
  have aux (n : ℕ) : (∑ i ∈ range n, p i * ratio i) + (3/4:ℝ)^n / 2 ≤ 1/2 := by
    induction n with
    | zero => simp
    | succ n ih =>
      rw [sum_range_succ, pow_succ]
      linarith [ht n]
  linarith [aux cut, pow_nonneg (show (0:ℝ) ≤ 3/4 by norm_num) cut]

#print axioms shell_mass

/-- Aggregate the regular stopping rule and the extra global net at
overflow. p is the law of terminal cells, gain is the conditional
entropy gain, and over is the indicator of overflow. -/
theorem cell_cost {I : Type*} (cells : Finset I)
    (p gain loss over : I → ℝ) (a2 n H : ℝ)
    (hp : ∀ i ∈ cells, 0 ≤ p i) (h1 : ∑ i ∈ cells, p i = 1)
    (ha : 0 ≤ a2) (hn : 0 ≤ n)
    (ho : ∑ i ∈ cells, p i * over i ≤ 1/H)
    (hc : ∀ i ∈ cells, loss i ≤ a2 * (gain i + n/H) + a2*n * over i) :
    (∑ i ∈ cells, p i * loss i) ≤ a2*(∑ i ∈ cells, p i * gain i) + 2*a2*n/H := by
  have h := mul_le_mul_of_nonneg_left ho (mul_nonneg ha hn)
  calc
    _ ≤ ∑ i ∈ cells,
        (a2 * (p i * gain i) + (a2*n/H)*p i + a2*n * (p i * over i)) := by
      apply sum_le_sum
      intro i hi
      have hh := mul_le_mul_of_nonneg_left (hc i hi) (hp i hi)
      convert hh using 1
      ring
    _ ≤ _ := by
      rw [sum_add_distrib, sum_add_distrib, ← mul_sum, ← mul_sum, ← mul_sum, h1]
      simp only [div_eq_mul_inv] at h ⊢
      linarith

#print axioms cell_cost

section Entropy

/-- For step i+1, the entropy gain G i is bounded by the decrease
of the entropy deficit P plus a supply h i. The weight b (i+1)
is the expected squared oscillation of the pulled-back readout. -/
theorem weighted_entropy (P G h b : ℕ → ℝ) (C : ℝ)
    (hP : ∀ i, P i ≤ C) (hb : ∀ i, 0 ≤ b i)
    (hmono : ∀ i, b i ≤ b (i+1))
    (hstep : ∀ i, G i ≤ P i - P (i+1) + h i)
    (T : ℕ) :
    (∑ i ∈ range T, b (i+1) * G i) + b T * P T ≤
      b T * C + ∑ i ∈ range T, b (i+1) * h i := by
  induction T with
  | zero =>
    simp only [range_zero, sum_empty, zero_add, add_zero]
    exact mul_le_mul_of_nonneg_left (hP 0) (hb 0)
  | succ T ih =>
    rw [sum_range_succ, sum_range_succ]
    have hd := mul_le_mul_of_nonneg_left (hstep T) (hb (T+1))
    have hw := mul_le_mul_of_nonneg_left (hP T) (sub_nonneg.mpr (hmono T))
    linarith

#print axioms weighted_entropy

/-- For a probabilistic whole-register reset with probability r, the
scalar estimate controls the expected entropy supply after integration. -/
theorem reset_square (r : ℝ) (h0 : 0 ≤ r) (h1 : r ≤ 1) :
    (1-r)^2 + r ≤ 1 := by
  nlinarith

#print axioms reset_square

/-- u is the expected reset probability and v the expectation of the
square of the surviving fraction. The earlier weight is at most v times
the later one. -/
theorem reset_loss (early late C u v : ℝ)
    (hC : 0 ≤ C) (hl : 0 ≤ late) (hu : v+u ≤ 1)
    (he : early ≤ v*late) :
    late*(C*u) ≤ C*(late-early) := by
  have h : late*u ≤ late-early := by
    linarith [mul_le_mul_of_nonneg_right hu hl]
  linarith [mul_le_mul_of_nonneg_left h hC]

#print axioms reset_loss

/-- Weighted entropy gained across all compressions is at most twice
the register's entropy capacity for the reset class. -/
theorem reset_budget (P G h b : ℕ → ℝ) (C : ℝ)
    (hC : 0 ≤ C) (hp : ∀ i, 0 ≤ P i) (hP : ∀ i, P i ≤ C)
    (hb : ∀ i, 0 ≤ b i) (hb1 : ∀ i, b i ≤ 1)
    (hmono : ∀ i, b i ≤ b (i+1))
    (hstep : ∀ i, G i ≤ P i - P (i+1) + h i)
    (hs : ∀ i, b (i+1)*h i ≤ C*(b (i+1)-b i))
    (T : ℕ) :
    ∑ i ∈ range T, b (i+1) * G i ≤ 2*C := by
  have aux (n : ℕ) : ∑ i ∈ range n, b (i+1) * h i ≤ C*b n := by
    induction n with
    | zero =>
      simpa only [range_zero, sum_empty] using mul_nonneg hC (hb 0)
    | succ n ih =>
      rw [sum_range_succ]
      linarith [hs n]
  have hw := weighted_entropy P G h b C hP hb hmono hstep T
  have hmul := mul_le_mul_of_nonneg_left (hb1 T) hC
  linarith [aux T, mul_nonneg (hb T) (hp T)]

#print axioms reset_budget

end Entropy

/-- In the phase construction, a loss of at least N y² / 144 per
update and survival of half the original squared norm imply H y² ≤ 72. -/
theorem phase_loss (Q : ℕ → ℝ) (N y : ℝ) (H : ℕ)
    (hN : 0 < N) (hs : Q 0 = N) (he : N/2 ≤ Q H)
    (hl : ∀ i < H, N*y^2/144 ≤ Q i - Q (i+1)) :
    (H : ℝ)*y^2 ≤ 72 := by
  have aux (t : ℕ) (ht : t ≤ H) : (t : ℝ)*(N*y^2/144) ≤ N-Q t := by
    induction t with
    | zero => simp [hs]
    | succ t ih =>
      rw [Nat.cast_succ, add_mul, one_mul]
      linarith [hl t ht, ih (Nat.le_of_succ_le ht)]
  apply le_of_mul_le_mul_left _ hN
  linarith [aux H le_rfl]

#print axioms phase_loss


section Combined

variable {U Ω L : Type*} [Fintype L] [DecidableEq L]

/-- A finite form of the weighted simulation bound. A label includes
the current retained cell and the later inputs. For each output u the
sequences are extended past u by freezing P and b and setting G and h
to zero. The local estimate with coefficients a2 and eta is supplied
by the partition argument. The conclusion combines orthogonality,
the exchange of sums, and the reset entropy budget. -/
theorem weighted_simulation
    (outputs : Finset U) (sample : Finset Ω) (T : ℕ)
    (q : U → ℝ) (p : Ω → ℝ) (x : U → ℕ → Ω → ℝ)
    (lab : U → ℕ → Ω → L) (P G h b : U → ℕ → ℝ)
    (C a2 eta : ℝ)
    (hq : ∀ u ∈ outputs, 0 ≤ q u) (hq1 : ∑ u ∈ outputs, q u = 1)
    (ha : 0 ≤ a2) (hC : 0 ≤ C)
    (hcenter : ∀ u i a, ∑ s ∈ sample,
      (if lab u i s = a then p s * x u i s else 0) = 0)
    (hlater : ∀ u i j, i < j → ∃ g : L → ℝ,
      ∀ s, x u j s = g (lab u i s))
    (hlocal : ∀ i ∈ range T,
      (∑ u ∈ outputs, q u * ∑ s ∈ sample, p s * (x u i s)^2) ≤
        a2 * (∑ u ∈ outputs, q u * (b u (i+1) * G u i)) + eta)
    (hp : ∀ u i, 0 ≤ P u i) (hP : ∀ u i, P u i ≤ C)
    (hb : ∀ u i, 0 ≤ b u i) (hb1 : ∀ u i, b u i ≤ 1)
    (hm : ∀ u i, b u i ≤ b u (i+1))
    (hs : ∀ u i, G u i ≤ P u i - P u (i+1) + h u i)
    (hr : ∀ u i, b u (i+1)*h u i ≤ C*(b u (i+1)-b u i)) :
    (∑ u ∈ outputs, q u * ∑ s ∈ sample, p s * (∑ i ∈ range T, x u i s)^2)
      ≤ a2 * (2*C) + T * eta := by
  have hc (u : U) (i j : ℕ) (hij : i < j) :
      ∑ s ∈ sample, p s * x u i s * x u j s = 0 := by
    obtain ⟨g, hg⟩ := hlater u i j hij
    simp only [hg]
    exact centered_cross sample p (lab u i) (x u i) g (hcenter u i)
  have he (u : U) := orthogonal_residuals sample p (x u) (hc u) T
  have hbudget (u : U) :
      ∑ i ∈ range T, b u (i+1) * G u i ≤ 2*C :=
    reset_budget (P u) (G u) (h u) (b u) C hC (hp u) (hP u) (hb u)
      (hb1 u) (hm u) (hs u) (hr u) T
  have hupper :
      (∑ i ∈ range T, ∑ u ∈ outputs, q u * (b u (i+1)*G u i)) ≤ 2*C := by
    rw [sum_comm]
    calc
      _ = ∑ u ∈ outputs, q u * (∑ i ∈ range T, b u (i+1) * G u i) := by
        simp only [mul_sum]
      _ ≤ ∑ u ∈ outputs, q u * (2*C) := by
        exact sum_le_sum fun u hu => mul_le_mul_of_nonneg_left (hbudget u) (hq u hu)
      _ = 2*C := by rw [← sum_mul, hq1, one_mul]
  calc
    _ = ∑ i ∈ range T, ∑ u ∈ outputs, q u * (∑ s ∈ sample,
        p s * (x u i s)^2) := by
      conv_rhs => rw [sum_comm]
      apply sum_congr rfl
      intro u _
      rw [he u, mul_sum]
    _ ≤ ∑ i ∈ range T, (a2 * (∑ u ∈ outputs, q u * (b u (i+1) * G u i)) + eta) :=
      sum_le_sum hlocal
    _ ≤ _ := by
      rw [sum_add_distrib, ← mul_sum, sum_const, card_range, nsmul_eq_mul]
      exact add_le_add_left (mul_le_mul_of_nonneg_left hupper ha) _

#print axioms weighted_simulation

end Combined

end IndependentStream

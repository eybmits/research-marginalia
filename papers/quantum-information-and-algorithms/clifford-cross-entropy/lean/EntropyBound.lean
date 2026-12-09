import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.MeasureTheory.Integral.Bochner.Basic
import Mathlib.Tactic.Linarith

/-! The relative-entropy lower bound used in the one-block certificate.
All logarithms are natural. The base measure can in particular be Haar probability
on the state space. A posterior is represented by its density with respect to it. -/

namespace CrossEntropyCertificate

open MeasureTheory

private theorem density_score_le (r f L : ℝ) (hr : 0 ≤ r) :
    r * f - r * L ≤ r * Real.log r + Real.exp f / Real.exp L - r := by
  rcases hr.eq_or_lt with h | h
  · subst r
    simp
    positivity
  · have key := mul_le_mul_of_nonneg_left (Real.add_one_le_exp (f - L - Real.log r)) hr
    rw [Real.exp_sub, Real.exp_sub, Real.exp_log h, mul_div_cancel₀ _ h.ne'] at key
    linarith

/-- If the exponential moment of the test function is at most `exp L`, the
posterior expected score minus `L` is bounded above by relative entropy.
The base probability and the posterior have arbitrary measurable sample space.
The integrability assumptions spell out which ordinary real integrals appear. -/
theorem variational_bound {α : Type*} [MeasurableSpace α] (μ : Measure α)
    [IsProbabilityMeasure μ] (r f : α → ℝ) (L : ℝ)
    (hr : ∀ᵐ a ∂μ, 0 ≤ r a) (hr_int : Integrable r μ) (hr_one : ∫ a, r a ∂μ = 1)
    (hscore : Integrable (fun a => r a * f a) μ)
    (hent : Integrable (fun a => r a * Real.log (r a)) μ)
    (hexp : Integrable (fun a => Real.exp (f a)) μ)
    (hmgf : ∫ a, Real.exp (f a) ∂μ ≤ Real.exp L) :
    (∫ a, r a * f a ∂μ) - L ≤ ∫ a, r a * Real.log (r a) ∂μ := by
  have pointwise := hr.mono (fun a h => density_score_le (r a) (f a) L h)
  have hsum : Integrable (fun a => r a * Real.log (r a) + Real.exp (f a) / Real.exp L) μ :=
    hent.add (hexp.div_const _)
  have bound := integral_mono_ae (hscore.sub (hr_int.mul_const L))
    (hsum.sub hr_int) pointwise
  simp only [Pi.sub_apply] at bound
  rw [integral_sub hscore (hr_int.mul_const L), integral_mul_const, hr_one, one_mul,
    integral_sub hsum hr_int,
    integral_add hent (hexp.div_const _), integral_div, hr_one] at bound
  have normalized : (∫ a, Real.exp (f a) ∂μ) / Real.exp L ≤ 1 :=
    (div_le_one (Real.exp_pos L)).2 hmgf
  linarith

/-- The finite-message step for a fixed choice of public coins. A message has
probability `w m`, posterior density `r m`, and its own test function `f m`.
Take `f m` to be the strategy score multiplied by a common trial parameter.
For the conditional densities of a protocol the right side is its mutual
information with the state, in nats. -/
theorem message_bound {α ι : Type*} [MeasurableSpace α] [Fintype ι]
    (μ : Measure α) [IsProbabilityMeasure μ] (w : ι → ℝ)
    (r f : ι → α → ℝ) (L : ℝ)
    (hw : ∀ m, 0 ≤ w m) (hw_one : ∑ m, w m = 1)
    (hr : ∀ m, ∀ᵐ a ∂μ, 0 ≤ r m a) (hr_int : ∀ m, Integrable (r m) μ)
    (hr_one : ∀ m, ∫ a, r m a ∂μ = 1)
    (hscore : ∀ m, Integrable (fun a => r m a * f m a) μ)
    (hent : ∀ m, Integrable (fun a => r m a * Real.log (r m a)) μ)
    (hexp : ∀ m, Integrable (fun a => Real.exp (f m a)) μ)
    (hmgf : ∀ m, ∫ a, Real.exp (f m a) ∂μ ≤ Real.exp L) :
    (∑ m, w m * ∫ a, r m a * f m a ∂μ) - L ≤
      ∑ m, w m * ∫ a, r m a * Real.log (r m a) ∂μ := by
  calc
    _ = ∑ m, w m * ( (∫ a, r m a * f m a ∂μ) - L) := by
      simp only [mul_sub, Finset.sum_sub_distrib, ← Finset.sum_mul, hw_one, one_mul]
    _ ≤ _ := Finset.sum_le_sum fun m _ =>
      mul_le_mul_of_nonneg_left (variational_bound μ (r m) (f m) L (hr m)
        (hr_int m) (hr_one m) (hscore m) (hent m) (hexp m) (hmgf m)) (hw m)

#print axioms variational_bound
#print axioms message_bound

end CrossEntropyCertificate

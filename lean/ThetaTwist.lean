import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-!
The coefficient calculation in PROOF.md, over the reals. The input is the
inclusion-exclusion formula for the cyclic construction. Its geometric
hypotheses and the interpretation of secant membership are external inputs.
-/

namespace ThetaTwist

-- Multiplication by 1 - exp(-x) replaces f(t) by f(t) - f(t - 1).
private def diff (f : ℝ → ℝ) (t : ℝ) : ℝ := f t - f (t - 1)

/-- k! times the x^k coefficient before the partial normalization.
The successive differences account for intersections of 2, 3 and 4 divisors. -/
noncomputable def cyclic (n t : ℝ) (k : ℕ) : ℝ :=
  let f : ℝ → ℝ := fun s => s ^ k
  let g := diff (diff f)
  f t - n * g t + n * diff g t + n * (n - 5) / 2 * diff (diff g) t

/-- The r normalized points subtract r from the fourth moment only. -/
def InSecant (d n r t : ℝ) : Prop :=
  cyclic n t 2 = -d ∧ cyclic n t 3 = -d * t ∧ cyclic n t 4 - r = d ^ 2

theorem expansion (n r t : ℝ) :
    cyclic n t 0 = 1 ∧
    cyclic n t 1 = t ∧
    cyclic n t 2 = t ^ 2 - 2 * n ∧
    cyclic n t 3 = t ^ 3 - 6 * n * t + 12 * n ∧
    cyclic n t 4 - r =
      t ^ 4 - 12 * n * t ^ 2 + 48 * n * t + 12 * n ^ 2 - 110 * n - r := by
  simp only [cyclic, diff]
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;> ring

theorem defect (n t : ℝ) :
    cyclic n t 3 - cyclic n t 1 * cyclic n t 2 = 4 * n * (3 - t) := by
  obtain ⟨_, h1, h2, h3, _⟩ := expansion n 0 t
  rw [h1, h2, h3]
  ring

theorem twist_forced {n t : ℝ} (hn : 0 < n)
    (h : cyclic n t 3 = cyclic n t 1 * cyclic n t 2) : t = 3 := by
  have hz : 4 * n * (3 - t) = 0 := by
    rw [← defect n t, h, sub_self]
  have hne : (4 : ℝ) * n ≠ 0 := mul_ne_zero (by norm_num) (ne_of_gt hn)
  exact (sub_eq_zero.mp ((mul_eq_zero.mp hz).resolve_left hne)).symm

/-- Necessity and sufficiency in the cyclic presentation for positive n.
The real solution in particular gives uniqueness among integral twists. -/
theorem secant_iff (d n r t : ℝ) (hn : 0 < n) :
    InSecant d n r t ↔
      t = 3 ∧ n = (d + 9) / 2 ∧ r = (d + 9) * (2 * d - 1) := by
  constructor
  · rintro ⟨e2, e3, e4⟩
    have ht : t = 3 := by
      apply twist_forced hn
      rw [e3, e2, (expansion n r t).2.1, mul_comm]
    subst t
    obtain ⟨_, _, h2, _, h4⟩ := expansion n r 3
    have hc : n = (d + 9) / 2 := by
      calc
        n = (d + 9) / 2 - (cyclic n 3 2 + d) / 2 := by rw [h2]; ring
        _ = (d + 9) / 2 := by rw [e2]; ring
    refine ⟨rfl, hc, ?_⟩
    calc
      r = (d + 9) * (2 * d - 1) - ((cyclic n 3 4 - r) - d ^ 2) := by
        rw [h4, hc]
        ring
      _ = (d + 9) * (2 * d - 1) := by rw [e4]; ring
  · rintro ⟨ht, hc, hr⟩
    obtain ⟨_, _, h2, h3, h4⟩ := expansion n r t
    unfold InSecant
    rw [h2, h3, h4, ht, hc, hr]
    refine ⟨?_, ?_, ?_⟩ <;> ring

end ThetaTwist

#print axioms ThetaTwist.secant_iff

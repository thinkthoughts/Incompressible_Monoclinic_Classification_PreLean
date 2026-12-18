import Cartesian
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.Deriv.Prod
import Mathlib.Tactic.FinCases

namespace Evans.Cartesian
noncomputable section

abbrev Covector := Point →L[ℝ] ℝ
abbrev Form := Point → Covector

def axis (i : Axis) : Point := Pi.single i 1

/-- Work on a displacement in the same Cartesian coordinates as 002A. -/
def work (F : Field) : Form := fun x =>
  ∑ i : Axis, F x i • (ContinuousLinearMap.proj i : Covector)

@[simp] theorem work_axis (F : Field) (x : Point) (i : Axis) :
    work F x (axis i) = F x i := by
  simp [work, axis, ContinuousLinearMap.sum_apply, Pi.single_apply]

def PressureOn (U : Set Point) (F : Field) (p : Scalar) : Prop :=
  ∀ x ∈ U, HasFDerivAt p (work F x) x

def ClosedOn (U : Set Point) (F : Field) : Prop := ∀ x ∈ U, curl F x = 0

theorem line_velocity (x : Point) (j : Axis) :
    HasDerivAt (line x j) (axis j) (x j) := by
  apply hasDerivAt_pi.mpr
  intro i
  by_cases h : i = j
  · subst i
    simpa [line, axis] using hasDerivAt_id' (x j)
  · simpa [line, axis, Pi.single_apply, h] using hasDerivAt_const (x j) (x i)

theorem partial_of_fderiv {p : Scalar} {x : Point} {L : Covector}
    (h : HasFDerivAt p L x) (j : Axis) : HasPartial j p x (L (axis j)) := by
  have h' : HasFDerivAt p L (line x j (x j)) := by simpa using h
  exact h'.comp_hasDerivAt (x j) (line_velocity x j)

theorem pressure_grad {p : Scalar} {U : Set Point} {F : Field} (h : PressureOn U F p)
    {x : Point} (hx : x ∈ U) : grad p x = F x := by
  funext i
  exact (HasDerivAt.deriv (partial_of_fderiv (h x hx) i)).trans (work_axis F x i)

theorem expand_point (v : Point) : (∑ i : Axis, v i • axis i) = v := by
  funext j
  simp [Finset.sum_apply, axis, Pi.single_apply]

theorem partial_work {F : Field} {x : Point} (h : DifferentiableAt ℝ (work F) x)
    (i j : Axis) :
    partialD i (fun y => F y j) x = fderiv ℝ (work F) x (axis i) (axis j) := by
  have hd := h.hasFDerivAt.clm_apply (hasFDerivAt_const (𝕜 := ℝ) (axis j) x)
  have hh := HasDerivAt.deriv (partial_of_fderiv hd i)
  simpa [partialD, ContinuousLinearMap.flip_apply] using hh

theorem curl_iff_symm {F : Field} {x : Point} (h : DifferentiableAt ℝ (work F) x) :
    curl F x = 0 ↔ ∀ v w, fderiv ℝ (work F) x v w = fderiv ℝ (work F) x w v := by
  let B := fderiv ℝ (work F) x
  have hc (i : Axis) : curl F x i = B (axis (i+1)) (axis (i+2)) -
      B (axis (i+2)) (axis (i+1)) := by
    unfold curl
    rw [partial_work h, partial_work h]
  constructor
  · intro hz
    have pair (i : Axis) : B (axis (i+1)) (axis (i+2)) =
        B (axis (i+2)) (axis (i+1)) := sub_eq_zero.mp ((hc i).symm.trans (congrFun hz i))
    have basis (i j : Axis) : B (axis i) (axis j) = B (axis j) (axis i) := by
      fin_cases i <;> fin_cases j <;>
        first | rfl | exact pair 0 | exact pair 1 | exact pair 2 |
          exact (pair 0).symm | exact (pair 1).symm | exact (pair 2).symm
    intro v w
    change B v w = B w v
    conv_lhs => rw [← expand_point v, ← expand_point w]
    conv_rhs => rw [← expand_point w, ← expand_point v]
    simp only [map_sum, ContinuousLinearMap.sum_apply, map_smul,
      ContinuousLinearMap.smul_apply, smul_eq_mul, Finset.mul_sum]
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl
    intro i _
    apply Finset.sum_congr rfl
    intro j _
    rw [basis]
    ring
  · intro hs
    funext i
    exact (hc i).trans (sub_eq_zero.mpr (hs _ _))

theorem pressure_iff {U : Set Point} {F : Field} {p : Scalar} :
    PressureOn U F p ↔ ∀ x ∈ U, DifferentiableAt ℝ p x ∧ grad p x = F x := by
  constructor
  · exact fun hp x hx => ⟨(hp x hx).differentiableAt, pressure_grad hp hx⟩
  intro h x hx
  obtain ⟨hd, hg⟩ := h x hx
  have he : fderiv ℝ p x = work F x := by
    apply ContinuousLinearMap.ext
    intro v
    have ha (i : Axis) : fderiv ℝ p x (axis i) = work F x (axis i) := by
      rw [work_axis, ← hg]
      exact (HasDerivAt.deriv (partial_of_fderiv hd.hasFDerivAt i)).symm
    rw [← expand_point v]
    simp only [map_sum, map_smul, ha]
  rw [← he]
  exact hd.hasFDerivAt

theorem pressure_balance {U : Set Point} {T : Tensor} {p : Scalar}
    (hp : PressureOn U (divT T) p) {x : Point} (hx : x ∈ U)
    (ht : ForceAt T x (divT T x)) : BalanceAt T p x := by
  unfold BalanceAt
  rw [pressure_grad hp hx]
  refine ⟨ht, fun i => ?_⟩
  simpa using partial_of_fderiv (hp x hx) i

end
end Evans.Cartesian

import Exclusion

namespace Evans.Cartesian
noncomputable section

/-- S is the squared length of the connection coefficients. The two
relations imply S=0 for either sign of K. -/
theorem signed_elimination {S C K : ℝ} (hk : K ≠ 0)
    (h : 2*C^2 + 2*K*S - K^2 = 0)
    (d : S*(4*C^2 + K*(S+K)) = 0) : S = 0 := by
  rcases mul_eq_zero.mp d with hz|he
  · exact hz
  have pos : 0 < 2*C^2 + K^2 := by positivity
  have eq : 2*C^2 + K^2 = 0 := by linear_combination (2*he - h)/3
  exact (pos.ne eq.symm).elim

theorem signed_turns {A B C K : ℝ} (hk : K ≠ 0)
    (h : 2*C^2 + 2*K*(A^2+B^2) - K^2 = 0)
    (e : 3*K*A*C - B*(4*C^2+K*(A^2+B^2+K)) = 0)
    (f : 3*K*B*C + A*(4*C^2+K*(A^2+B^2+K)) = 0) :
    A = 0 ∧ B = 0 := by
  have hz := signed_elimination hk h (by linear_combination A*f - B*e)
  constructor <;> nlinarith [sq_nonneg A,sq_nonneg B]

/-- The equations can hold at a point with nonzero K. -/
theorem isolated_values :
    ∃ A B C K : ℝ, K ≠ 0 ∧ 2*C^2 + 2*K*(A^2+B^2) - K^2 = 0 ∧
    3*K*A*C - B*(4*C^2+K*(A^2+B^2+K)) = 0 ∧
    3*K*B*C + A*(4*C^2+K*(A^2+B^2+K)) = 0 := by
  refine ⟨0,0,Real.sqrt 2,2,?_⟩
  norm_num [Real.sq_sqrt]

/-- Specialize the signed-radius theorem to the ordinary outward unit normal.
No separate regularity or nonvanishing premise for the radius is needed. -/
def distanceFrom (c x : Point) := Real.sqrt (dot3 (x-c) (x-c))
def outward (c : Point) : Field := fun x => (distanceFrom c x)⁻¹ • (x-c)

theorem distance_positive {c x : Point} (h : x ≠ c) : 0 < distanceFrom c x := by
  apply Real.sqrt_pos.mpr
  obtain ⟨i,hi⟩ := Function.ne_iff.mp h
  apply Finset.sum_pos'
  · intro j _
    exact mul_self_nonneg _
  exact ⟨i,Finset.mem_univ _,mul_self_pos.mpr (sub_ne_zero.mpr hi)⟩

theorem distance_diff (c x : Point) (h : x ≠ c) : DifferentiableAt ℝ (distanceFrom c) x := by
  have h0 := (Real.sqrt_pos.mp (distance_positive h)).ne'
  refine (show DifferentiableAt ℝ (fun y : Point => dot3 (y-c) (y-c)) x from ?_).sqrt h0
  unfold dot3
  apply DifferentiableAt.sum
  intro i _
  have d : DifferentiableAt ℝ (fun y : Point => (y-c) i) x :=
    ((ContinuousLinearMap.proj i : Covector).differentiableAt).comp x
      ((differentiableAt_id (𝕜 := ℝ)).sub_const c)
  exact d.mul d

theorem outward_unit {c x : Point} (h : x ≠ c) : dot3 (outward c x) (outward c x) = 1 := by
  have e : dot3 (outward c x) (outward c x) =
      (distanceFrom c x)⁻¹ ^ 2 * dot3 (x-c) (x-c) := by
    simp only [dot3,outward,Pi.smul_apply,smul_eq_mul,Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro i _
    ring
  have hp := Real.sqrt_pos.mp (distance_positive h)
  rw [e,inv_pow,distanceFrom,Real.sq_sqrt hp.le,inv_mul_cancel₀ hp.ne']

theorem appendix_A {U : Set Point} {u v : Field} {c : Point}
    (ho : IsOpen U) (hU : U.Nonempty) (hc : c ∉ U)
    (hu : SmoothF U u) (hv : SmoothF U v) (fr : CompleteOn U u v (outward c)) :
    ¬ (LocalPressure U (dyad u) ∧ LocalPressure U (dyad v) ∧ LocalPressure U (dyad (u+v))) := by
  obtain ⟨x,hx⟩ := hU
  have ne (y) (hy : y ∈ U) : y ≠ c := by rintro rfl; exact hc hy
  have nz (y) (hy : y ∈ U) := (distance_positive (ne y hy)).ne'
  have dr : DifferentiableOn ℝ (distanceFrom c) U :=
    fun y hy => (distance_diff c y (ne y hy)).differentiableWithinAt
  have dn : DifferentiableOn ℝ (outward c) U :=
    (dr.inv nz).smul (differentiableOn_id.sub_const c)
  exact spherical_pressure_exclusion (center := c) ho hx hu hv dn dr nz
    (fun y hy => outward_unit (ne y hy)) (fun y hy => smul_inv_smul₀ (nz y hy) _) fr

end
end Evans.Cartesian

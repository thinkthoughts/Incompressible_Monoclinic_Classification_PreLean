import Cartesian

namespace Evans.Cartesian
noncomputable section

/-- A non-unit field with nonzero force. At x₀=1 the two contributions
    to Div(a⊗a) are both 1 in the first component. -/
def stretch : Field := fun x i => if i = 0 then x 0 else 0

theorem stretch_partials (x : Point) : PartialsAt stretch x := by
  intro i j
  by_cases hi : i = 0
  · by_cases hj : j = 0
    · simp only [stretch, line, hi, hj, if_true]
      exact differentiableAt_id
    · simp only [stretch, line, hi, if_true, if_neg (Ne.symm hj)]
      exact differentiableAt_const _
  · simp only [stretch, if_neg hi]
    exact differentiableAt_const _

theorem stretch_force (x : Point) : divT (dyad stretch) x 0 = 2 * x 0 := by
  unfold divT
  rw [Finset.sum_eq_single (0 : Axis)]
  · have h : HasDerivAt (fun t : ℝ => t * t) (2 * x 0) (x 0) := by
      simpa [two_mul] using (hasDerivAt_id' (x 0)).mul (hasDerivAt_id' (x 0))
    simpa [partialD, dyad, outer, stretch, line] using h.deriv
  · intro j _ hj
    simp [partialD, dyad, outer, stretch, hj]
  · simp

theorem missing_term_detected :
    ∃ x : Point, divT (dyad stretch) x 0 ≠ advect stretch stretch x 0 := by
  refine ⟨fun _ => 1, ?_⟩
  rw [stretch_force]
  unfold advect
  rw [Finset.sum_eq_single (0 : Axis)]
  · simp [stretch, partialD, line, deriv_id'']
  · intro j _ hj
    simp [stretch, hj]
  · simp


/-- A pressure with nonzero gradient. All three diagonal entries vary. -/
theorem linear_pressure (x : Point) :
    BalanceAt (layer (fun t i j => if i = j then t else 0)) (fun y => y 2) x := by
  apply plane_pressure (fun t i j => if i = j then t else 0) x
  · intro t i hi
    simp [hi]
  · simp only [if_true]
    exact differentiableAt_id

theorem curl_orientation (x : Point) :
    curl (fun y i => if i = 1 then y 0 else 0) x 2 = 1 := by
  change partialD 0 (fun y => y 0) x - partialD 1 (fun _ => 0) x = 1
  simp [partialD, line, deriv_id'']

end
end Evans.Cartesian

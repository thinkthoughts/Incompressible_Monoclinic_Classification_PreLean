import Review

/-! RLT-MONOCLINIC-003A independent Lean controls for `appendix_A`.

T1  `LocalPressure` is satisfiable (it is not an empty predicate).
T2  With a *constant* normal (plane leaves) all hypotheses of `appendix_A` other than
    the outward-normal hypothesis hold together with all three local pressures.
    Hence the conclusion of `appendix_A` genuinely depends on the spherical normal,
    and the statement obtained by replacing `outward c` with a constant field is false.
T3  The hypotheses of `appendix_A` are jointly satisfiable (non-vacuity): an explicit
    smooth orthonormal tangent frame on a nonempty open set avoiding the centre. -/

namespace Evans.Cartesian
noncomputable section
open Set
open scoped ContDiff

theorem const_divT (a : Point) : divT (dyad (fun _ => a)) = fun _ => 0 := by
  funext x i
  simp [divT, dyad, outer, partialD]

/-- T1 -/
theorem const_pressure (a : Point) : LocalPressure univ (dyad (fun _ => a)) := by
  intro x _
  refine ⟨univ, isOpen_univ, mem_univ _, subset_rfl, fun _ => 0, ?_⟩
  intro y _
  rw [const_divT]
  have h : work (fun _ => (0 : Point)) y = 0 := by
    ext z
    simp [work, ContinuousLinearMap.sum_apply]
  rw [h]
  exact hasFDerivAt_const (0 : ℝ) y

def ex : Field := fun _ => axis 0
def ey : Field := fun _ => axis 1
def ez : Field := fun _ => axis 2

theorem plane_complete : CompleteOn univ ex ey ez := by
  intro x _ i j
  fin_cases i <;> fin_cases j <;> simp [dyad, outer, axis, ex, ey, ez, Pi.single_apply]

/-- T2: every hypothesis shape of `appendix_A` except the outward normal, plus all three
pressures. -/
theorem plane_counterexample :
    IsOpen (univ : Set Point) ∧ (univ : Set Point).Nonempty ∧
    SmoothF univ ex ∧ SmoothF univ ey ∧ CompleteOn univ ex ey ez ∧
    (LocalPressure univ (dyad ex) ∧ LocalPressure univ (dyad ey) ∧
      LocalPressure univ (dyad (ex + ey))) := by
  refine ⟨isOpen_univ, univ_nonempty, contDiffOn_const, contDiffOn_const, plane_complete,
    const_pressure _, const_pressure _, ?_⟩
  exact const_pressure (axis 0 + axis 1)

/-- T2': the constant-normal analogue of `appendix_A` is false. -/
theorem constant_normal_analogue_false :
    ¬ (∀ (U : Set Point) (u v : Field), IsOpen U → U.Nonempty → SmoothF U u → SmoothF U v →
        CompleteOn U u v ez →
        ¬ (LocalPressure U (dyad u) ∧ LocalPressure U (dyad v) ∧ LocalPressure U (dyad (u+v)))) := by
  intro h
  obtain ⟨h1, h2, h3, h4, h5, h6⟩ := plane_counterexample
  exact h univ ex ey h1 h2 h3 h4 h5 h6


def rho2 (x : Point) : ℝ := Real.sqrt (x 0 ^ 2 + x 1 ^ 2)
def tu : Field := fun x => ![-(x 1) / rho2 x, x 0 / rho2 x, 0]
def tv : Field := fun x =>
  ![x 0 * x 2 / (rho2 x * distanceFrom 0 x), x 1 * x 2 / (rho2 x * distanceFrom 0 x),
    -(rho2 x / distanceFrom 0 x)]
def half : Set Point := {x | 0 < x 0}

theorem dist0 (x : Point) : distanceFrom 0 x = Real.sqrt (x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2) := by
  simp [distanceFrom, dot3, Fin.sum_univ_succ, pow_two, add_assoc]

theorem frame_complete : CompleteOn half tu tv (outward 0) := by
  intro x hx i j
  have h0 : 0 < x 0 := hx
  have pa : 0 < x 0 ^ 2 + x 1 ^ 2 := by positivity
  have pb : 0 < x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2 := by positivity
  have ha : rho2 x ^ 2 = x 0 ^ 2 + x 1 ^ 2 := Real.sq_sqrt pa.le
  have hb : distanceFrom 0 x ^ 2 = x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2 := by
    rw [dist0]; exact Real.sq_sqrt pb.le
  have a0 : rho2 x ≠ 0 := (Real.sqrt_pos.mpr pa).ne'
  have b0 : distanceFrom 0 x ≠ 0 := by rw [dist0]; exact (Real.sqrt_pos.mpr pb).ne'
  fin_cases i <;> fin_cases j <;> simp [dyad, outer, tu, tv, outward] <;> field_simp
  · linear_combination (-(rho2 x)^2*(distanceFrom 0 x)^4 + (rho2 x)^2*(distanceFrom 0 x)^2*x 0^2 - (distanceFrom 0 x)^4*x 0^2 + (distanceFrom 0 x)^2*x 0^4 + (distanceFrom 0 x)^2*x 0^2*x 1^2 + (distanceFrom 0 x)^2*x 0^2*x 2^2) * ha + (-(distanceFrom 0 x)^2*x 0^4 - (distanceFrom 0 x)^2*x 0^2*x 1^2) * hb
  · linear_combination ((rho2 x)^2*(distanceFrom 0 x)^2*x 0*x 1 - (distanceFrom 0 x)^4*x 0*x 1 + (distanceFrom 0 x)^2*x 0^3*x 1 + (distanceFrom 0 x)^2*x 0*x 1^3 + (distanceFrom 0 x)^2*x 0*x 1*x 2^2) * ha + (-(distanceFrom 0 x)^2*x 0^3*x 1 - (distanceFrom 0 x)^2*x 0*x 1^3) * hb
  · ring
  · linear_combination ((rho2 x)^2*(distanceFrom 0 x)^2*x 0*x 1 - (distanceFrom 0 x)^4*x 0*x 1 + (distanceFrom 0 x)^2*x 0^3*x 1 + (distanceFrom 0 x)^2*x 0*x 1^3 + (distanceFrom 0 x)^2*x 0*x 1*x 2^2) * ha + (-(distanceFrom 0 x)^2*x 0^3*x 1 - (distanceFrom 0 x)^2*x 0*x 1^3) * hb
  · linear_combination (-(rho2 x)^2*(distanceFrom 0 x)^4 + (rho2 x)^2*(distanceFrom 0 x)^2*x 1^2 - (distanceFrom 0 x)^4*x 1^2 + (distanceFrom 0 x)^2*x 0^2*x 1^2 + (distanceFrom 0 x)^2*x 1^4 + (distanceFrom 0 x)^2*x 1^2*x 2^2) * ha + (-(distanceFrom 0 x)^2*x 0^2*x 1^2 - (distanceFrom 0 x)^2*x 1^4) * hb
  · ring
  · ring
  · ring
  · linear_combination (1) * ha + (-1) * hb

theorem poly_smooth (i : Axis) : ContDiff ℝ ∞ (fun x : Point => x i) := contDiff_apply ℝ ℝ i

theorem rho2_pos {x : Point} (hx : x ∈ half) : 0 < x 0 ^ 2 + x 1 ^ 2 := by
  have h0 : 0 < x 0 := hx; positivity

theorem rho2_smooth : ContDiffOn ℝ ∞ rho2 half := by
  unfold rho2
  apply ContDiffOn.sqrt
  · exact (((poly_smooth 0).pow 2).add ((poly_smooth 1).pow 2)).contDiffOn
  · intro x hx; exact (rho2_pos hx).ne'

theorem dist_smooth : ContDiffOn ℝ ∞ (distanceFrom 0) half := by
  have e : distanceFrom 0 = fun x : Point => Real.sqrt (x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2) :=
    funext dist0
  rw [e]
  apply ContDiffOn.sqrt
  · exact ((((poly_smooth 0).pow 2).add ((poly_smooth 1).pow 2)).add ((poly_smooth 2).pow 2)).contDiffOn
  · intro x hx
    have h0 : 0 < x 0 := hx
    positivity

theorem rho2_ne {x : Point} (hx : x ∈ half) : rho2 x ≠ 0 := (Real.sqrt_pos.mpr (rho2_pos hx)).ne'
theorem dist_ne {x : Point} (hx : x ∈ half) : distanceFrom 0 x ≠ 0 := by
  rw [dist0]; have h0 : 0 < x 0 := hx; exact (Real.sqrt_pos.mpr (by positivity)).ne'

theorem tu_smooth : SmoothF half tu := by
  apply contDiffOn_pi.mpr
  intro i
  fin_cases i
  · exact ((poly_smooth 1).neg.contDiffOn).div rho2_smooth (fun x hx => rho2_ne hx)
  · exact ((poly_smooth 0).contDiffOn).div rho2_smooth (fun x hx => rho2_ne hx)
  · exact contDiffOn_const

theorem tv_smooth : SmoothF half tv := by
  apply contDiffOn_pi.mpr
  intro i
  have d := rho2_smooth.mul dist_smooth
  have dn : ∀ x ∈ half, rho2 x * distanceFrom 0 x ≠ 0 := fun x hx => mul_ne_zero (rho2_ne hx) (dist_ne hx)
  fin_cases i
  · exact (((poly_smooth 0).mul (poly_smooth 2)).contDiffOn).div d dn
  · exact (((poly_smooth 1).mul (poly_smooth 2)).contDiffOn).div d dn
  · exact (rho2_smooth.div dist_smooth (fun x hx => dist_ne hx)).neg

theorem half_open : IsOpen half := isOpen_lt continuous_const (continuous_apply 0)

/-- T3: the hypotheses of `appendix_A` are jointly satisfiable. -/
theorem appendix_A_nonvacuous :
    IsOpen half ∧ half.Nonempty ∧ (0 : Point) ∉ half ∧ SmoothF half tu ∧ SmoothF half tv ∧
    CompleteOn half tu tv (outward 0) :=
  ⟨half_open, ⟨fun _ => 1, by simp [half]⟩, by simp [half], tu_smooth, tv_smooth, frame_complete⟩

/-- `appendix_A` therefore has real content on this frame. -/
theorem appendix_A_instance :
    ¬ (LocalPressure half (dyad tu) ∧ LocalPressure half (dyad tv) ∧
       LocalPressure half (dyad (tu + tv))) := by
  obtain ⟨h1, h2, h3, h4, h5, h6⟩ := appendix_A_nonvacuous
  exact appendix_A h1 h2 h3 h4 h5 h6

end
end Evans.Cartesian

#print axioms Evans.Cartesian.constant_normal_analogue_false
#print axioms Evans.Cartesian.appendix_A_nonvacuous
#print axioms Evans.Cartesian.appendix_A_instance

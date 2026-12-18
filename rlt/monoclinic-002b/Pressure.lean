import Mathlib.Analysis.Calculus.ContDiff.Operations
import Mathlib.Analysis.Normed.Lp.PiLp
import Pressure.Poincare
import Pressure.Vortex
import Mathlib.Analysis.Calculus.Deriv.MeanValue

namespace Evans.Cartesian
noncomputable section

theorem vortex_regular : ContDiffOn ℝ 1 (work vortex) punctured := by
  intro x hx
  apply ContDiffAt.contDiffWithinAt
  unfold work vortex xy radiusSq
  simp [Fin.sum_univ_succ]
  have hn : x 0 * x 0 + x 1 * x 1 ≠ 0 := ne_of_gt hx
  have d (i : Axis) : ContDiffAt ℝ 1 (fun y : Point => y i) x :=
    (ContinuousLinearMap.proj i : Covector).contDiff.contDiffAt
  have h := ((d 0).mul (d 0)).add ((d 1).mul (d 1))
  exact (((d 1).neg.div h hn).smul contDiffAt_const).add
    (((d 0).div h hn).smul contDiffAt_const)

theorem vortex_no_pressure : ¬ ∃ p, PressureOn punctured vortex p := by
  rintro ⟨p,hp⟩
  have inc (a b : ℝ) (h : a*a+b*b=1) :
      p (xy (a+b) (b-a)) < p (xy (a-b) (b+a)) := by
    have hm : StrictMono (p ∘ edge a b) := by
      apply strictMono_of_deriv_pos
      intro t
      rw [(edge_rate hp a b h t).deriv]
      positivity
    simpa [Function.comp_def, edge, sub_eq_add_neg] using hm (show (-1:ℝ) < 1 by norm_num)
  have h1 := inc 1 0 (by norm_num)
  have h2 := inc 0 1 (by norm_num)
  have h3 := inc (-1) 0 (by norm_num)
  have h4 := inc 0 (-1) (by norm_num)
  norm_num at h1 h2 h3 h4
  exact (lt_irrefl _) (((h1.trans h2).trans h3).trans h4)

theorem local_vortex {x : Point} (hx : x ∈ punctured) :
    ∃ ε > 0, ∃ p, PressureOn (Metric.ball x ε) vortex p := by
  obtain ⟨ε, he, hu⟩ := Metric.mem_nhds_iff.mp (punctured_open.mem_nhds hx)
  exact ⟨ε, he, (pressure_test Metric.isOpen_ball (convex_ball x ε)
    (vortex_regular.mono hu)).mpr (fun y hy => vortex_closed y (hu hy))⟩

def toL2 : Point ≃L[ℝ] PiLp 2 (fun _ : Axis => ℝ) :=
  (PiLp.continuousLinearEquiv 2 ℝ _).symm

def roundBall (c : Point) (r : ℝ) := toL2 ⁻¹' Metric.ball (toL2 c) r

theorem round_test (c : Point) (r : ℝ) (F : Field)
    (hr : ContDiffOn ℝ 1 (work F) (roundBall c r)) :
    (∃ p, PressureOn (roundBall c r) F p) ↔ ClosedOn (roundBall c r) F :=
  pressure_test (Metric.isOpen_ball.preimage toL2.continuous)
    ((convex_ball (toL2 c) r).linear_preimage toL2.toLinearEquiv.toLinearMap) hr

end
end Evans.Cartesian

import Pressure.Coordinates
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Tactic.FieldSimp

namespace Evans.Cartesian
noncomputable section

def xy (a b : ℝ) : Point := fun i => if i = 0 then a else if i = 1 then b else 0
def radiusSq (x : Point) := x 0 * x 0 + x 1 * x 1
def punctured : Set Point := {x | 0 < radiusSq x}
def vortex : Field := fun x => xy (-(x 1) / radiusSq x) (x 0 / radiusSq x)

theorem punctured_open : IsOpen punctured := by
  apply isOpen_lt continuous_const
  unfold radiusSq
  fun_prop

theorem vortex_closed : ClosedOn punctured vortex := by
  intro x hx
  have hn : x 0 * x 0 + x 1 * x 1 ≠ 0 := ne_of_gt hx
  have dx := (hasDerivAt_id' (x 0)).div
    (((hasDerivAt_id' (x 0)).mul (hasDerivAt_id' (x 0))).add_const (x 1 * x 1)) hn
  have dy := (hasDerivAt_id' (x 1)).neg.div
    (((hasDerivAt_id' (x 1)).mul (hasDerivAt_id' (x 1))).const_add (x 0 * x 0)) hn
  funext i
  fin_cases i
  · change partialD 1 (fun y => vortex y 2) x - partialD 2 (fun y => vortex y 1) x = 0
    simp [partialD, line, vortex, xy, radiusSq]
  · change partialD 2 (fun y => vortex y 0) x - partialD 0 (fun y => vortex y 2) x = 0
    simp [partialD, line, vortex, xy, radiusSq]
  · change partialD 0 (fun y => vortex y 1) x - partialD 1 (fun y => vortex y 0) x = 0
    simp [partialD, line, vortex, xy, radiusSq]
    rw [dx.deriv, dy.deriv]
    ring

def edge (a b t : ℝ) := xy (a - b*t) (b + a*t)
theorem edge_velocity (a b t : ℝ) : HasDerivAt (edge a b) (xy (-b) a) t := by
  apply hasDerivAt_pi.mpr
  intro i
  fin_cases i
  · simpa [edge, xy] using ((hasDerivAt_id' t).const_mul b).const_sub a
  · simpa [edge, xy] using ((hasDerivAt_id' t).const_mul a).const_add b
  · simpa [edge, xy] using hasDerivAt_const t (0:ℝ)

theorem edge_rate {p : Scalar} (hp : PressureOn punctured vortex p)
    (a b : ℝ) (h : a*a+b*b=1) (t : ℝ) :
    HasDerivAt (p ∘ edge a b) (1 / (1 + t^2)) t := by
  have hr : radiusSq (edge a b t) = 1 + t^2 := by
    simp [radiusSq, edge, xy]
    linear_combination (1+t^2)*h
  have hm : edge a b t ∈ punctured := by
    change 0 < radiusSq _
    rw [hr]
    positivity
  have hd := (hp _ hm).comp_hasDerivAt t (edge_velocity a b t)
  convert hd using 1
  unfold edge at hr
  simp [work, ContinuousLinearMap.sum_apply, Fin.sum_univ_succ, vortex, hr, edge, xy]
  field_simp
  linear_combination -(1+t^2)*h

end
end Evans.Cartesian

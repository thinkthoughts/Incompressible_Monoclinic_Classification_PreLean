import Pressure
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic

namespace Evans.Cartesian
noncomputable section
open Filter
open scoped Topology Real

variable {U : Set Point} {T S : Tensor}

/-- Require existence at both differentiation stages of curl div. -/
def Regular (U : Set Point) (T : Tensor) : Prop :=
  ∀ x ∈ U, ForceAt T x (divT T x) ∧ PartialsAt (divT T) x

def Test (U : Set Point) (T : Tensor) := Regular U T ∧ ClosedOn U (divT T)

theorem div_combine (a b : ℝ) (ht : Regular U T) (hs : Regular U S)
    {x : Point} (hx : x ∈ U) :
    ForceAt (a • T + b • S) x (a • divT T x + b • divT S x) := by
  have h (i j : Axis) : HasPartial j (fun y => (a • T + b • S) y i j) x
      (a * partialD j (fun y => T y i j) x + b * partialD j (fun y => S y i j) x) :=
    (((ht x hx).1.1 i j).const_mul a).add (((hs x hx).1.1 i j).const_mul b)
  constructor
  · intro i j
    exact (h i j).differentiableAt.hasDerivAt
  funext i
  simp only [divT, Pi.add_apply, Pi.smul_apply, smul_eq_mul, Finset.mul_sum,
    ← Finset.sum_add_distrib]
  exact Finset.sum_congr rfl fun j _ => HasDerivAt.deriv (h i j)

theorem Test.combine (ho : IsOpen U) (ht : Test U T) (hs : Test U S) (a b : ℝ) :
    Test U (a • T + b • S) := by
  let R := a • T + b • S
  have h {x : Point} (hx : x ∈ U) (i j : Axis) :
      HasPartial j (fun y => divT R y i) x
        (a * partialD j (fun y => divT T y i) x + b * partialD j (fun y => divT S y i) x) := by
    have d := (((ht.1 x hx).2 i j).hasDerivAt.const_mul a).add
      (((hs.1 x hx).2 i j).hasDerivAt.const_mul b)
    apply d.congr_of_eventuallyEq
    have hc := (line_velocity x j).continuousAt
    have hm := hc.preimage_mem_nhds (ho.mem_nhds (show line x j (x j) ∈ U by simpa))
    filter_upwards [hm] with t ht'
    exact congrFun (div_combine a b ht.1 hs.1 ht').2 i
  constructor
  · intro x hx
    exact ⟨⟨(div_combine a b ht.1 hs.1 hx).1, rfl⟩,
      fun i j => (h hx i j).differentiableAt⟩
  intro x hx
  funext i
  change curl (divT R) x i = 0
  have hd (i j : Axis) : partialD j (fun y => divT R y i) x =
      a * partialD j (fun y => divT T y i) x + b * partialD j (fun y => divT S y i) x :=
    HasDerivAt.deriv (h hx i j)
  have ht' : curl (divT T) x i = 0 := congrFun (ht.2 x hx) i
  have hs' : curl (divT S) x i = 0 := congrFun (hs.2 x hx) i
  unfold curl at *
  rw [hd, hd, sub_eq_zero.mp ht', sub_eq_zero.mp hs', sub_self]

def Triple (U : Set Point) (u v : Field) :=
  Test U (dyad u) ∧ Test U (dyad v) ∧ Test U (dyad (u+v))

def BasisTests (U : Set Point) (u v : Field) :=
  Test U (dyad u) ∧ Test U (dyad v) ∧ Test U (mixed u v)

def Directions (U : Set Point) (u v : Field) :=
  ∀ a b : ℝ, Test U (dyad (a • u + b • v))

variable {u v : Field}

theorem triple_basis (ho : IsOpen U) : Triple U u v ↔ BasisTests U u v := by
  constructor
  · rintro ⟨hu,hv,hd⟩
    refine ⟨hu,hv,?_⟩
    have h := hd.combine ho (hu.combine ho hv 1 1) 1 (-1)
    convert h using 1
    funext x i j
    simp [dyad, mixed, outer]
    ring
  rintro ⟨hu,hv,hm⟩
  refine ⟨hu,hv,?_⟩
  simpa [polarisation, add_assoc] using (hu.combine ho hv 1 1).combine ho hm 1 1

theorem dyad_expand (u v : Field) (a b : ℝ) :
    dyad (a • u + b • v) =
      (a^2 • dyad u + b^2 • dyad v) + (a*b) • mixed u v := by
  funext x i j
  simp [dyad, outer, mixed]
  ring

theorem basis_directions (ho : IsOpen U) : BasisTests U u v ↔ Directions U u v := by
  constructor
  · rintro ⟨hu,hv,hm⟩ a b
    rw [dyad_expand]
    simpa only [one_smul] using (hu.combine ho hv (a^2) (b^2)).combine ho hm 1 (a*b)
  intro h
  exact (triple_basis ho).mp ⟨by simpa using h 1 0, by simpa using h 0 1,
    by simpa using h 1 1⟩

theorem frame_change (ho : IsOpen U) (q s : ℝ) (hs : s ≠ 0) :
    Triple U u (q • u + s • v) ↔ BasisTests U u v := by
  rw [triple_basis ho, basis_directions ho, basis_directions ho]
  constructor
  · intro h a b
    have he : a • u + b • v = (a-b/s*q) • u + (b/s) • (q • u + s • v) := by
      funext x i
      simp
      field_simp
      ring
    rw [he]
    exact h _ _
  intro h a b
  have he : a • u + b • (q • u + s • v) = (a+b*q) • u + (b*s) • v := by
    funext x i
    simp
    ring
  rw [he]
  exact h _ _

theorem rotations (ho : IsOpen U) : BasisTests U u v ↔
    ∀ α : ℝ, Test U (dyad (Real.cos α • u + Real.sin α • v)) := by
  constructor
  · exact fun h α => (basis_directions ho).mp h _ _
  intro h
  apply (triple_basis ho).mp
  refine ⟨by simpa using h 0, by simpa using h (π/2), ?_⟩
  have d := h (π/4)
  rw [Real.cos_pi_div_four, Real.sin_pi_div_four] at d
  convert d.combine ho d 2 0 using 1
  funext x i j
  simp [dyad, outer]
  linear_combination -(u x i + v x i) * (u x j + v x j) / 2 *
    Real.sq_sqrt (show (0:ℝ) ≤ 2 by norm_num)

def dot3 (x y : Point) := ∑ i : Axis, x i * y i

def transverse (u w : Field) (q s : ℝ) := s⁻¹ • (w - q • u)

theorem gram {w : Field} {q s : ℝ} (hs : s ≠ 0) (he : s^2 = 1-q^2)
    (x : Point) (hu : dot3 (u x) (u x) = 1) (hw : dot3 (w x) (w x) = 1)
    (hq : dot3 (u x) (w x) = q) :
    dot3 (u x) (transverse u w q s x) = 0 ∧
    dot3 (transverse u w q s x) (transverse u w q s x) = 1 := by
  simp [dot3, transverse, Fin.sum_univ_succ] at hu hw hq ⊢
  constructor
  · field_simp
    linear_combination hq - q*hu
  field_simp
  linear_combination hw - 2*q*hq + q^2*hu - he

theorem evans_frame (ho : IsOpen U) (u w : Field) (q : ℝ) (hq : q^2 < 1) :
    Triple U u w ↔ BasisTests U u (transverse u w q (Real.sqrt (1-q^2))) := by
  let s := Real.sqrt (1-q^2)
  have hs : s ≠ 0 := (Real.sqrt_pos.mpr (sub_pos.mpr hq)).ne'
  have h := frame_change (u := u) (v := transverse u w q s) ho q s hs
  unfold transverse at h
  rw [smul_inv_smul₀ hs, add_sub_cancel] at h
  exact h

theorem raw_tests (ho : IsOpen U) (q s : ℝ) (hs : s ≠ 0)
    (ha : Regular U (dyad u)) (hb : Regular U (dyad (q • u + s • v)))
    (hd : Regular U (dyad (u + (q • u + s • v))))
    (hv : Regular U (dyad v)) (hm : Regular U (mixed u v)) :
    (ClosedOn U (divT (dyad u)) ∧ ClosedOn U (divT (dyad (q • u + s • v))) ∧
      ClosedOn U (divT (dyad (u + (q • u + s • v))))) ↔
    (ClosedOn U (divT (dyad u)) ∧ ClosedOn U (divT (dyad v)) ∧
      ClosedOn U (divT (mixed u v))) := by
  simpa only [Triple, BasisTests, Test, ha, hb, hd, hv, hm, true_and] using
    (frame_change (u := u) (v := v) ho q s hs)

theorem constant_test (p : Point) : Test U (dyad (fun _ => p)) := by
  have hv : divT (dyad (fun _ => p)) = 0 := by
    funext x i
    simp [divT, partialD, dyad, outer]
  constructor
  · intro x _
    constructor
    · refine ⟨?_,rfl⟩
      intro i j
      exact (hasDerivAt_const (x j) (p i * p j)).differentiableAt.hasDerivAt
    rw [hv]
    exact fun _ _ => differentiableAt_const _
  rw [hv]
  intro x _
  funext i
  simp [curl, partialD]

def shear : Field := fun x => xy 0 (x 0 * x 0)
def firstAxis : Field := fun _ => xy 1 0

theorem shear_force (x : Point) : divT (mixed firstAxis shear) x = xy 0 (2*x 0) := by
  have d := ((hasDerivAt_id' (x 0)).mul (hasDerivAt_id' (x 0))).deriv
  funext i
  fin_cases i <;> simp [divT, Fin.sum_univ_succ, partialD, mixed, outer,
    firstAxis, shear, xy, line, d, two_mul]

theorem collapsed_frame :
    Triple Set.univ firstAxis (1 • firstAxis + (0:ℝ) • shear) ∧
    ¬ BasisTests Set.univ firstAxis shear := by
  constructor
  · simp only [one_smul, zero_smul, add_zero]
    exact ⟨constant_test _, constant_test _, constant_test (xy 1 0 + xy 1 0)⟩
  intro h
  have hz : curl (divT (mixed firstAxis shear)) 0 2 = 0 :=
    congrFun (h.2.2.2 0 (Set.mem_univ _)) 2
  change partialD 0 (fun x => divT (mixed firstAxis shear) x 1) 0 -
    partialD 1 (fun x => divT (mixed firstAxis shear) x 0) 0 = 0 at hz
  have d := ((hasDerivAt_id' (0:ℝ)).const_mul 2).deriv
  norm_num [partialD, shear_force, line, xy, d] at hz

theorem pressure_rotations (ho : IsOpen U) (hc : Convex ℝ U)
    (u w : Field) (q : ℝ) (hq : q^2 < 1)
    (ra : Regular U (dyad u)) (rb : Regular U (dyad w)) (rd : Regular U (dyad (u+w)))
    (ha : ContDiffOn ℝ 1 (work (divT (dyad u))) U)
    (hb : ContDiffOn ℝ 1 (work (divT (dyad w))) U)
    (hd : ContDiffOn ℝ 1 (work (divT (dyad (u+w)))) U) :
    ((∃ p, PressureOn U (divT (dyad u)) p) ∧
     (∃ p, PressureOn U (divT (dyad w)) p) ∧
     (∃ p, PressureOn U (divT (dyad (u+w))) p)) ↔
    ∀ α : ℝ, Test U (dyad (Real.cos α • u +
      Real.sin α • transverse u w q (Real.sqrt (1-q^2)))) := by
  rw [three_dyads ho hc u w ha hb hd, ← rotations ho, ← evans_frame ho u w q hq]
  simp only [Triple, Test, ra, rb, rd, true_and]

end
end Evans.Cartesian

import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.FDeriv.Prod
import Mathlib.Tactic.Ring

/-! Evans 002A. Cartesian coordinates in the current body.
The scalar operator uses the real derivative along a coordinate line.
Force and pressure certificates include existence of the relevant
derivatives, since Mathlib's total derivative alone cannot certify it. -/

namespace Evans.Cartesian
noncomputable section

abbrev Axis := Fin 3
abbrev Point := Axis → ℝ
abbrev Scalar := Point → ℝ
abbrev Field := Point → Point
abbrev Tensor := Point → Axis → Axis → ℝ

def line (x : Point) (j : Axis) (t : ℝ) : Point :=
  fun k => if k = j then t else x k

@[simp] theorem line_self (x : Point) (j : Axis) : line x j (x j) = x := by
  funext k
  by_cases h : k = j <;> simp [line, h]

def partialD (j : Axis) (f : Scalar) (x : Point) : ℝ :=
  deriv (fun t => f (line x j t)) (x j)

def HasPartial (j : Axis) (f : Scalar) (x : Point) (v : ℝ) : Prop :=
  HasDerivAt (fun t => f (line x j t)) v (x j)

def grad (f : Scalar) (x : Point) : Point := fun i => partialD i f x

/-- Right-handed curl in Cartesian coordinates. -/
def curl (a : Field) (x : Point) : Point := fun i =>
  partialD (i+1) (fun y => a y (i+2)) x -
  partialD (i+2) (fun y => a y (i+1)) x

def divV (a : Field) (x : Point) : ℝ :=
  ∑ j : Axis, partialD j (fun y => a y j) x

def divT (T : Tensor) (x : Point) : Point :=
  fun i => ∑ j : Axis, partialD j (fun y => T y i j) x

def outer (a b : Field) : Tensor := fun x i j => a x i * b x j

def dyad (a : Field) := outer a a

def mixed (a b : Field) : Tensor := outer a b + outer b a

def advect (a b : Field) (x : Point) : Point :=
  fun i => ∑ j : Axis, a x j * partialD j (fun y => b y i) x

def PartialsAt (a : Field) (x : Point) : Prop :=
  ∀ i j : Axis, DifferentiableAt ℝ (fun t => a (line x j t) i) (x j)

def ForceAt (T : Tensor) (x v : Point) : Prop :=
  (∀ i j, HasPartial j (fun y => T y i j) x (partialD j (fun y => T y i j) x)) ∧
  divT T x = v

def BalanceAt (T : Tensor) (p : Scalar) (x : Point) : Prop :=
  ForceAt T x (grad p x) ∧ ∀ i, HasPartial i p x (grad p x i)

theorem partials_of_differentiableAt {a : Field} {x : Point}
    (h : DifferentiableAt ℝ a x) : PartialsAt a x := by
  intro i j
  have hl : DifferentiableAt ℝ (line x j) (x j) := by
    apply differentiableAt_pi.mpr
    intro k
    by_cases hj : k = j
    · simp only [line, hj, if_true]
      exact differentiableAt_id
    · simp only [line, hj, if_false]
      exact differentiableAt_const _
  have ha : DifferentiableAt ℝ a (line x j (x j)) := by simpa using h
  exact differentiableAt_pi.mp (ha.comp (x j) hl) i

/-- Product rule with independent factors. The differentiated column is j. -/
theorem outer_partial {a b : Field} {x : Point}
    (ha : PartialsAt a x) (hb : PartialsAt b x) (i j : Axis) :
    HasPartial j (fun y => outer a b y i j) x
      (partialD j (fun y => a y i) x * b x j + a x i * partialD j (fun y => b y j) x) := by
  have h := (ha i j).hasDerivAt.mul (hb j j).hasDerivAt
  simp only [line_self] at h
  exact h

theorem outer_force {a b : Field} {x : Point}
    (ha : PartialsAt a x) (hb : PartialsAt b x) :
    ForceAt (outer a b) x (advect b a x + divV b x • a x) := by
  constructor
  · intro i j
    exact (outer_partial ha hb i j).differentiableAt.hasDerivAt
  · funext i
    change (∑ j : Axis, partialD j (fun y => outer a b y i j) x) =
      (∑ j : Axis, b x j * partialD j (fun y => a y i) x) +
      (∑ j : Axis, partialD j (fun y => b y j) x) * a x i
    rw [Finset.sum_mul, ← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl
    intro j _
    exact (HasDerivAt.deriv (outer_partial ha hb i j)).trans (by ring)

theorem dyad_force {a : Field} {x : Point} (ha : DifferentiableAt ℝ a x) :
    ForceAt (dyad a) x (advect a a x + divV a x • a x) :=
  outer_force (partials_of_differentiableAt ha) (partials_of_differentiableAt ha)

theorem polarisation (a b : Field) :
    dyad (a + b) = dyad a + dyad b + mixed a b := by
  funext x i j
  simp only [dyad, mixed, outer, Pi.add_apply]
  ring

theorem mixed_force {a b : Field} {x : Point}
    (ha : PartialsAt a x) (hb : PartialsAt b x) :
    ForceAt (mixed a b) x
      ((advect b a x + divV b x • a x) + (advect a b x + divV a x • b x)) := by
  have h := fun i j => (outer_partial ha hb i j).add (outer_partial hb ha i j)
  constructor
  · intro i j
    exact (h i j).differentiableAt.hasDerivAt
  · rw [← (outer_force ha hb).2, ← (outer_force hb ha).2]
    funext i
    simp only [divT, Pi.add_apply, ← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl
    intro j _
    exact deriv_add (outer_partial ha hb i j).differentiableAt
      (outer_partial hb ha i j).differentiableAt

/-- A height profile has zero transverse derivatives, without assuming
    differentiability in the height direction. -/
theorem height_transverse (f : ℝ → ℝ) (x : Point) (j : Axis) (hj : j ≠ 2) :
    HasPartial j (fun y => f (y 2)) x 0 := by
  simp only [HasPartial, line, if_neg (Ne.symm hj)]
  exact hasDerivAt_const _ _

def layer (T : ℝ → Axis → Axis → ℝ) : Tensor := fun y => T (y 2)

/-- Only the normal column contributes. Every differentiated entry is
    differentiable along the coordinate on which divergence uses it. -/
theorem layer_force (T : ℝ → Axis → Axis → ℝ) (x : Point)
    (reg : ∀ i, DifferentiableAt ℝ (fun t => T t i 2) (x 2)) :
    ForceAt (layer T) x (fun i => deriv (fun t => T t i 2) (x 2)) := by
  constructor
  · intro i j
    by_cases hj : j = 2
    · subst j
      simp only [HasPartial, partialD, line, layer, if_true]
      exact (reg i).hasDerivAt
    · exact (height_transverse (fun t => T t i j) x j hj).differentiableAt.hasDerivAt
  · funext i
    unfold divT
    rw [Finset.sum_eq_single (2 : Axis)]
    · simp [partialD, layer, line]
    · intro j _ hj
      exact HasDerivAt.deriv (height_transverse (fun t => T t i j) x j hj)
    · simp

/-- Plane pressure, manuscript 04_families.tex 392–394.
    A block normal column leaves p = T₂₂ (zero-based indexing). -/
theorem plane_pressure (T : ℝ → Axis → Axis → ℝ) (x : Point)
    (block : ∀ t i, i ≠ 2 → T t i 2 = 0)
    (reg : DifferentiableAt ℝ (fun t => T t 2 2) (x 2)) :
    BalanceAt (layer T) (fun y => T (y 2) 2 2) x := by
  have nr : ∀ i, DifferentiableAt ℝ (fun t => T t i 2) (x 2) := by
    intro i
    by_cases hi : i = 2
    · subst i
      exact reg
    · simp only [fun t => block t i hi]
      exact differentiableAt_const _
  have hf := layer_force T x nr
  refine ⟨⟨hf.1, hf.2.trans ?_⟩, ?_⟩
  · funext i
    by_cases hi : i = 2
    · subst i
      simp [grad, partialD, line]
    · have h := HasDerivAt.deriv (height_transverse (fun t => T t 2 2) x i hi)
      exact (show deriv (fun t => T t i 2) (x 2) = 0 by
        simp [fun t => block t i hi]).trans h.symm
  · intro i
    by_cases hi : i = 2
    · subst i
      simp only [HasPartial, grad, partialD, line, if_true]
      exact reg.hasDerivAt
    · exact (height_transverse (fun t => T t 2 2) x i hi).differentiableAt.hasDerivAt

theorem plane_zero (T : ℝ → Axis → Axis → ℝ) (x : Point)
    (tangent : ∀ t i, T t i 2 = 0) : ForceAt (layer T) x 0 := by
  have reg : ∀ i, DifferentiableAt ℝ (fun t => T t i 2) (x 2) := by
    intro i
    simp only [tangent]
    exact differentiableAt_const _
  simpa [tangent] using layer_force T x reg

/-- The three forces in the plane family of Theorem 28.1 vanish separately. -/
theorem P_forces (u v : ℝ → Point) (hu : ∀ t, u t 2 = 0) (hv : ∀ t, v t 2 = 0)
    (x : Point) :
    ForceAt (dyad (fun y => u (y 2))) x 0 ∧
    ForceAt (dyad (fun y => v (y 2))) x 0 ∧
    ForceAt (mixed (fun y => u (y 2)) (fun y => v (y 2))) x 0 := by
  refine ⟨plane_zero (fun t i j => u t i * u t j) x ?_,
    plane_zero (fun t i j => v t i * v t j) x ?_,
    plane_zero (fun t i j => u t i * v t j + v t i * u t j) x ?_⟩
  all_goals intros; simp [hu, hv]

/-- The actual three curl-divergence tests for the plane family, with
    the mixed term kept at full strength. Once each force vanishes
    identically, the differentiated functions in curl are constants. -/
theorem P_tests (u v : ℝ → Point) (hu : ∀ t, u t 2 = 0) (hv : ∀ t, v t 2 = 0) :
    curl (divT (dyad (fun y => u (y 2)))) = 0 ∧
    curl (divT (dyad (fun y => v (y 2)))) = 0 ∧
    curl (divT (mixed (fun y => u (y 2)) (fun y => v (y 2)))) = 0 := by
  have h := P_forces u v hu hv
  have hz : curl 0 = 0 := by
    funext x i
    simp [curl, partialD]
  rw [funext (fun x => (h x).1.2), funext (fun x => (h x).2.1.2),
    funext (fun x => (h x).2.2.2)]
  exact ⟨hz, hz, hz⟩

end
end Evans.Cartesian

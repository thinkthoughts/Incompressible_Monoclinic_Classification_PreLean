import Review

/-! Local intrinsic geometry in an arbitrary orthonormal frame.
The scalar prolongation adapts 002H to a two-dimensional chart and uses
002I's elimination for either sign of half the Gaussian curvature. -/
namespace Evans.Surface
noncomputable section
open Filter Set
open scoped Topology ContDiff

abbrev Point := ℝ × ℝ
abbrev Scalar := Point → ℝ
abbrev Field := Point → Point
def along (u v : Field) : Field := fun x => fderiv ℝ v x (u x)
def rate (u : Field) (a : Scalar) : Scalar := fun x => fderiv ℝ a x (u x)

variable {U : Set Point} {u v n : Field} {A B C K : Scalar} {x : Point}

abbrev SmoothS (U : Set Point) (f : Scalar) := ContDiffOn ℝ ∞ f U
abbrev SmoothF (U : Set Point) (f : Field) := ContDiffOn ℝ ∞ f U

theorem smooth_rate (ho : IsOpen U) (hu : SmoothF U u) (ha : SmoothS U A) :
    SmoothS U (rate u A) :=
  (ha.fderiv_of_isOpen ho (m := ∞) (by simp)).clm_apply hu

theorem bracket_rate (ho : IsOpen U) (hu : SmoothF U u) (hv : SmoothF U v)
    (ha : SmoothS U A) (hx : x ∈ U) :
    rate u (rate v A) x - rate v (rate u A) x =
      fderiv ℝ A x (along u v x - along v u x) := by
  have hm := ho.mem_nhds hx
  have df := ha.differentiableOn (by simp)
  have d := ((ha.fderiv_of_isOpen ho (m := ∞) (by simp)).differentiableOn
    (by simp) |>.differentiableAt hm).hasFDerivAt
  have e := second_derivative_symmetric_of_eventually_of_real
    (eventually_of_mem hm (fun y hy => (df.differentiableAt (ho.mem_nhds hy)).hasFDerivAt))
    d (u x) (v x)
  unfold rate along
  rw [(d.clm_apply ((hv.differentiableOn (by simp)).differentiableAt hm).hasFDerivAt).fderiv,
      (d.clm_apply ((hu.differentiableOn (by simp)).differentiableAt hm).hasFDerivAt).fderiv]
  simp [ContinuousLinearMap.flip_apply,e]

def pathD (x : Point) (u : Field) (t : ℝ) := x + t • u x
@[simp] theorem pathD_zero (x : Point) (u : Field) : pathD x u 0 = x := by simp [pathD]

theorem pathD_vel (x : Point) (u : Field) : HasDerivAt (pathD x u) (u x) 0 := by
  simpa only [one_smul] using ((hasDerivAt_id' (0:ℝ)).smul_const (u x)).const_add x

theorem rate_deriv (ha : DifferentiableAt ℝ A x) (u : Field) :
    HasDerivAt (A ∘ pathD x u) (rate u A x) 0 :=
  (show HasFDerivAt A (fderiv ℝ A x) (pathD x u 0) by simpa using ha.hasFDerivAt).comp_hasDerivAt
    0 (pathD_vel x u)

theorem read_rate (ho : IsOpen U) (hx : x ∈ U) (ha : SmoothS U A) (u : Field)
    {F : ℝ → ℝ} {d : ℝ} (hd : HasDerivAt F d 0)
    (he : ∀ t, pathD x u t ∈ U → A (pathD x u t) = F t) : rate u A x = d := by
  apply (rate_deriv ((ha.differentiableOn (by simp)).differentiableAt (ho.mem_nhds hx)) u).unique
  apply hd.congr_of_eventuallyEq
  exact eventually_of_mem ((pathD_vel x u).continuousAt.preimage_mem_nhds
    (ho.mem_nhds (by simpa : pathD x u 0 ∈ U))) he

structure System (U : Set Point) (u v : Field) (A B C K : Scalar) : Prop where
  ho : IsOpen U
  hu : SmoothF U u
  hv : SmoothF U v
  ha : SmoothS U A
  hb : SmoothS U B
  hc : SmoothS U C
  hk : DifferentiableOn ℝ K U
  nz : ∀ x ∈ U, K x ≠ 0
  ku : ∀ x ∈ U, rate u K x = 0
  kv : ∀ x ∈ U, rate v K x = 0
  bracket : ∀ x ∈ U, along u v x - along v u x = -A x • u x - B x • v x
  ua : ∀ x ∈ U, rate u A x = C x - A x*B x
  va : ∀ x ∈ U, rate v A x = A x*A x + K x
  ub : ∀ x ∈ U, rate u B x = -(B x*B x + K x)
  vb : ∀ x ∈ U, rate v B x = C x + A x*B x

variable (s : System U u v A B C K)
include s

theorem comm_scalar (hx : x ∈ U) {F : Scalar} (h : SmoothS U F) :
    rate u (rate v F) x - rate v (rate u F) x =
      -A x * rate u F x - B x * rate v F x := by
  rw [bracket_rate s.ho s.hu s.hv h hx,s.bracket x hx,map_sub,map_smul,map_smul]
  rfl

theorem third_rates (hx : x ∈ U) :
    rate u C x = -4*B x*C x + 2*A x*K x ∧ rate v C x = 4*A x*C x + 2*B x*K x := by
  have hm := s.ho.mem_nhds hx
  have da := rate_deriv ((s.ha.differentiableOn (by simp)).differentiableAt hm)
  have db := rate_deriv ((s.hb.differentiableOn (by simp)).differentiableAt hm)
  have dc := rate_deriv ((s.hc.differentiableOn (by simp)).differentiableAt hm)
  have dk := rate_deriv (s.hk.differentiableAt hm)
  have e := comm_scalar s hx s.ha
  have f := comm_scalar s hx s.hb
  rw [read_rate s.ho hx (smooth_rate s.ho s.hv s.ha) u
      (((da u).mul (da u)).add (dk u)) (fun _ ht => s.va _ ht),
    read_rate s.ho hx (smooth_rate s.ho s.hu s.ha) v
      ((dc v).sub ((da v).mul (db v))) (fun _ ht => s.ua _ ht)] at e
  rw [read_rate s.ho hx (smooth_rate s.ho s.hv s.hb) u
      ((dc u).add ((da u).mul (db u))) (fun _ ht => s.vb _ ht),
    read_rate s.ho hx (smooth_rate s.ho s.hu s.hb) v
      (((db v).mul (db v)).add (dk v)).neg (fun _ ht => s.ub _ ht)] at f
  simp only [Function.comp_apply,pathD_zero, s.ua x hx,s.va x hx,s.ub x hx,s.vb x hx,
    s.ku x hx,s.kv x hx] at e f
  constructor
  · linear_combination f
  linear_combination -e

theorem invariant_eq (hx : x ∈ U) :
    2*(C x*C x) + 2*K x*(A x*A x+B x*B x) - K x*K x = 0 := by
  have hm := s.ho.mem_nhds hx
  have da := rate_deriv ((s.ha.differentiableOn (by simp)).differentiableAt hm)
  have db := rate_deriv ((s.hb.differentiableOn (by simp)).differentiableAt hm)
  have dc := rate_deriv ((s.hc.differentiableOn (by simp)).differentiableAt hm)
  have dk := rate_deriv (s.hk.differentiableAt hm)
  have e := comm_scalar s hx s.hc
  rw [read_rate s.ho hx (smooth_rate s.ho s.hv s.hc) u
      ((((da u).const_mul 4).mul (dc u)).add (((db u).const_mul 2).mul (dk u)))
      (fun _ ht => (third_rates s ht).2),
    read_rate s.ho hx (smooth_rate s.ho s.hu s.hc) v
      ((((db v).const_mul (-4)).mul (dc v)).add (((da v).const_mul 2).mul (dk v)))
      (fun _ ht => (third_rates s ht).1)] at e
  simp only [Function.comp_apply,pathD_zero,s.ua x hx,s.va x hx,s.ub x hx,s.vb x hx,
    s.ku x hx,s.kv x hx,(third_rates s hx).1,(third_rates s hx).2] at e
  linear_combination e/4

theorem invariant_rate (hx : x ∈ U) (r : Field) (hr : rate r K x = 0) :
    C x * rate r C x + K x * (A x * rate r A x + B x * rate r B x) = 0 := by
  have hm := s.ho.mem_nhds hx
  have da := rate_deriv ((s.ha.differentiableOn (by simp)).differentiableAt hm) r
  have db := rate_deriv ((s.hb.differentiableOn (by simp)).differentiableAt hm) r
  have dc := rate_deriv ((s.hc.differentiableOn (by simp)).differentiableAt hm) r
  have dk := rate_deriv (s.hk.differentiableAt hm) r
  have h := (((dc.mul dc).const_mul 2).add
    ((dk.const_mul 2).mul ((da.mul da).add (db.mul db)))).sub (dk.mul dk)
  have e := read_rate s.ho hx (show SmoothS U (fun _ => 0) from contDiffOn_const)
    r h (fun _ ht => (invariant_eq s ht).symm)
  simp only [Function.comp_apply,pathD_zero,hr] at e
  rw [show rate r (fun _ => 0) x = 0 by simp [rate]] at e
  linear_combination -e/4

theorem zero_turn (hx : x ∈ U) : A x = 0 ∧ B x = 0 := by
  have e := invariant_rate s hx u (s.ku x hx)
  have f := invariant_rate s hx v (s.kv x hx)
  rw [s.ua x hx,s.ub x hx,(third_rates s hx).1] at e
  rw [s.va x hx,s.vb x hx,(third_rates s hx).2] at f
  have hk := s.nz x hx
  have prod : (A x^2+B x^2)*(4*C x^2 + K x*(A x^2+B x^2+K x)) = 0 := by
    linear_combination A x*f - B x*e
  have hz := Evans.Cartesian.signed_elimination hk
    (show 2*C x^2 + 2*K x*(A x^2+B x^2) - K x^2 = 0 by
      simpa only [pow_two] using invariant_eq s hx) prod
  constructor <;> nlinarith [sq_nonneg (A x),sq_nonneg (B x)]

theorem system_impossible (hx : x ∈ U) : False := by
  have hz : A =ᶠ[𝓝 x] fun _ => 0 :=
    eventually_of_mem (s.ho.mem_nhds hx) fun _ hy => (zero_turn s hy).1
  have e := s.va x hx
  simp [rate,hz.fderiv_eq,(zero_turn s hx).1] at e
  exact (s.nz x hx) e.symm

omit s
theorem smooth_along (ho : IsOpen U) (hu : SmoothF U u) (hv : SmoothF U v) :
    SmoothF U (along u v) :=
  (hv.fderiv_of_isOpen ho (m := ∞) (by simp)).clm_apply hu

def det (u v : Field) : Scalar := fun x => (u x).1*(v x).2 - (u x).2*(v x).1
def lie (u v : Field) : Field := along u v - along v u

structure Frame (U : Set Point) (u v : Field) : Prop where
  opened : IsOpen U
  left : SmoothF U u
  right : SmoothF U v
  basis : ∀ x ∈ U, det u v x ≠ 0

/-- Coefficients of minus the Lie bracket by Cramer's rule. -/
def alpha (u v : Field) : Scalar := fun x => -(det (lie u v) v x / det u v x)
def beta (u v : Field) : Scalar := fun x => -(det u (lie u v) x / det u v x)

theorem smooth_det (hu : SmoothF U u) (hv : SmoothF U v) : SmoothS U (det u v) :=
  (hu.fst.mul hv.snd).sub (hu.snd.mul hv.fst)

theorem smooth_coeffs (f : Frame U u v) :
    SmoothS U (alpha u v) ∧ SmoothS U (beta u v) := by
  have h : SmoothF U (lie u v) :=
    (smooth_along f.opened f.left f.right).sub (smooth_along f.opened f.right f.left)
  have d := smooth_det f.left f.right
  exact ⟨((smooth_det h f.right).div d f.basis).neg,((smooth_det f.left h).div d f.basis).neg⟩

theorem bracket_decomposition (f : Frame U u v) (hx : x ∈ U) :
    along u v x - along v u x = -alpha u v x • u x - beta u v x • v x := by
  change lie u v x = _
  have hn := f.basis x hx
  unfold det at hn
  ext <;> simp [alpha,beta,det] <;> field_simp <;> ring

/-- Components in the frame. The metric in these components is the identity. -/
abbrev Vec := Scalar × Scalar
def e₁ : Vec := (1,0)
def e₂ : Vec := (0,1)
def innerF (a b : Vec) : Scalar := a.1*b.1 + a.2*b.2
def liftF (u v : Field) (a : Vec) : Field := fun x => a.1 x • u x + a.2 x • v x
def direction (u v : Field) (r : Vec) (g : Scalar) : Scalar :=
  r.1 * rate u g + r.2 * rate v g

theorem actual_direction (u v : Field) (r : Vec) (g : Scalar) :
    direction u v r g = rate (liftF u v r) g := by
  funext y
  simp [direction,rate,liftF]

def structureCoeffs (u v : Field) : Vec := (-alpha u v,-beta u v)
theorem actual_bracket (f : Frame U u v) (hx : x ∈ U) :
    liftF u v (structureCoeffs u v) x = lie u v x := by
  simp [liftF,structureCoeffs,lie,bracket_decomposition f hx,sub_eq_add_neg,neg_smul]

def omega (u v : Field) (r : Vec) : Scalar :=
  r.1 * alpha u v + r.2 * beta u v
def nabla (u v : Field) (r z : Vec) : Vec :=
  (direction u v r z.1 - omega u v r*z.2, direction u v r z.2 + omega u v r*z.1)

@[simp] theorem rate_one (r : Field) : rate r 1 = 0 := by
  funext y
  change fderiv ℝ (fun _ : Point => (1:ℝ)) y (r y) = 0
  simp

@[simp] theorem rate_zero (r : Field) : rate r 0 = 0 := by
  funext y
  change fderiv ℝ (fun _ : Point => (0:ℝ)) y (r y) = 0
  simp

theorem torsion_free (u v : Field) :
    nabla u v e₁ e₂ - nabla u v e₂ e₁ = structureCoeffs u v := by
  simp [nabla,e₁,e₂,structureCoeffs,direction,omega]

theorem metric_compatible (u v : Field) (r z w : Vec)
    (a : DifferentiableAt ℝ z.1 x) (b : DifferentiableAt ℝ z.2 x)
    (c : DifferentiableAt ℝ w.1 x) (d : DifferentiableAt ℝ w.2 x) :
    direction u v r (innerF z w) x =
      innerF (nabla u v r z) w x + innerF z (nabla u v r w) x := by
  simp only [nabla,innerF,actual_direction,rate,Pi.add_apply,Pi.mul_apply,Pi.sub_apply]
  rw [fderiv_add (a.mul c) (b.mul d),fderiv_mul a c,fderiv_mul b d]
  simp
  ring

/-- Curvature convention R(X,Y)Z = [∇X,∇Y]Z − ∇[X,Y]Z. -/
def curvature (u v : Field) (z : Vec) : Vec :=
  nabla u v e₁ (nabla u v e₂ z) - nabla u v e₂ (nabla u v e₁ z) -
    nabla u v (structureCoeffs u v) z
def gaussian (u v : Field) := innerF (curvature u v e₂) e₁

theorem gaussian_formula (u v : Field) (x : Point) :
    gaussian u v x = -rate u (beta u v) x + rate v (alpha u v) x -
      (alpha u v x)^2 - (beta u v x)^2 := by
  have neg (r : Field) (a : Scalar) : rate r (-a) = -rate r a := by
    funext y
    simp [rate,fderiv_neg]
  simp [gaussian,innerF,curvature,nabla,omega,structureCoeffs,direction,e₁,e₂,neg]
  ring

/-- A symmetric stress is represented by its endomorphism in the orthonormal frame. -/
abbrev Stress := Vec → Vec
def difference : Stress := fun z => (z.1,-z.2)
def mixed : Stress := fun z => (z.2,z.1)
def covStress (u v : Field) (T : Stress) (r z : Vec) :=
  nabla u v r (T z) - T (nabla u v r z)
def divergence (u v : Field) (T : Stress) :=
  covStress u v T e₁ e₁ + covStress u v T e₂ e₂

/-- Exterior derivative of the metric dual evaluated on the frame. -/
def exterior (u v : Field) (z : Vec) : Scalar :=
  rate u (innerF z e₂) - rate v (innerF z e₁) - innerF z (structureCoeffs u v)
def Closed (U : Set Point) (u v : Field) (T : Stress) :=
  ∀ x ∈ U, exterior u v (divergence u v T) x = 0

theorem difference_force (u v : Field) :
    divergence u v difference = ((2:ℝ) • beta u v, (2:ℝ) • alpha u v) := by
  have neg : rate v (-1) = 0 := by
    funext y
    simp [rate, fderiv_neg,show (1 : Scalar) = fun _ => 1 by rfl]
  ext y <;> simp [divergence,covStress,difference,nabla,e₁,e₂,direction,omega,neg] <;> ring

theorem mixed_force (u v : Field) :
    divergence u v mixed = ((-2:ℝ) • alpha u v, (2:ℝ) • beta u v) := by
  ext y <;> simp [divergence,covStress,mixed,nabla,e₁,e₂,direction,omega] <;> ring

end
end Evans.Surface

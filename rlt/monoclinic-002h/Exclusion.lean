import Surfaces
import Mathlib.LinearAlgebra.Matrix.SemiringInverse

namespace Evans.Cartesian
noncomputable section
open Filter Set
open scoped Topology ContDiff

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
  pos : ∀ x ∈ U, 0 < K x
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
  have hk := s.pos x hx
  have prod : (A x^2+B x^2)*(4*C x^2 + K x*(A x^2+B x^2+K x)) = 0 := by
    linear_combination A x*f - B x*e
  have hz := (mul_eq_zero.mp prod).resolve_right (by positivity)
  constructor <;> nlinarith [sq_nonneg (A x),sq_nonneg (B x)]

theorem system_impossible (hx : x ∈ U) : False := by
  have hz : A =ᶠ[𝓝 x] fun _ => 0 :=
    eventually_of_mem (s.ho.mem_nhds hx) fun _ hy => (zero_turn s hy).1
  have e := s.va x hx
  simp [rate,hz.fderiv_eq,(zero_turn s hx).1] at e
  exact (s.pos x hx).ne e

omit s
theorem smooth_along (ho : IsOpen U) (hu : SmoothF U u) (hv : SmoothF U v) :
    SmoothF U (along u v) :=
  (hv.fderiv_of_isOpen ho (m := ∞) (by simp)).clm_apply hu

theorem smooth_work (hu : SmoothF U u) : ContDiffOn ℝ ∞ (work u) U := by
  unfold work
  simp [Fin.sum_univ_succ]
  have d (i : Axis) := ((ContinuousLinearMap.proj i : Covector).contDiff.comp_contDiffOn hu)
  exact ((d 0).smul contDiffOn_const).add
    (((d 1).smul contDiffOn_const).add ((d 2).smul contDiffOn_const))

theorem work_direction (hp : DifferentiableAt ℝ u x) (r q : Field) :
    fderiv ℝ (work u) x (r x) (q x) = work q x (along r u x) := by
  have aux (i : Axis) : fderiv ℝ (work u) x (r x) (axis i) = along r u x i := by
    have d := (work_diff hp).hasFDerivAt.clm_apply (hasFDerivAt_const (𝕜 := ℝ) (axis i) x)
    have de := d.unique (((ContinuousLinearMap.proj i : Covector).hasFDerivAt.comp x hp.hasFDerivAt).congr_of_eventuallyEq
      (Eventually.of_forall fun y => work_axis u y i))
    simpa [along,ContinuousLinearMap.flip_apply] using DFunLike.congr_fun de (r x)
  have eq := congrArg (fderiv ℝ (work u) x (r x)) (expand_point (q x))
  simpa only [map_sum,map_smul,aux, work,ContinuousLinearMap.sum_apply,
    ContinuousLinearMap.smul_apply,ContinuousLinearMap.proj_apply] using eq.symm

theorem pairing (hp : DifferentiableAt ℝ u x) (hq : DifferentiableAt ℝ v x) (r : Field) :
    rate r (fun z => work u z (v z)) x =
      work u x (along r v x) + work v x (along r u x) := by
  unfold rate
  rw [((work_diff hp).hasFDerivAt.clm_apply hq.hasFDerivAt).fderiv]
  simp only [ContinuousLinearMap.add_apply,ContinuousLinearMap.comp_apply,
    ContinuousLinearMap.flip_apply,work_direction hp r v]
  rfl

theorem closed_pair {F : Field} (hu : DifferentiableAt ℝ u x) (hv : DifferentiableAt ℝ v x)
    (hf : DifferentiableAt ℝ F x) (hz : curl F x = 0) :
    rate u (fun z => work F z (v z)) x - rate v (fun z => work F z (u z)) x =
      work F x (along u v x - along v u x) := by
  have e := (curl_iff_symm (work_diff hf)).mp hz (u x) (v x)
  rw [work_direction hf u v,work_direction hf v u] at e
  rw [pairing hf hv,pairing hf hu,e,map_sub]
  ring

theorem cart_advect (hv : DifferentiableAt ℝ v x) (u : Field) :
    advect u v x = along u v x := by
  funext i
  have e := congrArg (fun z => fderiv ℝ v x z i) (expand_point (u x))
  simp only [map_sum,map_smul,Finset.sum_apply,Pi.smul_apply,smul_eq_mul,
    derivative_entry hv] at e
  exact e

variable {k : Scalar}
structure Round (U : Set Point) (u v n : Field) (k : Scalar) : Prop where
  st : Straight U u v n
  su : SmoothF U u
  sv : SmoothF U v
  dk : DifferentiableOn ℝ k U
  nonzero : ∀ y ∈ U, k y ≠ 0
  frame : ∀ y ∈ U, Principal n y (u y) (v y) (k y) (k y)
  uv : ∀ y ∈ U, work u y (v y) = 0
  nu : ∀ y ∈ U, work n y (u y) = 0
  nv : ∀ y ∈ U, work n y (v y) = 0

def turn (u v r : Field) : Scalar := fun z => work v z (along r u z)
variable (f : Round U u v n k)
include f

theorem frame_rates (hx : x ∈ U) :
    along u u x = turn u v u x • v x + k x • n x ∧
    along u v x = -turn u v u x • u x ∧
    along v u x = turn u v v x • v x ∧
    along v v x = -turn u v v x • u x + k x • n x := by
  have du := f.su.differentiableOn (by simp)
  have dv := f.sv.differentiableOn (by simp)
  have uu (r : Field) : work u x (along r u x) = 0 := by
    have h := metric_rule f.st.opened hx du du (c := 1)
      (fun z hz => (work_self _ _).trans (f.frame z hz).first) r
    linarith
  have vv (r : Field) : work v x (along r v x) = 0 := by
    have h := metric_rule f.st.opened hx dv dv (c := 1)
      (fun z hz => (work_self _ _).trans (f.frame z hz).second) r
    linarith
  have uv (r : Field) : work u x (along r v x) = -turn u v r x :=
    eq_neg_of_add_eq_zero_left ((add_comm _ _).trans (metric_rule f.st.opened hx du dv f.uv r))
  have h1 := metric_rule f.st.opened hx f.st.regular du f.nu u
  have h2 := metric_rule f.st.opened hx f.st.regular dv f.nv u
  have h3 := metric_rule f.st.opened hx f.st.regular du f.nu v
  have h4 := metric_rule f.st.opened hx f.st.regular dv f.nv v
  have fr := f.frame x hx
  simp only [show along u n x = _ from fr.left,show along v n x = _ from fr.right,
    map_smul,work_swap v u,f.uv x hx,work_self,fr.first,fr.second,smul_eq_mul] at h1 h2 h3 h4
  have e := resolve_vector (p := u) (q := v) (a := k) (b := k) fr
  refine ⟨?_,?_,?_,?_⟩
  all_goals
    first | apply (e (along u u x)).trans | apply (e (along u v x)).trans |
      apply (e (along v u x)).trans | apply (e (along v v x)).trans
    simp only [uu,vv,uv,show work n x (along u u x) = k x by linarith,
      show work n x (along u v x) = 0 by linarith,show work n x (along v u x) = 0 by linarith,
      show work n x (along v v x) = k x by linarith,zero_smul,zero_add,add_zero]
    <;> rfl

omit f in
theorem frame_div {w : Field} (fr : Principal n x (u x) (v x) (k x) (k x))
    (dw : DifferentiableAt ℝ w x) :
    divV w x = work u x (along u w x) + work v x (along v w x) + work n x (along n w x) := by
  simp only [divV,work,ContinuousLinearMap.sum_apply,ContinuousLinearMap.smul_apply,
    ContinuousLinearMap.proj_apply, ← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro i _
  rw [← derivative_entry dw,fr.resolve,map_add,map_add,map_smul,map_smul,map_smul]
  rfl

theorem forces (hx : x ∈ U) :
    divT (dyad u) x = turn u v u x • v x + k x • n x + turn u v v x • u x ∧
    divT (mixed u v) x = (2*turn u v v x) • v x + (-2*turn u v u x) • u x := by
  have hm := f.st.opened.mem_nhds hx
  have du := f.su.differentiableOn (by simp)
  have dv := f.sv.differentiableOn (by simp)
  have hu := du.differentiableAt hm
  have hv := dv.differentiableAt hm
  have h1 := metric_rule f.st.opened hx f.st.regular du f.nu n
  have h2 := metric_rule f.st.opened hx f.st.regular dv f.nv n
  have nn : along n n x = 0 := straight_derivative (f.st.regular.differentiableAt hm)
    (f.st.straight x hx)
  rw [nn,map_zero,zero_add] at h1 h2
  obtain ⟨uu,uv,vu,vv⟩ := frame_rates f hx
  have fr := f.frame x hx
  have d1 := frame_div (u := u) (v := v) (k := k) fr hu
  have d2 := frame_div (u := u) (v := v) (k := k) fr hv
  simp only [uu,uv,vu,vv,h1,h2,map_add,map_smul,work_swap v u,work_swap u n,work_swap v n,
    f.nu x hx,f.nv x hx,f.uv x hx,work_self,fr.first,fr.second,smul_eq_mul,
    mul_zero,mul_one,zero_add,add_zero] at d1 d2
  constructor
  · rw [(dyad_force hu).2,cart_advect hu,uu,d1]
  rw [(mixed_force (partials_of_differentiableAt hu) (partials_of_differentiableAt hv)).2,
    cart_advect hu,cart_advect hv,uv,vu,d1,d2]
  funext i
  simp
  ring

theorem intrinsic (hx : x ∈ U) :
    rate u (turn u v v) x - rate v (turn u v u) x =
      -(turn u v u x)^2 - (turn u v v x)^2 - (k x)^2 := by
  have hm := f.st.opened.mem_nhds hx
  have du := f.su.differentiableOn (by simp)
  have dv := f.sv.differentiableOn (by simp)
  have e := commutation f.st.opened hx du
    ((f.su.fderiv_of_isOpen f.st.opened (m := ∞) (by simp)).differentiableOn (by simp)) du dv
  obtain ⟨uu,uv,vu,vv⟩ := frame_rates f hx
  rw [uv,vu,map_sub,map_smul,map_smul] at e
  change along u (along v u) x - along v (along u u) x =
    _ • along u u x - _ • along v u x at e
  have h := congrArg (work v x) e
  unfold turn at *
  rw [pairing (dv.differentiableAt hm)
      (((smooth_along f.st.opened f.sv f.su).differentiableOn (by simp)).differentiableAt hm),
    pairing (dv.differentiableAt hm)
      (((smooth_along f.st.opened f.su f.su).differentiableOn (by simp)).differentiableAt hm),
    work_swap (along v u) (along u v),work_swap (along u u) (along v v)]
  have ev : work (along u v) x (along v u x) = 0 := by
    rw [vu,map_smul,work_swap (along u v) v,uv,map_smul,work_swap v u,f.uv x hx,smul_zero,smul_zero]
  have eu : work (along v v) x (along u u x) = k x ^ 2 := by
    rw [uu,map_add,map_smul,map_smul,work_swap (along v v) v, work_swap (along v v) n,vv]
    simp [map_smul,work_swap v u,work_swap v n,f.uv x hx,f.nu x hx,f.nv x hx,
      work_self,f.st.unit x hx,pow_two]
  rw [ev,eu]
  simp only [map_sub,map_smul,smul_eq_mul] at h
  linear_combination h

theorem turns_smooth (r : Field) (hr : SmoothF U r) : SmoothS U (turn u v r) :=
  (smooth_work f.sv).clm_apply (smooth_along f.st.opened hr f.su)

theorem projected_closed {F : Field} (hx : x ∈ U) (hd : DifferentiableOn ℝ F U)
    (hz : ClosedOn U F) (ha : SmoothS U A) (hb : SmoothS U B) (c d : ℝ)
    (h1 : ∀ y ∈ U, work v y (F y) = c*A y)
    (h2 : ∀ y ∈ U, work u y (F y) = d*B y) :
    c*rate u A x - d*rate v B x =
      -turn u v u x * (d*B x) - turn u v v x * (c*A x) := by
  have hm := f.st.opened.mem_nhds hx
  have e := closed_pair ((f.su.differentiableOn (by simp)).differentiableAt hm)
    ((f.sv.differentiableOn (by simp)).differentiableAt hm) (hd.differentiableAt hm) (hz x hx)
  have aux {r : Field} {G : Scalar} (hg : SmoothS U G) (m : ℝ)
      (hh : ∀ y ∈ U, work r y (F y) = m*G y) (z : Field) :
      rate z (fun y => work F y (r y)) x = m*rate z G x := by
    have eq : (fun y => work F y (r y)) =ᶠ[𝓝 x] (fun y => m • G y) :=
      eventually_of_mem hm (fun y hy => (work_swap F r y).trans (hh _ hy))
    unfold rate
    rw [eq.fderiv_eq,(((hg.differentiableOn (by simp)).differentiableAt hm).hasFDerivAt.const_smul m).fderiv]
    rfl
  obtain ⟨_,uv,vu,_⟩ := frame_rates f hx
  rw [aux ha c h1,aux hb d h2,uv,vu,map_sub,map_smul,map_smul,work_swap F u,
    work_swap F v,h1 _ hx,h2 _ hx] at e
  exact e

theorem balance_rates (hx : x ∈ U) :
    rate u (turn u v u) x - rate v (turn u v v) x = -2*turn u v u x*turn u v v x ∧
    rate u (turn u v v) x + rate v (turn u v u) x = (turn u v u x)^2-(turn u v v x)^2 := by
  have ha := turns_smooth f u f.su
  have hb := turns_smooth f v f.sv
  have da := ha.differentiableOn (by simp)
  have db := hb.differentiableOn (by simp)
  have du := f.su.differentiableOn (by simp)
  have dv := f.sv.differentiableOn (by simp)
  have h1 : DifferentiableOn ℝ (divT (dyad u)) U :=
    (((da.smul dv).add (f.dk.smul f.st.regular)).add (db.smul du)).congr
      (fun _ hy => (forces f hy).1)
  have h2 : DifferentiableOn ℝ (divT (mixed u v)) U :=
    (((db.const_mul 2).smul dv).add ((da.const_mul (-2)).smul du)).congr
      (fun _ hy => (forces f hy).2)
  constructor
  · have e := projected_closed f hx h1 f.st.tests.1.2 ha hb 1 1 (by
      intro y hy
      simp [show divT (dyad u) y = _ from (forces f hy).1,work_self,(f.frame y hy).second,
        work_swap v u,work_swap v n,f.uv y hy,f.nv y hy]) (by
      intro y hy
      simp [show divT (dyad u) y = _ from (forces f hy).1,work_self,(f.frame y hy).first,
        work_swap u n,f.uv y hy,f.nu y hy])
    linear_combination e
  have e := projected_closed f hx h2 f.st.tests.2.2.2 hb ha 2 (-2) (by
    intro y hy
    simp [(forces f hy).2,work_self,(f.frame y hy).second,work_swap v u,f.uv y hy]) (by
    intro y hy
    simp [(forces f hy).2,work_self,(f.frame y hy).first,f.uv y hy])
  linear_combination e/2

def halfSquare (k : Scalar) : Scalar := fun x => k x*k x/2

theorem curvature_rate (hx : x ∈ U) (r : Field) (hr : work n x (r x) = 0) :
    rate r (halfSquare k) x = 0 := by
  have hm := f.st.opened.mem_nhds hx
  have eq : divV n =ᶠ[𝓝 x] fun y => -(k y+k y) := by
    filter_upwards [hm] with y hy
    exact principal_trace (f.st.regular.differentiableAt (f.st.opened.mem_nhds hy))
      (f.st.straight _ hy) (f.frame _ hy)
  have d := (f.dk.differentiableAt hm).hasFDerivAt
  have h := tangent_zero f.st hx _ hr
  rw [eq.fderiv_eq,(d.add d).neg.fderiv] at h
  simp only [ContinuousLinearMap.neg_apply,ContinuousLinearMap.add_apply] at h
  have z : rate r k x = 0 := by unfold rate; linarith
  have dr := rate_deriv (f.dk.differentiableAt hm) r
  have ds : DifferentiableAt ℝ (halfSquare k) x :=
    by simpa only [halfSquare,div_eq_mul_inv] using ((f.dk.differentiableAt hm).mul (f.dk.differentiableAt hm)).mul_const ((2:ℝ)⁻¹)
  have e := (rate_deriv ds r).unique ((dr.mul dr).div_const 2)
  simpa [z] using e

theorem no_round (hx : x ∈ U) : False := by
  let P := turn u v u
  let Q := turn u v v
  let R := fun y => rate u P y + P y*Q y
  have hp : SmoothS U P := turns_smooth f u f.su
  have hq : SmoothS U Q := turns_smooth f v f.sv
  have hr : SmoothS U R := (smooth_rate f.st.opened f.su hp).add (hp.mul hq)
  suffices System U u v P Q R (halfSquare k) from system_impossible this hx
  refine ⟨f.st.opened,f.su,f.sv,hp,hq,hr,(by simpa only [halfSquare,div_eq_mul_inv] using (f.dk.mul f.dk).mul_const ((2:ℝ)⁻¹)),?_,
    fun y hy => curvature_rate f hy u (f.nu y hy),
    fun y hy => curvature_rate f hy v (f.nv y hy),?_,?_,?_,?_,?_⟩
  · intro y hy
    exact div_pos (mul_self_pos.mpr (f.nonzero y hy)) (by norm_num)
  · intro y hy
    rw [(frame_rates f hy).2.1,(frame_rates f hy).2.2.1]
  · intro y _
    simp [R]
  · intro y hy
    unfold P halfSquare
    linear_combination ((balance_rates f hy).2 - intrinsic f hy)/2
  · intro y hy
    unfold Q halfSquare
    linear_combination ((balance_rates f hy).2 + intrinsic f hy)/2
  intro y hy
  unfold R P Q
  linear_combination -(balance_rates f hy).1

omit f

theorem orthogonal_marks (h : CompleteOn U u v n) (hx : x ∈ U) :
    dot3 (u x) (u x) = 1 ∧ dot3 (v x) (v x) = 1 ∧
    work u x (v x) = 0 ∧ work n x (u x) = 0 ∧ work n x (v x) = 0 := by
  let M : Matrix Axis Axis ℝ := Matrix.of fun (i j : Axis) =>
    if i = 0 then u x j else if i = 1 then v x j else n x j
  have he : M.transpose * M = 1 := by
    ext i j
    simp [Matrix.mul_apply,Fin.sum_univ_succ,M,Matrix.one_apply,← add_assoc]
    exact h x hx i j
  have eq := Matrix.mul_eq_one_comm.mp he
  have d (i j : Axis) := congrFun (congrFun eq i) j
  refine ⟨?_,?_,?_,?_,?_⟩
  · simpa [Matrix.mul_apply,M,dot3] using d 0 0
  · simpa [Matrix.mul_apply,M,dot3] using d 1 1
  · simpa [Matrix.mul_apply,M,work,ContinuousLinearMap.sum_apply] using d 0 1
  · simpa [Matrix.mul_apply,M,work,ContinuousLinearMap.sum_apply] using d 2 0
  · simpa [Matrix.mul_apply,M,work,ContinuousLinearMap.sum_apply] using d 2 1

variable {p q : Field} {a b : Scalar}

theorem marked_principal (g : Geometry U u v n p q a b) (hx : x ∈ U) (he : a x = b x) :
    Principal n x (u x) (v x) (a x) (a x) := by
  obtain ⟨hu,hv,_,h1,h2⟩ := orthogonal_marks g.straight.frame hx
  have e (w : Point) (hw : work n x w = 0) : fderiv ℝ n x w = -a x • w := by
    have pr := g.chart.principal _ hx
    rw [tangent_split g hx w hw,map_add,map_smul,map_smul,pr.left,pr.right,← he,
      smul_add,smul_comm _ (-a x),smul_comm _ (-a x)]
  refine ⟨hu,hv,?_,e _ h1,e _ h2⟩
  intro i
  funext j
  simpa [axis,Pi.single_apply,dyad,outer,eq_comm] using (g.straight.frame x hx i j).symm

theorem zero_product (g : Geometry U u v n p q a b) (su : SmoothF U u) (sv : SmoothF U v)
    (hx : x ∈ U) : a x * b x = 0 := by
  by_contra nz
  have hm := g.chart.opened.mem_nhds hx
  have ne := ((g.chart.da.differentiableAt hm).continuousAt.mul
    (g.chart.db.differentiableAt hm).continuousAt).eventually_ne nz
  obtain ⟨V,i,ho,hv⟩ := mem_nhds_iff.mp (inter_mem hm ne)
  have sub : V ⊆ U := fun _ hy => (i hy).1
  have pos (y) (hy : y ∈ V) : a y ≠ 0 ∧ b y ≠ 0 :=
    ⟨left_ne_zero_of_mul (i hy).2,right_ne_zero_of_mul (i hy).2⟩
  have eq (y) (hy : y ∈ V) : a y = b y := by
    obtain ⟨h1,h2⟩ := pos y hy
    rcases alternatives g (sub hy) with h|h|h|h
    · exact (h1 h.1).elim
    · exact h.1
    · exact (h1 h.1).elim
    exact (h2 h.2).elim
  have ort (y) (hy : y ∈ V) := orthogonal_marks g.straight.frame (sub hy)
  exact no_round (show Round V u v n a from
    ⟨straight_restrict g.straight ho sub,su.mono sub,sv.mono sub,g.chart.da.mono sub,
     fun y hy => (pos y hy).1, fun y hy => marked_principal g (sub hy) (eq y hy),
     fun y hy => (ort y hy).2.2.1, fun y hy => (ort y hy).2.2.2.1,
     fun y hy => (ort y hy).2.2.2.2⟩) hv

theorem plane_or_cylinder (g : Geometry U u v n p q a b) (su : SmoothF U u) (sv : SmoothF U v)
    (hx : x ∈ U) :
    (∃ m c, dot3 m m = 1 ∧ leaf U n x ⊆ plane m c) ∨
    (∃ d c R, dot3 d d = 1 ∧ 0 < R ∧ leaf U n x ⊆ tube d c R) := by
  rcases alternatives g hx with ⟨ha,hb⟩|⟨he,hk⟩|⟨ha,hb⟩|⟨ha,hb⟩
  · exact Or.inl ⟨n x,x,g.straight.unit x hx,plane_leaf g ha hb⟩
  · have hz := zero_product g su sv hx
    rw [← he] at hz
    exact (mul_ne_zero hk hk hz).elim
  · have ax := first_axis g hx ha hb
    exact Or.inr ⟨_,_,_,ax.unit,abs_pos.mpr (inv_ne_zero hb),cylinder_leaf g ax⟩
  have ax := second_axis g hx ha hb
  exact Or.inr ⟨_,_,_,ax.unit,abs_pos.mpr (inv_ne_zero ha),cylinder_leaf g ax⟩

variable {ρ : Scalar} {center : Point}

theorem radial_shape (ho : IsOpen U) (hx : x ∈ U) (dn : DifferentiableOn ℝ n U)
    (dr : DifferentiableOn ℝ ρ U) (nz : ρ x ≠ 0)
    (unit : ∀ z ∈ U, dot3 (n z) (n z) = 1)
    (rad : ∀ z ∈ U, ρ z • n z = z - center) (r : Field) :
    along r n x = (ρ x)⁻¹ • (r x - work n x (r x) • n x) := by
  have hm := ho.mem_nhds hx
  have h := (dr.differentiableAt hm).hasFDerivAt.smul (dn.differentiableAt hm).hasFDerivAt
  have e := h.unique (((hasFDerivAt_id (𝕜 := ℝ) x).sub_const center).congr_of_eventuallyEq
    (eventually_of_mem hm rad))
  have eq := DFunLike.congr_fun e (r x)
  simp only [ContinuousLinearMap.add_apply, ContinuousLinearMap.smul_apply,
    ContinuousLinearMap.smulRight_apply,ContinuousLinearMap.id_apply] at eq
  have d := metric_rule ho hx dn dn (c := 1)
    (fun z hz => (work_self n z).trans (unit z hz)) r
  have z : work n x (fderiv ℝ n x (r x)) = 0 := by unfold along at d; linarith
  have w := congrArg (work n x) eq
  simp only [map_add,map_smul,z,work_self,unit x hx,smul_eq_mul,mul_zero,mul_one,
    zero_add,add_zero] at w
  rw [w] at eq
  conv_rhs => arg 2; lhs; rw [← eq]
  simp [along,nz]

theorem radial_exclusion (ho : IsOpen U) (hx : x ∈ U)
    (su : SmoothF U u) (sv : SmoothF U v) (dn : DifferentiableOn ℝ n U)
    (dr : DifferentiableOn ℝ ρ U) (nz : ∀ z ∈ U, ρ z ≠ 0)
    (unit : ∀ z ∈ U, dot3 (n z) (n z) = 1)
    (rad : ∀ z ∈ U, ρ z • n z = z - center)
    (fr : CompleteOn U u v n) : ¬ BasisTests U u v := by
  intro ht
  let L : Scalar := fun z => -(ρ z)⁻¹
  have dl : DifferentiableOn ℝ L U := (dr.inv nz).neg
  have ort (z) (hz : z ∈ U) := orthogonal_marks fr hz
  have principal (z) (hz : z ∈ U) : Principal n z (u z) (v z) (L z) (L z) := by
    obtain ⟨hu,hv,_,h1,h2⟩ := ort z hz
    refine ⟨hu,hv,?_,?_,?_⟩
    · intro i
      funext j
      simpa [axis,Pi.single_apply,dyad,outer,eq_comm] using (fr z hz i j).symm
    · simpa [along,L,h1] using radial_shape ho hz dn dr (nz z hz) unit rad u
    simpa [along,L,h2] using radial_shape ho hz dn dr (nz z hz) unit rad v
  have hs (z) (hz : z ∈ U) : advect n n z = 0 := by
    rw [cart_advect (dn.differentiableAt (ho.mem_nhds hz)),
      radial_shape ho hz dn dr (nz z hz) unit rad n,work_self,unit z hz,one_smul,
      sub_self,smul_zero]
  have dh : DifferentiableOn ℝ (divV n) U :=
    (dl.add dl).neg.congr (fun z hz => principal_trace (dn.differentiableAt
      (ho.mem_nhds hz)) (hs z hz) (principal z hz))
  exact no_round (show Round U u v n L from
    ⟨⟨ho,fr,ht,dn,unit,hs,dh⟩,su,sv,dl,fun z hz => neg_ne_zero.mpr (inv_ne_zero (nz z hz)),
      principal,fun z hz => (ort z hz).2.2.1,fun z hz => (ort z hz).2.2.2.1,
      fun z hz => (ort z hz).2.2.2.2⟩) hx

def LocalPressure (U : Set Point) (T : Tensor) :=
  ∀ x ∈ U, ∃ V : Set Point, IsOpen V ∧ x ∈ V ∧ V ⊆ U ∧ ∃ p, PressureOn V (divT T) p

theorem smooth_partial (ho : IsOpen U) (ha : SmoothS U A) (j : Axis) :
    SmoothS U (partialD j A) := by
  have hd := (ha.fderiv_of_isOpen ho (m := ∞) (by simp)).clm_apply
    (show ContDiffOn ℝ ∞ (fun _ : Point => axis j) U from contDiffOn_const)
  apply hd.congr
  intro z hz
  exact HasDerivAt.deriv (partial_of_fderiv
    ((ha.differentiableOn (by simp)).differentiableAt (ho.mem_nhds hz)).hasFDerivAt j)

theorem pressure_dyad_test (ho : IsOpen U) (su : SmoothF U u)
    (hp : LocalPressure U (dyad u)) : Test U (dyad u) := by
  have entry (i : Axis) : SmoothS U (fun y => u y i) :=
    (ContinuousLinearMap.proj i : Covector).contDiff.comp_contDiffOn su
  have d (i j : Axis) := smooth_partial ho ((entry i).mul (entry j)) j
  have hd : SmoothF U (divT (dyad u)) := by
    apply contDiffOn_pi.mpr
    intro i
    simp [divT,Fin.sum_univ_succ]
    exact (d i 0).add ((d i 1).add (d i 2))
  constructor
  · intro z hz
    have hm := ho.mem_nhds hz
    exact ⟨⟨(dyad_force ((su.differentiableOn (by simp)).differentiableAt hm)).1,rfl⟩,
      partials_of_differentiableAt ((hd.differentiableOn (by simp)).differentiableAt hm)⟩
  intro z hz
  obtain ⟨V,hv,hm,sub,p,h⟩ := hp z hz
  exact pressure_closed hv (((smooth_work hd).differentiableOn (by simp)).mono sub) h z hm

theorem spherical_pressure_exclusion (ho : IsOpen U) (hx : x ∈ U)
    (su : SmoothF U u) (sv : SmoothF U v) (dn : DifferentiableOn ℝ n U)
    (dr : DifferentiableOn ℝ ρ U) (nz : ∀ z ∈ U, ρ z ≠ 0)
    (unit : ∀ z ∈ U, dot3 (n z) (n z) = 1)
    (rad : ∀ z ∈ U, ρ z • n z = z - center)
    (fr : CompleteOn U u v n) :
    ¬ (LocalPressure U (dyad u) ∧ LocalPressure U (dyad v) ∧ LocalPressure U (dyad (u+v))) := by
  rintro ⟨hu,hv,hd⟩
  apply radial_exclusion ho hx su sv dn dr nz unit rad fr
  exact (triple_basis ho).mp ⟨pressure_dyad_test ho su hu,pressure_dyad_test ho sv hv,
    pressure_dyad_test ho (su.add sv) hd⟩

theorem flat_control : BasisTests Set.univ firstAxis (fun _ => xy 0 1) ∧
    ∀ x : Point, Principal vertical x (firstAxis x) (xy 0 1) 0 0 := by
  refine ⟨plane_straight.tests,fun z => ?_⟩
  have h := plane_straight.frame
  obtain ⟨hu,hv,_⟩ := orthogonal_marks h (mem_univ z)
  have e : fderiv ℝ vertical z = 0 :=
    (hasFDerivAt_const (𝕜 := ℝ) (xyz 0 0 1) z).fderiv
  refine ⟨hu,hv,?_,by simp [e],by simp [e]⟩
  intro i
  funext j
  simpa [axis,Pi.single_apply,dyad,outer,eq_comm,vertical] using (h z (mem_univ z) i j).symm

end
end Evans.Cartesian

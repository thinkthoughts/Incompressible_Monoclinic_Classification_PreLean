import Rigidity

namespace Evans.Cartesian
noncomputable section
open Filter Set
open scoped Topology

def along (p f : Field) : Field := fun x => fderiv ℝ f x (p x)
def rate (p : Field) (a : Scalar) : Scalar := fun x => fderiv ℝ a x (p x)

variable {U : Set Point} {p q n u v : Field} {a b : Scalar} {x : Point}

/-- All fields extend to an open Cartesian neighborhood. -/
structure Chart (U : Set Point) (p q n : Field) (a b : Scalar) : Prop where
  opened : IsOpen U
  dp : DifferentiableOn ℝ p U
  dq : DifferentiableOn ℝ q U
  dn : DifferentiableOn ℝ n U
  ddp : DifferentiableOn ℝ (fderiv ℝ p) U
  ddn : DifferentiableOn ℝ (fderiv ℝ n) U
  da : DifferentiableOn ℝ a U
  db : DifferentiableOn ℝ b U
  principal : ∀ y ∈ U, Principal n y (p y) (q y) (a y) (b y)
  pq : ∀ y ∈ U, work p y (q y) = 0
  np : ∀ y ∈ U, work n y (p y) = 0
  nq : ∀ y ∈ U, work n y (q y) = 0
  unit : ∀ y ∈ U, work n y (n y) = 1

theorem work_swap (p q : Field) (x : Point) : work p x (q x) = work q x (p x) := by
  simp [work, ContinuousLinearMap.sum_apply, mul_comm]

theorem metric_rule (ho : IsOpen U) (hx : x ∈ U) (dp : DifferentiableOn ℝ p U)
    (dq : DifferentiableOn ℝ q U) {c : ℝ} (he : ∀ y ∈ U, work p y (q y) = c)
    (r : Field) : work q x (along r p x) + work p x (along r q x) = 0 := by
  have hp := dp.differentiableAt (ho.mem_nhds hx)
  have hq := dq.differentiableAt (ho.mem_nhds hx)
  have h := (work_diff hp).hasFDerivAt.clm_apply hq.hasFDerivAt
  have eq := h.unique ((hasFDerivAt_const (𝕜 := ℝ) c x).congr_of_eventuallyEq
    (eventually_of_mem (ho.mem_nhds hx) he))
  have e := DFunLike.congr_fun eq (r x)
  have aux (i : Axis) : fderiv ℝ (work p) x (r x) (axis i) = along r p x i := by
    have d := (work_diff hp).hasFDerivAt.clm_apply (hasFDerivAt_const (𝕜 := ℝ) (axis i) x)
    have de := d.unique (((ContinuousLinearMap.proj i : Covector).hasFDerivAt.comp x hp.hasFDerivAt).congr_of_eventuallyEq
      (Eventually.of_forall fun y => work_axis p y i))
    simpa [along,ContinuousLinearMap.flip_apply] using DFunLike.congr_fun de (r x)
  have eq' := congrArg (fderiv ℝ (work p) x (r x)) (expand_point (q x))
  simp only [map_sum,map_smul,aux] at eq'
  simp only [ContinuousLinearMap.add_apply, ContinuousLinearMap.comp_apply,
    ContinuousLinearMap.flip_apply, ContinuousLinearMap.zero_apply, ← eq'] at e
  rw [add_comm]
  simpa [along,work,ContinuousLinearMap.sum_apply] using e

theorem resolve_vector (f : Principal n x (p x) (q x) (a x) (b x)) (z : Point) :
    z = work p x z • p x + work q x z • q x + work n x z • n x := by
  calc
    z = ∑ i : Axis, z i • axis i := (expand_point z).symm
    _ = _ := by
      simp only [f.resolve, smul_add, smul_smul, Finset.sum_add_distrib,
        work, ContinuousLinearMap.sum_apply, ContinuousLinearMap.smul_apply,
        ContinuousLinearMap.proj_apply, smul_eq_mul, Finset.sum_smul, mul_comm]

theorem commutation {f : Field} (ho : IsOpen U) (hx : x ∈ U)
    (df : DifferentiableOn ℝ f U) (dd : DifferentiableOn ℝ (fderiv ℝ f) U)
    (dp : DifferentiableOn ℝ p U) (dq : DifferentiableOn ℝ q U) :
    along p (along q f) x - along q (along p f) x =
      fderiv ℝ f x (along p q x - along q p x) := by
  have hm := ho.mem_nhds hx
  have d := (dd.differentiableAt hm).hasFDerivAt
  have e := second_derivative_symmetric_of_eventually_of_real
    (eventually_of_mem hm (fun y hy => (df.differentiableAt (ho.mem_nhds hy)).hasFDerivAt))
    d (p x) (q x)
  unfold along
  rw [(d.clm_apply (dq.differentiableAt hm).hasFDerivAt).fderiv,
      (d.clm_apply (dp.differentiableAt hm).hasFDerivAt).fderiv]
  simp [ContinuousLinearMap.flip_apply,e]

def Stationary (U : Set Point) (p q : Field) (a b : Scalar) :=
  ∀ x ∈ U, rate p a x = 0 ∧ rate q a x = 0 ∧ rate p b x = 0 ∧ rate q b x = 0

theorem scale_rule {f : Field} (ho : IsOpen U) (hx : x ∈ U)
    (da : DifferentiableOn ℝ a U) (dp : DifferentiableOn ℝ p U)
    (he : ∀ y ∈ U, f y = a y • p y) (hr : rate q a x = 0) :
    along q f x = a x • along q p x := by
  have hm := ho.mem_nhds hx
  have h := (da.differentiableAt hm).hasFDerivAt.smul (dp.differentiableAt hm).hasFDerivAt
  have e := (h.congr_of_eventuallyEq (eventually_of_mem hm he)).fderiv
  unfold rate at hr
  simp [along,e,ContinuousLinearMap.smulRight_apply,hr]

theorem mixed_axes (f : Chart U p q n a b) (hx : x ∈ U) :
    along p q x = work p x (along p q x) • p x ∧
    along q p x = work q x (along q p x) • q x := by
  have e := f.principal x hx
  have hq := metric_rule f.opened hx f.dq f.dq
    (c := 1) (fun y hy => (work_self q y).trans (f.principal y hy).second) p
  have hp := metric_rule f.opened hx f.dp f.dp
    (c := 1) (fun y hy => (work_self p y).trans (f.principal y hy).first) q
  have h1 := metric_rule f.opened hx f.dn f.dq f.nq p
  have h2 := metric_rule f.opened hx f.dn f.dp f.np q
  have el : along p n x = _ := e.left
  have er : along q n x = _ := e.right
  rw [el,map_smul,work_swap q p,f.pq x hx,smul_zero,zero_add] at h1
  rw [er,map_smul,f.pq x hx,smul_zero,zero_add] at h2
  constructor
  · simpa only [h1,show work q x (along p q x) = 0 by linarith,zero_smul,add_zero] using
      (resolve_vector (p := p) (q := q) (a := a) (b := b) e (along p q x))
  simpa only [h2,show work p x (along q p x) = 0 by linarith,zero_smul,zero_add,add_zero] using
    (resolve_vector (p := p) (q := q) (a := a) (b := b) e (along q p x))

theorem codazzi (f : Chart U p q n a b) (st : Stationary U p q a b) (hx : x ∈ U)
    (hne : a x ≠ b x) : along p q x = 0 ∧ along q p x = 0 := by
  have e := commutation f.opened hx f.dn f.ddn f.dp f.dq
  have l := scale_rule (f := along p n) (q := q) f.opened hx f.da.neg f.dp
    (fun y hy => (f.principal y hy).left)
    (by simp [rate,fderiv_neg]; exact (st x hx).2.1)
  have r := scale_rule (f := along q n) (q := p) f.opened hx f.db.neg f.dq
    (fun y hy => (f.principal y hy).right)
    (by simp [rate,fderiv_neg]; exact (st x hx).2.2.1)
  obtain ⟨hp,hq⟩ := mixed_axes f hx
  rw [r,l,map_sub,hp,hq,map_smul,map_smul,(f.principal x hx).left,(f.principal x hx).right] at e
  have ep := congrArg (work p x) e
  have eq := congrArg (work q x) e
  simp only [Pi.neg_apply,map_sub,map_smul,work_swap q p,f.pq x hx,work_self,
    (f.principal x hx).first,(f.principal x hx).second,smul_eq_mul] at ep eq
  have zp : work p x (along p q x) = 0 := by
    apply (mul_eq_zero.mp (show (a x-b x)*work p x (along p q x)=0 by
      linear_combination ep)).resolve_left (sub_ne_zero.mpr hne)
  have zq : work q x (along q p x) = 0 := by
    apply (mul_eq_zero.mp (show (a x-b x)*work q x (along q p x)=0 by
      linear_combination eq)).resolve_left (sub_ne_zero.mpr hne)
  exact ⟨hp.trans (by rw [zp,zero_smul]),hq.trans (by rw [zq,zero_smul])⟩

theorem principal_turn (f : Chart U p q n a b) (st : Stationary U p q a b)
    (hx : x ∈ U) (hne : a x ≠ b x) : along p p x = a x • n x := by
  have h := f.principal x hx
  have hp := metric_rule f.opened hx f.dp f.dp
    (c := 1) (fun y hy => (work_self p y).trans (f.principal y hy).first) p
  have hq := metric_rule f.opened hx f.dp f.dq f.pq p
  rw [(codazzi f st hx hne).1,map_zero,add_zero] at hq
  have hn := metric_rule f.opened hx f.dn f.dp f.np p
  rw [show along p n x = _ from h.left,map_smul,work_self,h.first,smul_eq_mul] at hn
  have en : work n x (along p p x) = a x := by linarith
  simpa only [en,hq,show work p x (along p p x) = 0 by linarith,zero_smul,zero_add] using
    (resolve_vector (p := p) (q := q) (a := a) (b := b) h (along p p x))

theorem gauss (f : Chart U p q n a b) (st : Stationary U p q a b)
    (hx : x ∈ U) (hne : a x ≠ b x) : a x * b x = 0 := by
  have hm := f.opened.mem_nhds hx
  have ne : ∀ᶠ y in 𝓝 x, a y ≠ b y :=
    ((f.da.differentiableAt hm).continuousAt.sub (f.db.differentiableAt hm).continuousAt
      ).eventually_ne (sub_ne_zero.mpr hne) |>.mono fun _ hy => sub_ne_zero.mp hy
  have z : along q p =ᶠ[𝓝 x] (fun _ => (0 : Point)) := by
    filter_upwards [hm,ne] with y hy hn using (codazzi f st hy hn).2
  have t : along p p =ᶠ[𝓝 x] (fun y => a y • n y) := by
    filter_upwards [hm,ne] with y hy hn using principal_turn f st hy hn
  have h0 : along p (along q p) x = 0 := by simp [along,z.fderiv_eq]
  have ht : along q (along p p) x = a x • along q n x := by
    have h := scale_rule (f := fun y => a y • n y) (q := q) f.opened hx f.da f.dn
      (fun _ _ => rfl) (st x hx).2.1
    exact (congrArg (fun L : Point →L[ℝ] Point => L (q x)) t.fderiv_eq).trans h
  have eq := commutation f.opened hx f.dp f.ddp f.dp f.dq
  obtain ⟨h1,h2⟩ := codazzi f st hx hne
  rw [h0,ht,h1,h2,sub_self,map_zero,show along q n x = _ from (f.principal x hx).right] at eq
  have e := congrArg (work q x) eq
  simpa [map_smul,work_self,(f.principal x hx).second] using e

theorem bend_rate {g : ℝ → ℝ} {d t h : ℝ} (hg : HasDerivAt g d t)
    (hn : 1-h*g t ≠ 0) :
    HasDerivAt (fun z => bend (g z) h) (d/(1-h*g t)^2) t := by
  convert hg.div ((hg.const_mul h).const_sub 1) hn using 1
  ring

theorem offset_rates (s : Straight U u v n) (hc : ContDiffOn ℝ 1 n U)
    (f : Chart U p q n a b) (hx : x ∈ U) (r : Field)
    (ht : work n x (r x) = 0) (k : ℝ) (he : along r n x = k • r x) :
    ∀ᶠ h : ℝ in 𝓝 0, rate r a x / (1-h*a x)^2 + rate r b x / (1-h*b x)^2 = 0 := by
  have hm := s.opened.mem_nhds hx
  obtain ⟨ε,hε,hu⟩ := Metric.nhds_basis_closedBall.mem_iff.mp hm
  have tr := uniform_transport s hc (isCompact_closedBall x ε) hu
  filter_upwards [tr, regular_offset (a x), regular_offset (b x)] with h hh ha hb
  let γ := fun t : ℝ => x + t • r x
  have d : HasDerivAt γ (r x) 0 := by
    simpa [γ] using ((hasDerivAt_id' (0:ℝ)).smul_const (r x)).const_add x
  have z : γ 0 = x := by simp [γ]
  have da := f.da.differentiableAt hm
  have db := f.db.differentiableAt hm
  have ax : HasDerivAt (a ∘ γ) (rate r a x) 0 :=
    (show HasFDerivAt a (fderiv ℝ a x) (γ 0) by rw [z]; exact da.hasFDerivAt).comp_hasDerivAt 0 d
  have bx : HasDerivAt (b ∘ γ) (rate r b x) 0 :=
    (show HasFDerivAt b (fderiv ℝ b x) (γ 0) by rw [z]; exact db.hasFDerivAt).comp_hasDerivAt 0 d
  have ra : 1-h*(a ∘ γ) 0 ≠ 0 := by simpa [z]
  have rb : 1-h*(b ∘ γ) 0 ≠ 0 := by simpa [z]
  have dd := ((bend_rate ax ra).add (bend_rate bx rb)).neg
  have eq : (fun t => divV n (offset n h (γ t))) =ᶠ[𝓝 0]
      (fun t => -traceAt (a (γ t)) (b (γ t)) h) := by
    have near := d.continuousAt.preimage_mem_nhds (show Metric.closedBall x ε ∈ 𝓝 (γ 0) by
      rw [z]; exact Metric.closedBall_mem_nhds _ hε)
    filter_upwards [near, ((ax.const_mul h).const_sub 1).continuousAt.eventually_ne ra,
      ((bx.const_mul h).const_sub 1).continuousAt.eventually_ne rb] with t hy h1 h2
    exact offset_trace s (hu hy) (f.principal _ (hu hy)) (hh _ hy).1 (hh _ hy).2 h1 h2
  have dn : HasFDerivAt n (fderiv ℝ n x) (γ 0) := by
    rw [z]; exact (f.dn.differentiableAt hm).hasFDerivAt
  have dz := d.add ((dn.comp_hasDerivAt 0 d).const_smul h)
  obtain ⟨hy,hn⟩ := hh x (Metric.mem_closedBall_self hε.le)
  have dh : HasFDerivAt (divV n) (fderiv ℝ (divV n) (offset n h x)) (offset n h (γ 0)) := by
    rw [z]; exact (s.smoothDiv.differentiableAt (s.opened.mem_nhds hy)).hasFDerivAt
  have ew : work n (offset n h x) = work n x := by
    simp only [work,show n (offset n h x) = n x from hn.eq_of_nhds]
  have tz := tangent_zero s hy (r x + h • fderiv ℝ n x (r x)) (by
    unfold along at he
    rw [ew,he,map_add,map_smul,map_smul,ht,smul_zero,smul_zero,add_zero])
  have lhs : HasDerivAt (fun t => divV n (offset n h (γ t))) 0 0 := by
    have hdz := dh.comp_hasDerivAt 0 dz
    rwa [tz] at hdz
  have result := (dd.congr_of_eventuallyEq eq).unique lhs
  simpa [z] using neg_eq_zero.mp result

theorem rate_derivative (k d : ℝ) :
    HasDerivAt (fun h : ℝ => d / (1-h*k)^2) (2*k*d) 0 := by
  convert (hasDerivAt_const (0:ℝ) d).div
    ((((hasDerivAt_id' (0:ℝ)).mul_const k).const_sub 1).pow 2) (by norm_num) using 1
  norm_num
  ring

theorem split_rates {k l c d : ℝ} (hne : k ≠ l)
    (h : ∀ᶠ t : ℝ in 𝓝 0, c / (1-t*k)^2 + d / (1-t*l)^2 = 0) :
    c = 0 ∧ d = 0 := by
  have sum : c+d=0 := by simpa using h.self_of_nhds
  have e := ((rate_derivative k c).add (rate_derivative l d)).unique
    ((hasDerivAt_const (0:ℝ) (0:ℝ)).congr_of_eventuallyEq h)
  have prod : (k-l)*c=0 := by linear_combination e/2 - l*sum
  have hc := (mul_eq_zero.mp prod).resolve_left (sub_ne_zero.mpr hne)
  exact ⟨hc,by linarith⟩

theorem stationary_frame (s : Straight U u v n) (hc : ContDiffOn ℝ 1 n U)
    (f : Chart U p q n a b) (ne : ∀ y ∈ U, a y ≠ b y) : Stationary U p q a b := by
  intro y hy
  have g := f.principal y hy
  obtain ⟨pa,pb⟩ := split_rates (ne y hy)
    (offset_rates s hc f hy p (f.np y hy) (-a y) g.left)
  obtain ⟨qa,qb⟩ := split_rates (ne y hy)
    (offset_rates s hc f hy q (f.nq y hy) (-b y) g.right)
  exact ⟨pa,qa,pb,qb⟩

theorem distinct_flat (s : Straight U u v n) (hc : ContDiffOn ℝ 1 n U)
    (f : Chart U p q n a b) (ne : ∀ y ∈ U, a y ≠ b y) (hx : x ∈ U) :
    (a x = 0 ∧ b x ≠ 0) ∨ (a x ≠ 0 ∧ b x = 0) := by
  have h := gauss f (stationary_frame s hc f ne) hx (ne x hx)
  rcases mul_eq_zero.mp h with ha|hb
  · exact Or.inl ⟨ha,fun hb => ne x hx (ha.trans hb.symm)⟩
  exact Or.inr ⟨fun ha => ne x hx (ha.trans hb.symm),hb⟩

def vertical : Field := fun _ => xyz 0 0 1
def invR : Scalar := fun y => (Real.sqrt (radiusSq y))⁻¹
def radial : Field := fun y => xy (invR y * y 0) (invR y * y 1)
def angular : Field := fun y => xy (-(invR y * y 1)) (invR y * y 0)

theorem invR_regular (hx : x ∈ punctured) : ContDiffAt ℝ 2 invR x := by
  have hp : 0 < radiusSq x := hx
  have d (i : Axis) : ContDiffAt ℝ 2 (fun y : Point => y i) x :=
    (ContinuousLinearMap.proj i : Covector).contDiff.contDiffAt
  exact ((((d 0).mul (d 0)).add ((d 1).mul (d 1))).sqrt hp.ne').inv
    (Real.sqrt_pos.mpr hp).ne'

theorem radial_regular (hx : x ∈ punctured) :
    ContDiffAt ℝ 2 radial x ∧ ContDiffAt ℝ 2 angular x := by
  have d (i : Axis) := (invR_regular hx).mul
    (show ContDiffAt ℝ 2 (fun y : Point => y i) x from
      (ContinuousLinearMap.proj i : Covector).contDiff.contDiffAt)
  constructor <;> apply contDiffAt_pi.mpr <;> intro i <;> fin_cases i
  · exact d 0
  · exact d 1
  · exact contDiffAt_const
  · exact (d 1).neg
  · exact d 0
  · exact contDiffAt_const

theorem radial_derivative (hx : x ∈ punctured) (w : Point) :
    fderiv ℝ radial x w = xy (invR x*w 0) (invR x*w 1) -
      ((x 0*w 0+x 1*w 1)/radiusSq x) • radial x := by
  let γ := fun t : ℝ => x + t • w
  have dz : HasDerivAt γ w 0 := by simpa [γ] using ((hasDerivAt_id' (0:ℝ)).smul_const w).const_add x
  have z : γ 0 = x := by simp [γ]
  have d := hasDerivAt_pi.mp dz
  have dt : HasDerivAt (radiusSq ∘ γ) (2*(x 0*w 0+x 1*w 1)) 0 := by
    convert ((d 0).mul (d 0)).add ((d 1).mul (d 1)) using 1
    simp only [z,smul_eq_mul]
    ring
  have hp : 0 < radiusSq x := hx
  have dr := (show HasDerivAt (scaled 1) (-(scaled 1 (radiusSq x))/(2*radiusSq x))
    ((radiusSq ∘ γ) 0) by simpa [z] using scaled_deriv 1 hp).comp 0 dt
  have dn := ((radial_regular hx).1.differentiableAt (by norm_num)).hasFDerivAt
  have dh := hasDerivAt_pi.mp ((show HasFDerivAt radial (fderiv ℝ radial x) (γ 0) by
    rw [z]; exact dn).comp_hasDerivAt 0 dz)
  funext i
  fin_cases i
  · refine (dh 0).unique (show HasDerivAt _ _ _ from ?_)
    convert dr.mul (d 0) using 1
    · simp [Function.comp_def,radial,xy,scaled,invR]
    · simp [z,radial,xy,scaled,invR,div_eq_mul_inv]; ring
  · apply (dh 1).unique
    convert dr.mul (d 1) using 1
    · simp [Function.comp_def,radial,xy,scaled,invR]
    · simp [z,radial,xy,scaled,invR,div_eq_mul_inv]; ring
  · apply (dh 2).unique
    simpa [Function.comp_def,radial,xy] using hasDerivAt_const (0:ℝ) (0:ℝ)

theorem radius_unit (hx : x ∈ punctured) :
    invR x ^ 2 * (x 0*x 0+x 1*x 1) = 1 := by
  have hp : 0 < radiusSq x := hx
  change (Real.sqrt (radiusSq x))⁻¹ ^ 2 * radiusSq x = 1
  rw [inv_pow,Real.sq_sqrt hp.le, inv_mul_cancel₀ hp.ne']

theorem cylinder_principal (hx : x ∈ punctured) :
    Principal radial x (vertical x) (angular x) 0 (-invR x) := by
  have e := radius_unit hx
  constructor
  · simp [dot3,Fin.sum_univ_succ,vertical,xyz]
  · simp [dot3,Fin.sum_univ_succ,angular,xy]
    linear_combination e
  · intro i
    funext j
    fin_cases i <;> fin_cases j <;>
      simp [axis,Pi.single_apply,vertical,angular,radial,xy,xyz] <;>
      first | ring1 | linear_combination -e
  · rw [radial_derivative hx]
    funext i
    fin_cases i <;> simp [vertical,xyz,xy]
  rw [radial_derivative hx]
  have h : x 0*angular x 0 + x 1*angular x 1 = 0 := by simp [angular,xy]; ring
  rw [h,zero_div,zero_smul,sub_zero]
  funext i
  fin_cases i <;> simp [angular,xy]

theorem cylinder_chart : Chart punctured vertical angular radial 0 (-invR) := by
  constructor
  · exact punctured_open
  · exact differentiableOn_const _
  · exact fun y hy => ((radial_regular hy).2.differentiableAt (by norm_num)).differentiableWithinAt
  · exact fun y hy => ((radial_regular hy).1.differentiableAt (by norm_num)).differentiableWithinAt
  · have e : fderiv ℝ vertical = 0 := by
      funext y
      exact (hasFDerivAt_const (𝕜 := ℝ) (xyz 0 0 1) y).fderiv
    rw [e]
    exact differentiableOn_const _
  · intro y hy
    have d : ContDiffAt ℝ 1 (fderiv ℝ radial) y :=
      (radial_regular hy).1.fderiv_right (by norm_num)
    exact (d.differentiableAt le_rfl).differentiableWithinAt
  · exact differentiableOn_const _
  · exact fun y hy => ((invR_regular hy).differentiableAt (by norm_num)).neg.differentiableWithinAt
  · exact fun _ hy => cylinder_principal hy
  · intro y _
    simp [work,ContinuousLinearMap.sum_apply,Fin.sum_univ_succ,vertical,angular,xyz,xy]
  · intro y _
    simp [work,ContinuousLinearMap.sum_apply,Fin.sum_univ_succ,vertical,radial,xyz,xy]
  · intro y _
    simp [work,ContinuousLinearMap.sum_apply,Fin.sum_univ_succ,angular,radial,xy]
    ring
  intro y hy
  rw [work_self]
  simp [dot3,Fin.sum_univ_succ,radial,xy]
  linear_combination radius_unit hy

theorem cylinder_straight : Straight punctured vertical angular radial := by
  have dn := cylinder_chart.dn
  have hs (y : Point) (hy : y ∈ punctured) : advect radial radial y = 0 := by
    have dy := dn.differentiableAt (punctured_open.mem_nhds hy)
    have he : fderiv ℝ radial y (radial y) = 0 := by
      rw [radial_derivative hy]
      have ht : 0 < radiusSq y := hy
      have e : (y 0 * radial y 0 + y 1 * radial y 1) / radiusSq y = invR y := by
        rw [div_eq_iff ht.ne']
        simp [radial,xy,radiusSq]
        ring
      rw [e]
      funext i
      fin_cases i <;> simp [radial,xy]
    funext i
    have eq := congrArg (fun z => fderiv ℝ radial y z i) (expand_point (radial y))
    simp only [map_sum,map_smul,Finset.sum_apply,Pi.smul_apply,smul_eq_mul,
      derivative_entry dy] at eq
    exact eq.trans (congrFun he i)
  refine ⟨punctured_open,?_,?_,dn,fun y hy => (work_self radial y).symm.trans
    (cylinder_chart.unit y hy),hs,?_⟩
  · intro y hy i j
    have h := congrFun ((cylinder_principal hy).resolve i) j
    simpa [dyad,outer,axis,Pi.single_apply,eq_comm] using h.symm
  · have d (k : ℝ) : SmoothPos (fun _ => k) := fun _ _ => differentiableAt_const _
    have e := cylinder_basis (d 0) (d 1) (d 1) (d 0)
    have h1 : cylinder (fun _ => 0) (fun _ => 1) = vertical := by
      funext y i
      fin_cases i <;> simp [cylinder,spin,vertical,xyz]
    have h2 : cylinder (fun _ => 1) (fun _ => 0) = angular := by
      funext y i
      fin_cases i <;> simp [cylinder,spin,angular,invR,xyz,xy]
    rwa [h1,h2] at e
  have di : DifferentiableOn ℝ invR punctured :=
    fun _ hy => ((invR_regular hy).differentiableAt (by norm_num)).differentiableWithinAt
  apply di.congr
  intro y hy
  simpa using principal_trace (dn.differentiableAt (punctured_open.mem_nhds hy))
    (hs y hy) (cylinder_principal hy)

theorem cylinder_check (hx : x ∈ punctured) :
    rate vertical (-invR) x = 0 ∧ rate angular (-invR) x = 0 := by
  have hc : ContDiffOn ℝ 1 radial punctured := fun y hy =>
    ((radial_regular hy).1.of_le (by norm_num)).contDiffWithinAt
  have h := stationary_frame cylinder_straight hc cylinder_chart (by
    intro y hy
    have hp : 0 < radiusSq y := hy
    simp [invR,(Real.sqrt_pos.mpr hp).ne'])
  exact (h x hx).2.2

theorem chart_restrict (f : Chart U p q n a b) {V : Set Point} (ho : IsOpen V) (i : V ⊆ U) :
    Chart V p q n a b :=
  ⟨ho,f.dp.mono i,f.dq.mono i,f.dn.mono i,f.ddp.mono i,f.ddn.mono i,
   f.da.mono i,f.db.mono i,fun y hy => f.principal y (i hy),fun y hy => f.pq y (i hy),
   fun y hy => f.np y (i hy),fun y hy => f.nq y (i hy),fun y hy => f.unit y (i hy)⟩

theorem straight_restrict (s : Straight U u v n) {V : Set Point} (ho : IsOpen V) (i : V ⊆ U) :
    Straight V u v n := by
  have sub {T : Tensor} (t : Test U T) : Test V T :=
    ⟨fun y hy => t.1 y (i hy),fun y hy => t.2 y (i hy)⟩
  exact ⟨ho,fun y hy => s.frame y (i hy),
    ⟨sub s.tests.1,sub s.tests.2.1,sub s.tests.2.2⟩,s.regular.mono i,
    fun y hy => s.unit y (i hy),fun y hy => s.straight y (i hy),s.smoothDiv.mono i⟩

theorem curvature_alternatives (s : Straight U u v n) (hc : ContDiffOn ℝ 1 n U)
    (f : Chart U p q n a b) (hx : x ∈ U) :
    (a x = 0 ∧ b x = 0) ∨ (a x = b x ∧ a x ≠ 0) ∨
    (a x = 0 ∧ b x ≠ 0) ∨ (a x ≠ 0 ∧ b x = 0) := by
  by_cases e : a x = b x
  · by_cases z : a x = 0
    · exact Or.inl ⟨z,e.symm.trans z⟩
    exact Or.inr (Or.inl ⟨e,z⟩)
  have hm := f.opened.mem_nhds hx
  have ne : ∀ᶠ y in 𝓝 x, a y ≠ b y :=
    ((f.da.differentiableAt hm).continuousAt.sub (f.db.differentiableAt hm).continuousAt
      ).eventually_ne (sub_ne_zero.mpr e) |>.mono fun _ hy => sub_ne_zero.mp hy
  obtain ⟨V,i,ho,hv⟩ := mem_nhds_iff.mp (inter_mem hm ne)
  have sub : V ⊆ U := fun _ hy => (i hy).1
  exact Or.inr (Or.inr (distinct_flat (straight_restrict s ho sub) (hc.mono sub)
    (chart_restrict f ho sub) (fun _ hy => (i hy).2) hv))

end
end Evans.Cartesian

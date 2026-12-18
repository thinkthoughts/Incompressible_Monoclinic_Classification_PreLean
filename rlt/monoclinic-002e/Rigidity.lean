import Families
import Mathlib.Analysis.ODE.Gronwall

namespace Evans.Cartesian
noncomputable section
open Filter Set
open scoped Topology

variable {U : Set Point} {u v n : Field} {x : Point}

/-- Resolution of the identity in Cartesian coordinates. -/
def CompleteOn (U : Set Point) (u v n : Field) :=
  ∀ x ∈ U, ∀ i j : Axis, (dyad u + dyad v) x i j + dyad n x i j =
    if i = j then 1 else 0

theorem force_trace (ho : IsOpen U) (hf : CompleteOn U u v n)
    (ht : BasisTests U u v) (hn : DifferentiableOn ℝ n U) (hx : x ∈ U) :
    divT (dyad u + dyad v) x + divT (dyad n) x = 0 := by
  have h := ht.1.combine ho ht.2.1 1 1
  simp only [one_smul] at h
  have d := dyad_force (hn.differentiableAt (ho.mem_nhds hx))
  funext i
  simp only [Pi.add_apply, divT, ← Finset.sum_add_distrib, Pi.zero_apply]
  apply Finset.sum_eq_zero
  intro j _
  have hh := ((h.1 x hx).1.1 i j).add (d.1 i j)
  apply hh.unique
  apply (hasDerivAt_const (x j) (if i = j then (1:ℝ) else 0)).congr_of_eventuallyEq
  have hm := (line_velocity x j).continuousAt.preimage_mem_nhds
    (ho.mem_nhds (show line x j (x j) ∈ U by simpa))
  filter_upwards [hm] with t ht'
  exact hf _ ht' i j

theorem normal_closed (ho : IsOpen U) (hf : CompleteOn U u v n)
    (ht : BasisTests U u v) (hn : DifferentiableOn ℝ n U) :
    ClosedOn U (divT (dyad n)) := by
  have h := ht.1.combine ho ht.2.1 1 1
  simp only [one_smul] at h
  intro y hy
  have eq (i j : Axis) : partialD j (fun z => divT (dyad n) z i) y =
      -partialD j (fun z => divT (dyad u + dyad v) z i) y := by
    apply HasDerivAt.deriv
    apply ((h.1 y hy).2 i j).hasDerivAt.neg.congr_of_eventuallyEq
    have hm := (line_velocity y j).continuousAt.preimage_mem_nhds
      (ho.mem_nhds (show line y j (y j) ∈ U by simpa))
    filter_upwards [hm] with t ht'
    exact congrFun (eq_neg_of_add_eq_zero_left ((add_comm _ _).trans
      (force_trace ho hf ht hn ht'))) i
  funext i
  have e : curl (divT (dyad u + dyad v)) y i = 0 := congrFun (h.2 y hy) i
  unfold curl at *
  rw [eq, eq, sub_eq_zero.mp e, sub_self]
  rfl

theorem work_diff (hn : DifferentiableAt ℝ n x) : DifferentiableAt ℝ (work n) x := by
  unfold work
  apply DifferentiableAt.sum
  intro i _
  exact ((differentiableAt_pi.mp hn) i).smul (differentiableAt_const _)

theorem work_self (n : Field) (x : Point) : work n x (n x) = dot3 (n x) (n x) := by
  simp [work, dot3, ContinuousLinearMap.sum_apply]

theorem unit_partial (ho : IsOpen U) (hu : ∀ y ∈ U, dot3 (n y) (n y) = 1)
    (hx : x ∈ U) (hn : DifferentiableAt ℝ n x) (j : Axis) :
    ∑ i : Axis, n x i * partialD j (fun y => n y i) x = 0 := by
  have d (i : Axis) := (partials_of_differentiableAt hn i j).hasDerivAt
  have e := (((d 0).mul (d 0)).add ((d 1).mul (d 1))).add ((d 2).mul (d 2))
  have hm := (line_velocity x j).continuousAt.preimage_mem_nhds
    (ho.mem_nhds (show line x j (x j) ∈ U by simpa))
  have h := e.unique ((hasDerivAt_const (x j) (1:ℝ)).congr_of_eventuallyEq (by
    filter_upwards [hm] with t ht
    simpa [dot3, Fin.sum_univ_succ, add_assoc] using hu _ ht))
  simp only [line_self] at h
  simp [Fin.sum_univ_succ, partialD]
  linear_combination h / 2

theorem normal_contractions (ho : IsOpen U) (hu : ∀ y ∈ U, dot3 (n y) (n y) = 1)
    (hx : x ∈ U) (hn : DifferentiableAt ℝ n x) (hs : advect n n x = 0) (j : Axis) :
    fderiv ℝ (work n) x (axis j) (n x) = 0 ∧
    fderiv ℝ (work n) x (n x) (axis j) = 0 := by
  have d := work_diff hn
  constructor
  ·
    have he := congrArg (fderiv ℝ (work n) x (axis j)) (expand_point (n x))
    simp only [map_sum, map_smul, smul_eq_mul, ← partial_work d] at he
    exact he.symm.trans (unit_partial ho hu hx hn j)
  have he := congrArg (fun z => fderiv ℝ (work n) x z (axis j)) (expand_point (n x))
  simp only [map_sum, map_smul, ContinuousLinearMap.sum_apply, ContinuousLinearMap.smul_apply,
    smul_eq_mul, ← partial_work d] at he
  exact he.symm.trans (congrFun hs j)

theorem normal_gradient (ho : IsOpen U) (hf : CompleteOn U u v n)
    (ht : BasisTests U u v) (hn : DifferentiableOn ℝ n U)
    (hu : ∀ y ∈ U, dot3 (n y) (n y) = 1) (hs : ∀ y ∈ U, advect n n y = 0)
    (hx : x ∈ U) (hd : DifferentiableAt ℝ (divV n) x) (j : Axis) :
    fderiv ℝ (divV n) x (axis j) = fderiv ℝ (divV n) x (n x) * n x j := by
  have dn := hn.differentiableAt (ho.mem_nhds hx)
  have h := hd.hasFDerivAt.smul (work_diff dn).hasFDerivAt
  have he : work (divT (dyad n)) =ᶠ[𝓝 x] fun y => divV n y • work n y := by
    filter_upwards [ho.mem_nhds hx] with y hy
    have f := (dyad_force (hn.differentiableAt (ho.mem_nhds hy))).2
    rw [hs y hy, zero_add] at f
    simp only [work, f, Pi.smul_apply, Finset.smul_sum, smul_smul, smul_eq_mul]
  have hh := h.congr_of_eventuallyEq he
  have e := (curl_iff_symm hh.differentiableAt).mp (normal_closed ho hf ht hn x hx)
    (axis j) (n x)
  obtain ⟨h1,h2⟩ := normal_contractions ho hu hx dn (hs x hx) j
  rw [hh.fderiv] at e
  simpa [ContinuousLinearMap.smulRight_apply, work_self, hu x hx, h1,h2] using e

structure Straight (U : Set Point) (u v n : Field) : Prop where
  opened : IsOpen U
  frame : CompleteOn U u v n
  tests : BasisTests U u v
  regular : DifferentiableOn ℝ n U
  unit : ∀ y ∈ U, dot3 (n y) (n y) = 1
  straight : ∀ y ∈ U, advect n n y = 0
  smoothDiv : DifferentiableOn ℝ (divV n) U

theorem tangent_zero (s : Straight U u v n) (hx : x ∈ U) (w : Point)
    (hw : work n x w = 0) : fderiv ℝ (divV n) x w = 0 := by
  have h := normal_gradient s.opened s.frame s.tests s.regular s.unit s.straight hx
    (s.smoothDiv.differentiableAt (s.opened.mem_nhds hx))
  have e : fderiv ℝ (divV n) x = fderiv ℝ (divV n) x (n x) • work n x := by
    apply ContinuousLinearMap.ext
    intro z
    rw [← expand_point z]
    apply Eq.trans (map_sum _ _ _)
    rw [map_sum]
    apply Finset.sum_congr rfl
    intro i _
    rw [map_smul, map_smul, h, ContinuousLinearMap.smul_apply, work_axis, smul_eq_mul]
    rfl
  rw [e, ContinuousLinearMap.smul_apply, hw, smul_zero]

def Joined (U : Set Point) (n : Field) (x y : Point) :=
  ∃ γ d : ℝ → Point, γ 0 = x ∧ γ 1 = y ∧ ∀ t ∈ Icc (0:ℝ) 1,
    γ t ∈ U ∧ HasDerivAt γ (d t) t ∧ work n (γ t) (d t) = 0

theorem leaf_constant {y : Point} (s : Straight U u v n) (h : Joined U n x y) :
    divV n x = divV n y := by
  obtain ⟨γ,d,rfl,rfl,hγ⟩ := h
  have hd (t : ℝ) (ht : t ∈ Icc (0:ℝ) 1) : HasDerivAt (divV n ∘ γ) 0 t := by
    obtain ⟨hm,hv,hw⟩ := hγ t ht
    have hh := (s.smoothDiv.differentiableAt
      (s.opened.mem_nhds hm)).hasFDerivAt.comp_hasDerivAt t hv
    rwa [tangent_zero s hm _ hw] at hh
  obtain ⟨_,_,e⟩ := exists_hasDerivAt_eq_slope (divV n ∘ γ) (fun _ => 0) zero_lt_one
    (fun t ht => (hd t ht).continuousAt.continuousWithinAt)
    (fun t ht => hd t (Ioo_subset_Icc_self ht))
  exact (sub_eq_zero.mp (show divV n (γ 1) - divV n (γ 0) = 0 by simpa using e.symm)).symm

def offset (n : Field) (h : ℝ) (x : Point) := x + h • n x
def bend (a h : ℝ) := a / (1-h*a)
def traceAt (a b h : ℝ) := bend a h + bend b h

theorem offset_eigen {w : Point} {a h : ℝ}
    (dn : DifferentiableAt ℝ n x) (dy : DifferentiableAt ℝ n (offset n h x))
    (tr : n ∘ offset n h =ᶠ[𝓝 x] n)
    (ev : fderiv ℝ n x w = (-a) • w) (reg : 1-h*a ≠ 0) :
    fderiv ℝ n (offset n h x) w = (-bend a h) • w := by
  have dh := (hasFDerivAt_id (𝕜 := ℝ) x).add (dn.hasFDerivAt.const_smul h)
  have e := (dy.hasFDerivAt.comp x dh).unique (dn.hasFDerivAt.congr_of_eventuallyEq tr)
  have eq := DFunLike.congr_fun e w
  simp only [ContinuousLinearMap.comp_apply, ContinuousLinearMap.add_apply,
    ContinuousLinearMap.id_apply, ContinuousLinearMap.smul_apply, ev] at eq
  rw [show w + h • (-a) • w = (1-h*a) • w by
    rw [sub_smul,one_smul,mul_smul,neg_smul,smul_neg,sub_eq_add_neg], map_smul] at eq
  have e2 := congrArg (fun z : Point => (1-h*a)⁻¹ • z) eq
  simp only [inv_smul_smul₀ reg] at e2
  rw [e2, smul_smul, bend, div_eq_mul_inv, mul_neg, mul_comm]

structure Principal (n : Field) (x p q : Point) (a b : ℝ) : Prop where
  first : dot3 p p = 1
  second : dot3 q q = 1
  resolve : ∀ i : Axis, axis i = p i • p + q i • q + n x i • n x
  left : fderiv ℝ n x p = (-a) • p
  right : fderiv ℝ n x q = (-b) • q

theorem derivative_entry (dn : DifferentiableAt ℝ n x) (i j : Axis) :
    fderiv ℝ n x (axis j) i = partialD j (fun y => n y i) x := by
  have h : HasFDerivAt n (fderiv ℝ n x) (line x j (x j)) := by
    simpa using dn.hasFDerivAt
  exact (hasDerivAt_pi.mp (h.comp_hasDerivAt _ (line_velocity x j)) i).deriv.symm

theorem straight_derivative (dn : DifferentiableAt ℝ n x) (hs : advect n n x = 0) :
    fderiv ℝ n x (n x) = 0 := by
  funext i
  have he := congrArg (fun z => fderiv ℝ n x z i) (expand_point (n x))
  simp only [map_sum, map_smul, Finset.sum_apply, Pi.smul_apply, smul_eq_mul,
    derivative_entry dn] at he
  exact he.symm.trans (congrFun hs i)

variable {p q : Point} {a b : ℝ}

theorem principal_trace (dn : DifferentiableAt ℝ n x) (hs : advect n n x = 0)
    (f : Principal n x p q a b) : divV n x = -(a+b) := by
  have h (i : Axis) : partialD i (fun z => n z i) x =
      -a*(p i*p i) + -b*(q i*q i) := by
    rw [← derivative_entry dn, f.resolve, map_add, map_add, map_smul, map_smul, map_smul,
      f.left, f.right, straight_derivative dn hs]
    simp
    ring
  unfold divV
  simp only [h, Finset.sum_add_distrib, ← Finset.mul_sum]
  have hp := f.first
  have hq := f.second
  unfold dot3 at hp hq
  rw [hp,hq]
  ring

theorem offset_trace (s : Straight U u v n) (hx : x ∈ U) (f : Principal n x p q a b)
    {h : ℝ} (hm : offset n h x ∈ U) (tr : n ∘ offset n h =ᶠ[𝓝 x] n)
    (ha : 1-h*a ≠ 0) (hb : 1-h*b ≠ 0) :
    divV n (offset n h x) = -traceAt a b h := by
  have dx := s.regular.differentiableAt (s.opened.mem_nhds hx)
  have dy := s.regular.differentiableAt (s.opened.mem_nhds hm)
  have he : n (offset n h x) = n x := tr.eq_of_nhds
  exact principal_trace dy (s.straight _ hm)
    (show Principal n (offset n h x) p q (bend a h) (bend b h) from
    ⟨f.first,f.second,fun i => by rw [he]; exact f.resolve i,
     offset_eigen dx dy tr f.left ha,offset_eigen dx dy tr f.right hb⟩)

theorem bend_derivative (a : ℝ) : HasDerivAt (bend a) (a^2) 0 := by
  have h := (hasDerivAt_const (0:ℝ) a).div
    (((hasDerivAt_id' (0:ℝ)).mul_const a).const_sub 1) (by norm_num)
  simpa [bend, pow_two] using h

theorem trace_rigidity {c d : ℝ} (h : traceAt a b =ᶠ[𝓝 0] traceAt c d) :
    (a=c ∧ b=d) ∨ (a=d ∧ b=c) := by
  have e : a+b=c+d := by simpa [traceAt,bend] using h.eq_of_nhds
  have h1 : HasDerivAt (traceAt a b) (a^2+b^2) 0 :=
    (bend_derivative a).add (bend_derivative b)
  have h2 : HasDerivAt (traceAt c d) (c^2+d^2) 0 :=
    (bend_derivative c).add (bend_derivative d)
  have eq := h1.unique (h2.congr_of_eventuallyEq h)
  have prod : (a-c)*(a-d) = 0 := by
    linear_combination eq/2 + (a-b-c-d)/2 * e
  rcases mul_eq_zero.mp prod with h'|h'
  · left; constructor <;> linarith
  right; constructor <;> linarith

theorem regular_offset (a : ℝ) : ∀ᶠ h : ℝ in 𝓝 0, 1-h*a ≠ 0 :=
  (show Continuous (fun h : ℝ => 1-h*a) by fun_prop).continuousAt.eventually_ne
    (by norm_num)

/-- Transport along the offset of a tangent path preserves tangency. -/
theorem joined_offset (s : Straight U u v n) {γ d : ℝ → Point}
    (hg : ∀ t ∈ Icc (0:ℝ) 1, γ t ∈ U ∧ HasDerivAt γ (d t) t ∧ work n (γ t) (d t) = 0)
    (h : ℝ) (hm : ∀ t ∈ Icc (0:ℝ) 1, offset n h (γ t) ∈ U ∧ n (offset n h (γ t)) = n (γ t)) :
    Joined U n (offset n h (γ 0)) (offset n h (γ 1)) := by
  refine ⟨offset n h ∘ γ, fun t => d t + h • fderiv ℝ n (γ t) (d t),rfl,rfl,?_⟩
  intro t ht
  obtain ⟨hx,dg,hg'⟩ := hg t ht
  obtain ⟨hy,he⟩ := hm t ht
  have dn := s.regular.differentiableAt (s.opened.mem_nhds hx)
  refine ⟨hy,dg.add ((dn.hasFDerivAt.comp_hasDerivAt t dg).const_smul h),?_⟩
  have hw : work n (offset n h (γ t)) = work n (γ t) := by simp only [work,he]
  rw [Function.comp_apply,hw,map_add,map_smul,hg']
  have hz (j : Axis) : work n (γ t) (fderiv ℝ n (γ t) (axis j)) = 0 := by
    simp only [work, ContinuousLinearMap.sum_apply, ContinuousLinearMap.smul_apply,
      ContinuousLinearMap.proj_apply, smul_eq_mul, derivative_entry dn]
    exact unit_partial s.opened s.unit hx dn j
  rw [← expand_point (d t)]
  simp only [map_sum, map_smul, hz, smul_zero, Finset.sum_const_zero, add_zero]

theorem principal_rigidity (s : Straight U u v n) {γ d : ℝ → Point}
    (hg : ∀ t ∈ Icc (0:ℝ) 1, γ t ∈ U ∧ HasDerivAt γ (d t) t ∧ work n (γ t) (d t) = 0)
    (transport : ∀ᶠ h : ℝ in 𝓝 0, ∀ t ∈ Icc (0:ℝ) 1,
      offset n h (γ t) ∈ U ∧ n ∘ offset n h =ᶠ[𝓝 (γ t)] n)
    {p' q' : Point} {c e : ℝ}
    (f : Principal n (γ 0) p q a b) (g : Principal n (γ 1) p' q' c e) :
    (a=c ∧ b=e) ∨ (a=e ∧ b=c) := by
  apply trace_rigidity
  filter_upwards [transport,regular_offset a,regular_offset b,regular_offset c,regular_offset e]
    with h tr ha hb hc he
  have hz : (0:ℝ) ∈ Icc (0:ℝ) 1 := ⟨le_rfl,zero_le_one⟩
  have ho : (1:ℝ) ∈ Icc (0:ℝ) 1 := ⟨zero_le_one,le_rfl⟩
  have eq := leaf_constant s (joined_offset s hg h
    (fun t ht => ⟨(tr t ht).1,(tr t ht).2.eq_of_nhds⟩))
  rw [offset_trace s (hg 0 hz).1 f (tr 0 hz).1 (tr 0 hz).2 ha hb,
      offset_trace s (hg 1 ho).1 g (tr 1 ho).1 (tr 1 ho).2 hc he] at eq
  exact neg_injective eq

theorem transport_segment (s : Straight U u v n) (hc : ContDiffOn ℝ 1 n U)
    {h : ℝ} (hm : ∀ t ∈ Icc (0:ℝ) 1, offset n (t*h) x ∈ U) :
    n (offset n h x) = n x := by
  let z := fun t : ℝ => offset n (t*h) x
  let f := fun t => n x - n (z t)
  let g := fun t => -(h • fderiv ℝ n (z t) (f t))
  have dz (t : ℝ) : HasDerivAt z (h • n x) t := by
    simpa [z,offset] using (((hasDerivAt_id' t).mul_const h).smul_const (n x)).const_add x
  have df (t : ℝ) (ht : t ∈ Icc (0:ℝ) 1) : HasDerivAt f (g t) t := by
    have dn := s.regular.differentiableAt (s.opened.mem_nhds (hm t ht))
    have eq : fderiv ℝ n (z t) (n (z t)) = 0 := straight_derivative dn (s.straight _ (hm t ht))
    have hh := (dn.hasFDerivAt.comp_hasDerivAt t (dz t)).const_sub (n x)
    simpa [g,f,Function.comp_def,map_sub,eq] using hh
  have cz : Continuous z := continuous_iff_continuousAt.mpr fun t => (dz t).continuousAt
  have cd := (hc.continuousOn_fderiv_of_isOpen s.opened le_rfl).comp cz.continuousOn
    (show MapsTo z (Icc (0:ℝ) 1) U from fun t ht => hm t ht)
  obtain ⟨M,hM⟩ := isCompact_Icc.exists_bound_of_continuousOn cd
  have bound (t : ℝ) (ht : t ∈ Ico (0:ℝ) 1) :
      ‖g t‖ ≤ ‖h‖ * M * ‖f t‖ + 0 := by
    rw [add_zero,mul_assoc]
    unfold g
    rw [norm_neg,norm_smul]
    exact mul_le_mul_of_nonneg_left (((fderiv ℝ n (z t)).le_opNorm (f t)).trans
      (mul_le_mul_of_nonneg_right (hM t (Ico_subset_Icc_self ht)) (norm_nonneg _))) (norm_nonneg _)
  have e := norm_le_gronwallBound_of_norm_deriv_right_le
    (fun t ht => (df t ht).continuousAt.continuousWithinAt)
    (fun t ht => (df t (Ico_subset_Icc_self ht)).hasDerivWithinAt)
    (show ‖f 0‖ ≤ 0 by simp [f,z,offset]) bound 1 ⟨zero_le_one,le_rfl⟩
  rw [gronwallBound_ε0_δ0] at e
  simpa [f,z] using (sub_eq_zero.mp (norm_le_zero_iff.mp e)).symm

theorem uniform_transport (s : Straight U u v n) (hc : ContDiffOn ℝ 1 n U)
    {K : Set Point} (hk : IsCompact K) (hu : K ⊆ U) :
    ∀ᶠ h : ℝ in 𝓝 0, ∀ y ∈ K,
      offset n h y ∈ U ∧ n ∘ offset n h =ᶠ[𝓝 y] n := by
  let W : Set (ℝ × Point) := {z | z.2 ∈ U ∧ offset n z.1 z.2 ∈ U}
  have hw : IsOpen W := by
    apply isOpen_iff_mem_nhds.mpr
    intro z hz
    have cn := (s.regular.differentiableAt (s.opened.mem_nhds hz.1)).continuousAt
    have co : ContinuousAt (fun w : ℝ × Point => offset n w.1 w.2) z :=
      continuousAt_snd.add (continuousAt_fst.smul (cn.comp continuousAt_snd))
    exact inter_mem (continuousAt_snd.preimage_mem_nhds (s.opened.mem_nhds hz.1))
      (co.preimage_mem_nhds (s.opened.mem_nhds hz.2))
  have inc : ({0} : Set ℝ) ×ˢ K ⊆ W := by
    rintro ⟨t,y⟩ ⟨ht,hy⟩
    change t = 0 at ht
    subst t
    exact ⟨hu hy,by simpa [offset] using hu hy⟩
  obtain ⟨V,L,vo,lo,hv,hl,sub⟩ := generalized_tube_lemma isCompact_singleton hk hw inc
  obtain ⟨r,hr,rv⟩ := Metric.mem_nhds_iff.mp (vo.mem_nhds (hv (mem_singleton 0)))
  filter_upwards [Metric.ball_mem_nhds (0:ℝ) hr] with h hh
  intro y hy
  refine ⟨(sub (show (h,y) ∈ V ×ˢ L from ⟨rv hh,hl hy⟩)).2,?_⟩
  filter_upwards [lo.mem_nhds (hl hy)] with w hw'
  apply transport_segment s hc
  intro t ht
  have ht' : t*h ∈ Metric.ball (0:ℝ) r := by
    rw [Metric.mem_ball,dist_zero_right,norm_mul,Real.norm_of_nonneg ht.1]
    rw [Metric.mem_ball,dist_zero_right] at hh
    exact lt_of_le_of_lt (mul_le_of_le_one_left (norm_nonneg _) ht.2) hh
  exact (sub (show (t*h,w) ∈ V ×ˢ L from ⟨rv ht',hw'⟩)).2

theorem straight_rigidity (s : Straight U u v n) (hc : ContDiffOn ℝ 1 n U)
    {y p' q' : Point} {c e : ℝ} (h : Joined U n x y)
    (f : Principal n x p q a b) (g : Principal n y p' q' c e) :
    (a=c ∧ b=e) ∨ (a=e ∧ b=c) := by
  obtain ⟨γ,d,rfl,rfl,hg⟩ := h
  have cg : ContinuousOn γ (Icc (0:ℝ) 1) :=
    fun t ht => (hg t ht).2.1.continuousAt.continuousWithinAt
  have tr := uniform_transport s hc (isCompact_Icc.image_of_continuousOn cg)
    (image_subset_iff.mpr (fun t ht => (hg t ht).1))
  exact principal_rigidity s hg (tr.mono fun _ ht t h' => ht _ (mem_image_of_mem γ h')) f g

theorem trace_alone_insufficient :
    traceAt 0 2 0 = traceAt 1 1 0 ∧ traceAt 0 2 (1/4) ≠ traceAt 1 1 (1/4) := by
  norm_num [traceAt,bend]

theorem plane_straight : Straight Set.univ firstAxis (fun _ => xy 0 1)
    (fun _ => xyz 0 0 1) := by
  have h : divV (fun _ => xyz 0 0 1) = 0 := by
    funext y
    simp [divV, partialD]
  constructor
  · exact isOpen_univ
  · intro y _ i j
    fin_cases i <;> fin_cases j <;> norm_num [dyad,outer,firstAxis,xy,xyz]
  · exact plane_basis (fun _ => xy 1 0) (fun _ => xy 0 1)
      (by intro; rfl) (by intro; rfl)
  · exact differentiableOn_const _
  · intro y _
    simp [dot3, Fin.sum_univ_succ,xyz]
  · intro y _
    funext i
    simp [advect, partialD]
  rw [h]
  exact differentiableOn_const _

end
end Evans.Cartesian

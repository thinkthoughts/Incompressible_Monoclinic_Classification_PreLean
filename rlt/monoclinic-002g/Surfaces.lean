import Gauss

namespace Evans.Cartesian
noncomputable section
open Filter Set
open scoped Topology

variable {U : Set Point} {p q n u v : Field} {a b : Scalar} {x y : Point}

structure Geometry (U : Set Point) (u v n p q : Field) (a b : Scalar) : Prop where
  straight : Straight U u v n
  regular : ContDiffOn ℝ 1 n U
  chart : Chart U p q n a b

variable (g : Geometry U u v n p q a b)
include g

theorem alternatives (hx : x ∈ U) :
    (a x = 0 ∧ b x = 0) ∨ (a x = b x ∧ a x ≠ 0) ∨
    (a x = 0 ∧ b x ≠ 0) ∨ (a x ≠ 0 ∧ b x = 0) :=
  curvature_alternatives g.straight g.regular g.chart hx

omit g in
theorem prefix_joined {γ d : ℝ → Point}
    (h : ∀ t ∈ Icc (0:ℝ) 1, γ t ∈ U ∧ HasDerivAt γ (d t) t ∧ work n (γ t) (d t) = 0)
    {t : ℝ} (ht : t ∈ Icc (0:ℝ) 1) : Joined U n (γ 0) (γ t) := by
  refine ⟨fun s => γ (s*t), fun s => t • d (s*t), by simp, by simp, ?_⟩
  intro s hs
  have hm : s*t ∈ Icc (0:ℝ) 1 :=
    ⟨mul_nonneg hs.1 ht.1,(mul_le_of_le_one_right hs.1 ht.2).trans hs.2⟩
  obtain ⟨hu,hd,hz⟩ := h _ hm
  refine ⟨hu,?_,by rw [map_smul,hz,smul_zero]⟩
  simpa [Function.comp_def] using hd.scomp s ((hasDerivAt_id' s).mul_const t)

theorem fixed_labels (h : Joined U n x y) : a y = a x ∧ b y = b x := by
  obtain ⟨γ,d,rfl,rfl,hg⟩ := h
  have pairs (t : ℝ) (ht : t ∈ Icc (0:ℝ) 1) :=
    straight_rigidity g.straight g.regular (prefix_joined hg ht)
      (g.chart.principal _ (hg 0 (left_mem_Icc.mpr zero_le_one)).1)
      (g.chart.principal _ (hg t ht).1)
  have h1 := pairs 1 (right_mem_Icc.mpr zero_le_one)
  have eq : a (γ 1) = a (γ 0) := by
    by_contra ne
    have hc : ContinuousOn (a ∘ γ) (Icc (0:ℝ) 1) :=
      g.chart.da.continuousOn.comp (fun t ht => (hg t ht).2.1.continuousAt.continuousWithinAt)
        (fun t ht => (hg t ht).1)
    have hv := intermediate_value_uIcc (a := (0:ℝ)) (b := 1) (f := a ∘ γ)
      (by simpa [uIcc_of_le zero_le_one] using hc)
    rw [uIcc_of_le zero_le_one] at hv
    obtain ⟨t,ht,he⟩ := hv (show (a (γ 0)+a (γ 1))/2 ∈ uIcc (a (γ 0)) (a (γ 1)) by
      rw [mem_uIcc]; rcases le_total (a (γ 0)) (a (γ 1)) with h|h
      · left; constructor <;> linarith
      right; constructor <;> linarith)
    simp only [Function.comp_apply] at he
    apply ne
    rcases h1 with h|h
    · exact h.1.symm
    rcases pairs t ht with k|k <;> linarith
  exact ⟨eq,by rcases h1 with h|h <;> linarith⟩

omit g in
theorem freeze {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E]
    {F : Point → E} (h : Joined U n x y)
    (hz : ∀ z ∈ U, Joined U n x z → ∀ w, work n z w = 0 →
      ∀ (γ : ℝ → Point) (t : ℝ), γ t = z → HasDerivAt γ w t →
        HasDerivAt (F ∘ γ) 0 t) : F y = F x := by
  obtain ⟨γ,d,rfl,rfl,hg⟩ := h
  have hd (t : ℝ) (ht : t ∈ Icc (0:ℝ) 1) : HasDerivAt (F ∘ γ) 0 t :=
    hz _ (hg t ht).1 (prefix_joined hg ht) _ (hg t ht).2.2 γ t rfl (hg t ht).2.1
  apply (convex_Icc (0:ℝ) 1).is_const_of_fderivWithin_eq_zero (𝕜 := ℝ) (f := F ∘ γ)
    (fun t ht => (hd t ht).differentiableAt.differentiableWithinAt) _
    (right_mem_Icc.mpr zero_le_one) (left_mem_Icc.mpr zero_le_one)
  intro t ht
  have h' := (hd t ht).hasFDerivAt.hasFDerivWithinAt (s := Icc (0:ℝ) 1)
  rw [h'.fderivWithin (uniqueDiffOn_Icc zero_lt_one t ht)]
  ext
  simp

def leaf (U : Set Point) (n : Field) (x : Point) := {y | Joined U n x y}
def plane (m c : Point) := {y | dot3 m (y-c) = 0}
def sphere (c : Point) (R : ℝ) := {y | dot3 (y-c) (y-c) = R^2}
def tube (d c : Point) (R : ℝ) := {y | ∃ t : ℝ,
  dot3 d (y-(c+t • d)) = 0 ∧ dot3 (y-(c+t • d)) (y-(c+t • d)) = R^2}

omit g in
theorem end_mem (h : Joined U n x y) : y ∈ U := by
  obtain ⟨γ,d,rfl,rfl,hg⟩ := h
  exact (hg 1 (right_mem_Icc.mpr zero_le_one)).1

omit g in
theorem work_dot (m : Field) (w z : Point) : dot3 (m z) w = work m z w := by
  simp [dot3,work,ContinuousLinearMap.sum_apply]

omit g in
theorem radial_length {m : Point} (hm : dot3 m m = 1) (k : ℝ) :
    dot3 ((-k⁻¹) • m) ((-k⁻¹) • m) = |k⁻¹|^2 := by
  rw [sq_abs, ← mul_one (k⁻¹ ^ 2), ← hm]
  simp only [dot3,Pi.smul_apply,smul_eq_mul,Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i _
  ring

theorem tangent_split (hx : x ∈ U) (w : Point) (hw : work n x w = 0) :
    w = work p x w • p x + work q x w • q x := by
  simpa only [hw,zero_smul,add_zero] using
    (resolve_vector (a := a) (b := b) (p := p) (q := q) (g.chart.principal x hx) w)

theorem umbilic_constant (he : a x = b x) (h : Joined U n x y) :
    n y + a x • y = n x + a x • x := by
  apply freeze (F := fun z => n z + a x • z) h
  intro z hz j w hw γ t et hd
  subst z
  obtain ⟨ha,hb⟩ := fixed_labels g j
  have dn := (g.chart.dn.differentiableAt (g.chart.opened.mem_nhds hz)).hasFDerivAt
  have pr := g.chart.principal _ hz
  have e : fderiv ℝ n (γ t) w = -a x • w := by
    rw [tangent_split g hz w hw,map_add,map_smul,map_smul,pr.left,pr.right,ha,hb,← he,
      smul_add,smul_comm _ (-a x),smul_comm _ (-a x)]
  have d := (dn.comp_hasDerivAt t hd).add (hd.const_smul (a x))
  rw [e,neg_smul,neg_add_cancel] at d
  exact d

theorem plane_leaf (ha : a x = 0) (hb : b x = 0) : leaf U n x ⊆ plane (n x) x := by
  have same {z} (h : Joined U n x z) : n z = n x := by
    simpa [ha] using umbilic_constant g (ha.trans hb.symm) h
  intro z h
  have e : work n x z = work n x x := by
    apply freeze (F := work n x) h
    intro y _ hy w hw γ t _ hd
    have ew : work n y = work n x := by simp only [work,same hy]
    rw [ew] at hw
    simpa only [hw] using (work n x).hasFDerivAt.comp_hasDerivAt t hd
  change dot3 (n x) (z-x) = 0
  rw [work_dot,map_sub,e,sub_self]

def focus (n : Field) (k : ℝ) (z : Point) := z + k⁻¹ • n z

theorem sphere_leaf (he : a x = b x) (hk : a x ≠ 0) :
    leaf U n x ⊆ sphere (focus n (a x) x) |(a x)⁻¹| := by
  intro z h
  have eq := congrArg (fun w : Point => (a x)⁻¹ • w) (umbilic_constant g he h)
  simp only [smul_add,inv_smul_smul₀ hk] at eq
  have e : z - focus n (a x) x = -(a x)⁻¹ • n z := by
    unfold focus
    rw [add_comm x,← eq,neg_smul]
    abel
  change dot3 _ _ = _
  rw [e]
  exact radial_length (g.straight.unit _ (end_mem h)) _

theorem turns (hx : x ∈ U) (hne : a x ≠ b x) :
    along p q x = 0 ∧ along q p x = 0 ∧
    along p p x = a x • n x ∧ along q q x = b x • n x := by
  have hm := g.chart.opened.mem_nhds hx
  have ne : ∀ᶠ z in 𝓝 x, a z ≠ b z :=
    ((g.chart.da.differentiableAt hm).continuousAt.sub
      (g.chart.db.differentiableAt hm).continuousAt).eventually_ne
        (sub_ne_zero.mpr hne) |>.mono fun _ hy => sub_ne_zero.mp hy
  obtain ⟨V,i,ho,hv⟩ := mem_nhds_iff.mp (inter_mem hm ne)
  have sub : V ⊆ U := fun _ hy => (i hy).1
  have f := chart_restrict g.chart ho sub
  have st := stationary_frame (straight_restrict g.straight ho sub) (g.regular.mono sub)
    f (fun _ hy => (i hy).2)
  obtain ⟨hp,hq⟩ := codazzi f st hv hne
  refine ⟨hp,hq,principal_turn f st hv hne,?_⟩
  have h := f.principal x hv
  have eq := metric_rule ho hv f.dq f.dq
    (c := 1) (fun y hy => (work_self q y).trans (f.principal y hy).second) q
  have ep := metric_rule ho hv f.dp f.dq f.pq q
  rw [hq,map_zero,zero_add] at ep
  have en := metric_rule ho hv f.dn f.dq f.nq q
  rw [show along q n x = _ from h.right,map_smul,work_self,h.second,smul_eq_mul] at en
  simpa only [ep,show work q x (along q q x) = 0 by linarith,
    show work n x (along q q x) = b x by linarith,zero_smul,zero_add] using
    (resolve_vector (p := p) (q := q) (a := a) (b := b) h (along q q x))

omit g in
structure Axial (U : Set Point) (n D : Field) (x : Point) (k : ℝ) : Prop where
  nonzero : k ≠ 0
  unit : dot3 (D x) (D x) = 1
  regular : DifferentiableOn ℝ D U
  normal : ∀ y ∈ U, work D y (n y) = 0
  law : ∀ y ∈ U, Joined U n x y → ∀ w, work n y w = 0 →
    fderiv ℝ D y w = 0 ∧
    fderiv ℝ n y w = (-k) • (w - work D y w • D y)

theorem first_axis (hx : x ∈ U) (ha : a x = 0) (hb : b x ≠ 0) :
    Axial U n p x (b x) := by
  refine ⟨hb,(g.chart.principal x hx).first,g.chart.dp,
    fun z hz => (work_swap p n z).trans (g.chart.np z hz),?_⟩
  intro z hz j w hw
  obtain ⟨h1,h2⟩ := fixed_labels g j
  rw [ha] at h1
  obtain ⟨_,hq,hp,_⟩ := turns g hz (by rw [h1,h2]; exact Ne.symm hb)
  unfold along at hq hp
  have f := g.chart.principal z hz
  have e := tangent_split g hz w hw
  constructor
  · rw [e,map_add,map_smul,map_smul,hq,hp,h1,zero_smul,smul_zero,smul_zero,add_zero]
  have sub : w - work p z w • p z = work q z w • q z := by
    exact sub_eq_iff_eq_add.mpr (e.trans (add_comm _ _))
  rw [sub]
  conv_lhs => rw [e]
  rw [map_add,map_smul,map_smul,f.left,f.right,h1,h2,neg_zero,zero_smul,
    smul_zero,zero_add,smul_comm]

theorem second_axis (hx : x ∈ U) (ha : a x ≠ 0) (hb : b x = 0) :
    Axial U n q x (a x) := by
  refine ⟨ha,(g.chart.principal x hx).second,g.chart.dq,
    fun z hz => (work_swap q n z).trans (g.chart.nq z hz),?_⟩
  intro z hz j w hw
  obtain ⟨h1,h2⟩ := fixed_labels g j
  rw [hb] at h2
  obtain ⟨hp,_,_,hq⟩ := turns g hz (by rw [h1,h2]; exact ha)
  unfold along at hq hp
  have f := g.chart.principal z hz
  have e := tangent_split g hz w hw
  constructor
  · rw [e,map_add,map_smul,map_smul,hq,hp,h2,zero_smul,smul_zero,smul_zero,add_zero]
  have sub : w - work q z w • q z = work p z w • p z := sub_eq_iff_eq_add.mpr e
  rw [sub]
  conv_lhs => rw [e]
  rw [map_add,map_smul,map_smul,f.left,f.right,h1,h2,neg_zero,zero_smul,
    smul_zero,add_zero,smul_comm]

variable {D : Field} {k : ℝ}

theorem fixed_axis (ax : Axial U n D x k) (h : Joined U n x y) : D y = D x := by
  apply freeze h
  intro z hz j w hw γ t et hd
  subst z
  have dd := (ax.regular.differentiableAt (g.chart.opened.mem_nhds hz)).hasFDerivAt
  have d := dd.comp_hasDerivAt t hd
  rwa [(ax.law _ hz j w hw).1] at d

theorem projected_focus (ax : Axial U n D x k) (h : Joined U n x y) :
    focus n k y - work D x y • D x = focus n k x - work D x x • D x := by
  apply freeze (F := fun z => focus n k z - work D x z • D x) h
  intro z hz j w hw γ t et hd
  subst z
  have eq := (ax.law _ hz j w hw).2
  have e := fixed_axis g ax j
  have ew : work D (γ t) = work D x := by simp only [work,e]
  rw [ew,e] at eq
  have dn := (g.chart.dn.differentiableAt (g.chart.opened.mem_nhds hz)).hasFDerivAt
  have d := (hd.add ((dn.comp_hasDerivAt t hd).const_smul k⁻¹)).sub
    (((work D x).hasFDerivAt.comp_hasDerivAt t hd).smul_const (D x))
  rw [eq,neg_smul,smul_neg,inv_smul_smul₀ ax.nonzero] at d
  have zero : w + -(w - work D x w • D x) - work D x w • D x = 0 := by abel
  rw [zero] at d
  exact d

theorem cylinder_leaf (ax : Axial U n D x k) :
    leaf U n x ⊆ tube (D x) (focus n k x) |k⁻¹| := by
  intro z j
  have e := projected_focus g ax j
  have center : z - (focus n k x + (work D x z - work D x x) • D x) =
      -k⁻¹ • n z := by
    rw [sub_smul,neg_smul]
    have h : focus n k x = focus n k z - work D x z • D x + work D x x • D x :=
      (sub_eq_iff_eq_add.mp e.symm)
    rw [h]
    unfold focus
    abel
  refine ⟨work D x z - work D x x,?_⟩
  rw [center]
  have he := fixed_axis g ax j
  have hz := end_mem j
  refine ⟨?_,radial_length (g.straight.unit _ hz) k⟩
  rw [← he,work_dot,map_smul,ax.normal z hz,smul_zero]

def OnModel (S : Set Point) :=
  (∃ m c, dot3 m m = 1 ∧ S ⊆ plane m c) ∨
  (∃ c R, 0 < R ∧ S ⊆ sphere c R) ∨
  (∃ d c R, dot3 d d = 1 ∧ 0 < R ∧ S ⊆ tube d c R)

theorem reconstruct (hx : x ∈ U) : OnModel (leaf U n x) := by
  rcases alternatives g hx with ⟨ha,hb⟩|⟨he,hk⟩|⟨ha,hb⟩|⟨ha,hb⟩
  · exact Or.inl ⟨n x,x,g.straight.unit x hx,plane_leaf g ha hb⟩
  · exact Or.inr (Or.inl ⟨_,_,abs_pos.mpr (inv_ne_zero hk),sphere_leaf g he hk⟩)
  · have ax := first_axis g hx ha hb
    exact Or.inr (Or.inr ⟨_,_,_,ax.unit,abs_pos.mpr (inv_ne_zero hb),cylinder_leaf g ax⟩)
  have ax := second_axis g hx ha hb
  exact Or.inr (Or.inr ⟨_,_,_,ax.unit,abs_pos.mpr (inv_ne_zero ha),cylinder_leaf g ax⟩)

omit g in
theorem standard_cylinder (hx : x ∈ punctured) :
    leaf punctured radial x ⊆ tube (vertical x) (focus radial (-invR x) x) |(-invR x)⁻¹| := by
  have hc : ContDiffOn ℝ 1 radial punctured := fun y hy =>
    ((radial_regular hy).1.of_le (by norm_num)).contDiffWithinAt
  have geo : Geometry punctured vertical angular radial vertical angular 0 (-invR) :=
    ⟨cylinder_straight,hc,cylinder_chart⟩
  have hp : 0 < radiusSq x := hx
  exact cylinder_leaf geo (first_axis geo hx rfl (by simp [invR,(Real.sqrt_pos.mpr hp).ne']))

omit g in
theorem base_mem (hx : x ∈ U) : x ∈ leaf U n x := by
  exact ⟨fun _ => x,fun _ => 0,rfl,rfl,fun t _ => ⟨hx,hasDerivAt_const t x,map_zero _⟩⟩

omit g in
theorem cylinder_center (hx : x ∈ punctured) :
    focus radial (-invR x) x = xyz 0 0 (x 2) := by
  have ht : 0 < radiusSq x := hx
  have hn : invR x ≠ 0 := inv_ne_zero (Real.sqrt_pos.mpr ht).ne'
  funext i
  fin_cases i <;> simp [focus,radial,xy,xyz,← mul_assoc,hn]

omit g in
theorem constant_radius (hx : x ∈ punctured) (h : Joined punctured radial x y) :
    radiusSq y = radiusSq x := by
  obtain ⟨t,ht,he⟩ := standard_cylinder hx h
  rw [cylinder_center hx] at ht he
  have hp : 0 < radiusSq x := hx
  rw [sq_abs,invR,inv_neg,inv_inv,neg_sq,Real.sq_sqrt hp.le] at he
  simp [vertical,dot3,Fin.sum_univ_succ,xyz] at ht he
  unfold radiusSq
  rw [ht] at he
  simpa [add_assoc] using he

omit g in
theorem separate_shells : ¬ Joined punctured radial (xy 1 0) (xy 2 0) := by
  intro h
  have e := constant_radius (show xy 1 0 ∈ punctured by norm_num [punctured,radiusSq,xy]) h
  norm_num [radiusSq,xy] at e

end
end Evans.Cartesian

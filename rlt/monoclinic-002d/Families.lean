import Frame
import Mathlib.Analysis.SpecialFunctions.Sqrt

namespace Evans.Cartesian
noncomputable section
open Filter

abbrev Profile := ℝ → ℝ
def SmoothPos (f : Profile) := ∀ t : ℝ, 0 < t → DifferentiableAt ℝ f t

def xyz (a b c : ℝ) : Point := fun i => if i = 0 then a else if i = 1 then b else c
def spin (A B C : Profile) : Field := fun x =>
  let t := radiusSq x
  xyz (A t * x 0 - B t * x 1) (A t * x 1 + B t * x 0) (C t)

def jet (A B : Profile) (a b c : ℝ) (x : Point) (j : Axis) : Point :=
  let t := radiusSq x
  let u := axis j 0
  let v := axis j 1
  let d := 2*(x 0*u + x 1*v)
  xyz (a*d*x 0 + A t*u - (b*d*x 1 + B t*v))
      (a*d*x 1 + A t*v + (b*d*x 0 + B t*u)) (c*d)

variable {A B C : Profile} {a b c : ℝ} {x : Point}

theorem spin_jet (ha : HasDerivAt A a (radiusSq x)) (hb : HasDerivAt B b (radiusSq x))
    (hc : HasDerivAt C c (radiusSq x)) (i j : Axis) :
    HasPartial j (fun y => spin A B C y i) x (jet A B a b c x j i) := by
  have d := hasDerivAt_pi.mp (line_velocity x j)
  have dr : HasDerivAt (fun t => radiusSq (line x j t))
      (2*(x 0*axis j 0 + x 1*axis j 1)) (x j) := by
    convert ((d 0).mul (d 0)).add ((d 1).mul (d 1)) using 1
    simp only [line_self, smul_eq_mul]
    ring
  have comp (f : Profile) (v : ℝ) (h : HasDerivAt f v (radiusSq x)) :=
    HasDerivAt.comp (x j) (show HasDerivAt f v (radiusSq (line x j (x j))) by simpa) dr
  have da := comp A a ha
  have db := comp B b hb
  fin_cases i
  · simpa [HasPartial, spin, xyz, jet, Function.comp_def] using
      (da.mul (d 0)).sub (db.mul (d 1))
  · simpa [HasPartial, spin, xyz, jet, Function.comp_def] using
      (da.mul (d 1)).add (db.mul (d 0))
  · exact comp C c hc

theorem spin_force (ha : HasDerivAt A a (radiusSq x)) (hb : HasDerivAt B b (radiusSq x))
    (hc : HasDerivAt C c (radiusSq x)) :
    let t := radiusSq x
    let p := A t
    let q := B t
    let u := 3*p^2 - q^2 + 4*t*p*a
    let v := 4*p*q + 2*t*(p*b+q*a)
    ForceAt (dyad (spin A B C)) x
      (xyz (u*x 0-v*x 1) (u*x 1+v*x 0) (2*t*p*c + (2*p+2*t*a)*C t)) := by
  have h : PartialsAt (spin A B C) x :=
    fun i j => (spin_jet ha hb hc i j).differentiableAt
  have hd (i j : Axis) : partialD j (fun y => spin A B C y i) x = jet A B a b c x j i :=
    HasDerivAt.deriv (spin_jet ha hb hc i j)
  refine ⟨(outer_force h h).1, (outer_force h h).2.trans ?_⟩
  funext i
  fin_cases i <;> simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, advect, divV,
    Fin.sum_univ_succ, hd] <;> simp [spin, jet, xyz, axis, Pi.single_apply, radiusSq] <;> ring

theorem spin_test {T : Tensor}
    (hf : ∀ x ∈ punctured, ForceAt T x (spin A B 0 x))
    (hd : ∀ t : ℝ, 0 < t → ∃ a b, HasDerivAt A a t ∧ HasDerivAt B b t ∧ b*t+B t=0) :
    Test punctured T := by
  have h {y : Point} (hy : y ∈ punctured) {a b : ℝ}
      (ha : HasDerivAt A a (radiusSq y)) (hb : HasDerivAt B b (radiusSq y)) (i j : Axis) :
      HasPartial j (fun z => divT T z i) y (jet A B a b 0 y j i) := by
    apply (spin_jet ha hb (show HasDerivAt (0 : Profile) 0 (radiusSq y) from
      hasDerivAt_const _ _) i j).congr_of_eventuallyEq
    have hm := (line_velocity y j).continuousAt.preimage_mem_nhds
      (punctured_open.mem_nhds (show line y j (y j) ∈ punctured by simpa))
    filter_upwards [hm] with t ht
    exact congrFun (hf _ ht).2 i
  constructor
  · intro y hy
    obtain ⟨a,b,ha,hb,_⟩ := hd (radiusSq y) hy
    exact ⟨⟨(hf _ hy).1,rfl⟩, fun i j => (h hy ha hb i j).differentiableAt⟩
  intro y hy
  obtain ⟨a,b,ha,hb,he⟩ := hd (radiusSq y) hy
  have d (i j : Axis) : partialD j (fun z => divT T z i) y = jet A B a b 0 y j i :=
    HasDerivAt.deriv (h hy ha hb i j)
  funext i
  have e (i : Axis) : curl (divT T) y i = jet A B a b 0 y (i+1) (i+2) -
      jet A B a b 0 y (i+2) (i+1) := by rw [curl,d,d]
  rw [e]
  unfold radiusSq at he
  fin_cases i
  · change jet A B a b 0 y 1 2 - jet A B a b 0 y 2 1 = 0
    simp [jet, xyz, axis, Pi.single_apply]
  · change jet A B a b 0 y 2 0 - jet A B a b 0 y 0 2 = 0
    simp [jet, xyz, axis, Pi.single_apply]
  change jet A B a b 0 y 0 1 - jet A B a b 0 y 1 0 = 0
  simp [jet, xyz, axis, Pi.single_apply, radiusSq]
  linear_combination 2*he

def scaled (k : ℝ) : Profile := fun t => k / Real.sqrt t
def polar (p q : ℝ) := spin (scaled p) (scaled q) 0

theorem scaled_deriv (p : ℝ) {t : ℝ} (ht : 0 < t) :
    HasDerivAt (scaled p) (-(scaled p t)/(2*t)) t := by
  have hn := (Real.sqrt_pos.mpr ht).ne'
  convert (hasDerivAt_const t p).div ((hasDerivAt_id' t).sqrt ht.ne') hn using 1
  unfold scaled
  field_simp
  left; ring

theorem polar_force (p q : ℝ) (hx : x ∈ punctured) :
    ForceAt (dyad (polar p q)) x
      (spin (fun t => (p^2-q^2)/t) (fun t => 2*p*q/t) 0 x) := by
  have ht : 0 < radiusSq x := hx
  have h := spin_force (scaled_deriv p ht) (scaled_deriv q ht)
    (show HasDerivAt (0 : Profile) 0 (radiusSq x) from hasDerivAt_const _ _)
  have hn := (Real.sqrt_pos.mpr ht).ne'
  refine ⟨h.1, h.2.trans ?_⟩
  simp only [spin, scaled, Pi.zero_apply, mul_zero, add_zero]
  have alg (t r : ℝ) (ht : 0 < t) (hr : r ≠ 0) (he : r^2=t) :
      3*(p/r)^2-(q/r)^2+4*t*(p/r)*(-(p/r)/(2*t)) = (p^2-q^2)/t ∧
      4*(p/r)*(q/r)+2*t*((p/r)*(-(q/r)/(2*t))+(q/r)*(-(p/r)/(2*t))) = 2*p*q/t := by
    subst t
    constructor <;> field_simp <;> ring
  obtain ⟨hu,hv⟩ := alg _ _ ht hn (Real.sq_sqrt ht.le)
  rw [hu,hv]

theorem polar_test (p q : ℝ) : Test punctured (dyad (polar p q)) := by
  apply spin_test (fun _ hx => polar_force p q hx)
  intro t ht
  refine ⟨_,_,(hasDerivAt_const t (p^2-q^2)).div (hasDerivAt_id' t) ht.ne',
    (hasDerivAt_const t (2*p*q)).div (hasDerivAt_id' t) ht.ne', ?_⟩
  field_simp
  ring

theorem polar_basis : BasisTests punctured (polar 1 0) (polar 0 1) := by
  apply (basis_directions punctured_open).mpr
  intro p q
  have he : p • polar 1 0 + q • polar 0 1 = polar p q := by
    funext x i
    fin_cases i <;> simp [polar, spin, xyz, scaled, div_eq_mul_inv] <;> ring
  rw [he]
  exact polar_test p q

theorem polar_diagonal (hx : x ∈ punctured) :
    ForceAt (dyad (polar 1 1)) x ((2:ℝ) • vortex x) := by
  have h := polar_force 1 1 hx
  refine ⟨h.1,h.2.trans ?_⟩
  funext i
  fin_cases i <;> simp [spin, vortex, xy, xyz, div_eq_mul_inv] <;> ring

theorem polar_obstruction : ¬ ∃ p, PressureOn punctured (divT (dyad (polar 1 1))) p := by
  rintro ⟨p,hp⟩
  apply vortex_no_pressure
  refine ⟨fun x => (2:ℝ)⁻¹ * p x, fun x hx => ?_⟩
  have h := hp x hx
  rw [show work (divT (dyad (polar 1 1))) x = (2:ℝ) • work vortex x by
    simp only [work, (polar_diagonal hx).2, Pi.smul_apply, Finset.smul_sum, smul_smul, smul_eq_mul]] at h
  simpa using h.const_smul ((2:ℝ)⁻¹)

theorem shell_force (hb : SmoothPos B) (hc : SmoothPos C) (hx : x ∈ punctured) :
    ForceAt (dyad (spin 0 B C)) x (spin (fun t => -(B t)^2) 0 0 x) := by
  have h := spin_force (show HasDerivAt (0 : Profile) 0 (radiusSq x) from hasDerivAt_const _ _)
    (hb _ hx).hasDerivAt (hc _ hx).hasDerivAt
  simpa [spin] using h

theorem shell_test (hb : SmoothPos B) (hc : SmoothPos C) :
    Test punctured (dyad (spin 0 B C)) := by
  apply spin_test (fun _ hx => shell_force hb hc hx)
  intro t ht
  exact ⟨_,0,((hb t ht).hasDerivAt.pow 2).neg,hasDerivAt_const _ _,by simp⟩

def cylinder (f g : Profile) := spin 0 (fun t => f t / Real.sqrt t) g

theorem cylinder_basis {f g k l : Profile}
    (hf : SmoothPos f) (hg : SmoothPos g) (hk : SmoothPos k) (hl : SmoothPos l) :
    BasisTests punctured (cylinder f g) (cylinder k l) := by
  apply (basis_directions punctured_open).mpr
  intro a b
  let m := fun t => (a*f t+b*k t) / Real.sqrt t
  let n := fun t => a*g t+b*l t
  have he : a • cylinder f g + b • cylinder k l = spin 0 m n := by
    funext x i
    fin_cases i <;> simp [cylinder, spin, m, n, xyz, div_eq_mul_inv] <;> ring
  rw [he]
  apply shell_test
  · intro t ht
    exact (((hf t ht).const_mul a).add ((hk t ht).const_mul b)).div
      ((hasDerivAt_id' t).sqrt ht.ne').differentiableAt (Real.sqrt_pos.mpr ht).ne'
  intro t ht
  exact ((hg t ht).const_mul a).add ((hl t ht).const_mul b)

theorem plane_basis (u v : ℝ → Point) (hu : ∀ t, u t 2 = 0) (hv : ∀ t, v t 2 = 0) :
    BasisTests Set.univ (fun y => u (y 2)) (fun y => v (y 2)) := by
  have z {T : Tensor} (h : ∀ x, ForceAt T x 0) : Test Set.univ T := by
    have he : divT T = 0 := funext fun x => (h x).2
    constructor
    · intro x _
      refine ⟨⟨(h x).1,rfl⟩,?_⟩
      rw [he]
      exact fun _ _ => differentiableAt_const _
    rw [he]
    intro x _
    funext i
    simp [curl, partialD]
  have h := P_forces u v hu hv
  exact ⟨z (fun x => (h x).1), z (fun x => (h x).2.1), z (fun x => (h x).2.2)⟩

theorem polar_local (hx : x ∈ punctured) :
    ∃ ε > 0, ∃ p, PressureOn (Metric.ball x ε) (divT (dyad (polar 1 1))) p := by
  obtain ⟨r,hr,hu⟩ := Metric.mem_nhds_iff.mp (punctured_open.mem_nhds hx)
  obtain ⟨s,hs,p,hp⟩ := local_vortex hx
  refine ⟨min r s,lt_min hr hs,fun y => (2:ℝ) * p y, fun y hy => ?_⟩
  have h := hp y (Metric.ball_subset_ball (min_le_right r s) hy)
  have hm := hu (Metric.ball_subset_ball (min_le_left r s) hy)
  rw [show work (divT (dyad (polar 1 1))) y = (2:ℝ) • work vortex y by
    simp only [work, (polar_diagonal hm).2, Pi.smul_apply, Finset.smul_sum, smul_smul,
      smul_eq_mul]]
  exact h.const_smul (2:ℝ)

theorem polar_mixed (hx : x ∈ punctured) :
    ForceAt (mixed (polar 1 0) (polar 0 1)) x ((2:ℝ) • vortex x) := by
  obtain ⟨hu,hv,hm⟩ := polar_basis
  have he : polar 1 0 + polar 0 1 = polar 1 1 := by
    funext y i
    fin_cases i <;> simp [polar, spin, xyz, scaled, sub_eq_add_neg]
  have hz : divT (dyad (polar 1 0)) x + divT (dyad (polar 0 1)) x = 0 := by
    rw [(polar_force 1 0 hx).2,(polar_force 0 1 hx).2]
    funext i
    fin_cases i <;> simp [spin, xyz, div_eq_mul_inv]
  have ht := hu.combine punctured_open hv 1 1
  simp only [one_smul] at ht
  have h := (div_combine 1 1 ht.1 hm.1 hx).2
  have h' := (div_combine 1 1 hu.1 hv.1 hx).2
  simp only [one_smul] at h h'
  rw [← polarisation,he,(polar_diagonal hx).2,h',hz,zero_add] at h
  exact ⟨(hm.1 x hx).1.1,h.symm⟩

theorem axis_excluded (z : ℝ) : xyz 0 0 z ∉ punctured := by
  simp [punctured, radiusSq, xyz]

end
end Evans.Cartesian

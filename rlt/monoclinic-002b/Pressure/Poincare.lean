import Pressure.Ray
import Mathlib.Analysis.Calculus.ParametricIntervalIntegral
import Mathlib.Analysis.Calculus.FDeriv.Symmetric
import Mathlib.Analysis.Calculus.ContDiff.Basic
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus

namespace Evans.Cartesian
noncomputable section
open Set Filter MeasureTheory Metric
open scoped Topology Interval

variable {U : Set Point} {F : Field} {p q : Scalar}

theorem pressure_closed (ho : IsOpen U) (hd : DifferentiableOn ℝ (work F) U)
    (hp : PressureOn U F p) : ClosedOn U F := by
  intro x hx
  have h := hd.differentiableAt (ho.mem_nhds hx)
  apply (curl_iff_symm h).mpr
  exact second_derivative_symmetric_of_eventually_of_real
    (eventually_of_mem (ho.mem_nhds hx) hp) h.hasFDerivAt

theorem pressure_unique (ho : IsOpen U) (hc : IsPreconnected U)
    (hp : PressureOn U F p) (hq : PressureOn U F q) :
    ∃ a, U.EqOn p (q · + a) :=
  ho.exists_eq_add_of_fderiv_eq (𝕜 := ℝ) hc
    (fun x hx => (hp x hx).differentiableAt.differentiableWithinAt)
    (fun x hx => (hq x hx).differentiableAt.differentiableWithinAt)
    (fun x hx => (hp x hx).fderiv.trans (hq x hx).fderiv.symm)

def potential (F : Field) (c x : Point) := ∫ t in (0:ℝ)..1, integrand (work F) c x t

set_option maxHeartbeats 600000 in
theorem segment_pressure (ho : IsOpen U) (hv : Convex ℝ U)
    (hr : ContDiffOn ℝ 1 (work F) U) (hz : ClosedOn U F)
    {c : Point} (hc : c ∈ U) : PressureOn U F (potential F c) := by
  intro x hx
  let ω := work F
  let I := Icc (0:ℝ) 1
  have hd : ∀ y ∈ U, DifferentiableAt ℝ ω y :=
    fun _ hy => (hr.differentiableOn le_rfl).differentiableAt (ho.mem_nhds hy)
  have hi (y : Point) (hy : y ∈ U) :
      IntervalIntegrable (integrand ω c y) volume 0 1 := by
    apply ContinuousOn.intervalIntegrable_of_Icc zero_le_one
    have h : Continuous (ray c y) := by unfold ray; fun_prop
    exact (hr.continuousOn.comp h.continuousOn
      (fun _ ht => ray_mem hv hc hy ht)).clm_apply continuousOn_const
  obtain ⟨ε, he, hu⟩ := nhds_basis_closedBall.mem_iff.mp (ho.mem_nhds hx)
  let K := closedBall x ε ×ˢ I
  let r : Point × ℝ → Point := fun z => ray c z.1 z.2
  have cr : Continuous r := by unfold r ray; fun_prop
  have mr : MapsTo r K U := fun _ hz' => ray_mem hv hc (hu hz'.1) hz'.2
  have cs : ContinuousOn (fun z : Point × ℝ => slope ω c z.1 z.2) K := by
    have h1 := hr.continuousOn.comp cr.continuousOn mr
    have h2 := (hr.continuousOn_fderiv_of_isOpen ho le_rfl).comp cr.continuousOn mr
    exact h1.add (continuous_snd.continuousOn.smul
      (h2.clm_apply (continuous_fst.sub continuous_const).continuousOn))
  have ck : IsCompact K := (isCompact_closedBall x ε).prod isCompact_Icc
  obtain ⟨M,hM⟩ := ck.exists_bound_of_continuousOn cs
  have hsi : IntervalIntegrable (slope ω c x) volume 0 1 := by
    apply ContinuousOn.intervalIntegrable_of_Icc zero_le_one
    have cg : Continuous (fun t : ℝ => (x,t)) := continuous_const.prodMk continuous_id
    have mg : MapsTo (fun t : ℝ => (x,t)) I K := fun _ ht => ⟨mem_closedBall_self he.le, ht⟩
    have hg := cs.comp cg.continuousOn mg
    exact hg
  have incl : Ι (0:ℝ) 1 ⊆ I := by
    simpa [I, uIcc_of_le zero_le_one] using
      (uIoc_subset_uIcc (a := (0:ℝ)) (b := 1))
  have h := intervalIntegral.hasFDerivAt_integral_of_dominated_of_fderiv_le
    (𝕜 := ℝ) (F := integrand ω c) (F' := slope ω c) (bound := fun _ => M) he
    (eventually_of_mem (ho.mem_nhds hx) fun y hy =>
      (intervalIntegrable_iff.mp (hi y hy)).aestronglyMeasurable)
    (hi x hx) (intervalIntegrable_iff.mp hsi).aestronglyMeasurable
    (Eventually.of_forall fun t ht y hy => hM (y,t) ⟨ball_subset_closedBall hy, incl ht⟩)
    intervalIntegrable_const
    (Eventually.of_forall fun t ht y hy => by
      have hm := ray_mem hv hc (hu (ball_subset_closedBall hy)) (incl ht)
      exact endpoint_derivative (hd _ hm) ((curl_iff_symm (hd _ hm)).mp (hz _ hm)))
  have ft := intervalIntegral.integral_eq_sub_of_hasDerivAt
    (f := fun t => t • ω (ray c x t))
    (fun t ht => time_derivative (hd _ (ray_mem hv hc hx
      (by simpa [uIcc_of_le zero_le_one] using ht)))) hsi
  rw [ft] at h
  simpa [ray, potential, ω] using h

theorem pressure_test (ho : IsOpen U) (hv : Convex ℝ U)
    (hr : ContDiffOn ℝ 1 (work F) U) :
    (∃ p, PressureOn U F p) ↔ ClosedOn U F := by
  constructor
  · rintro ⟨p,hp⟩
    exact pressure_closed ho (hr.differentiableOn le_rfl) hp
  intro hz
  by_cases h : U.Nonempty
  · obtain ⟨c,hc⟩ := h
    exact ⟨_, segment_pressure ho hv hr hz hc⟩
  exact ⟨0, fun x hx => (h ⟨x,hx⟩).elim⟩

theorem three_dyads (ho : IsOpen U) (hv : Convex ℝ U) (a b : Field)
    (ha : ContDiffOn ℝ 1 (work (divT (dyad a))) U)
    (hb : ContDiffOn ℝ 1 (work (divT (dyad b))) U)
    (hs : ContDiffOn ℝ 1 (work (divT (dyad (a+b)))) U) :
    ((∃ p, PressureOn U (divT (dyad a)) p) ∧
     (∃ q, PressureOn U (divT (dyad b)) q) ∧
     (∃ s, PressureOn U (divT (dyad (a+b))) s)) ↔
    ClosedOn U (divT (dyad a)) ∧ ClosedOn U (divT (dyad b)) ∧
    ClosedOn U (divT (dyad (a+b))) := by
  rw [pressure_test ho hv ha, pressure_test ho hv hb, pressure_test ho hv hs]

end
end Evans.Cartesian

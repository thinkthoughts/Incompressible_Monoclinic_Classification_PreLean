import Pressure.Coordinates

namespace Evans.Cartesian
noncomputable section

def ray (c x : Point) (t : ℝ) := c + t • (x-c)
def integrand (ω : Form) (c x : Point) (t : ℝ) := ω (ray c x t) (x-c)
def slope (ω : Form) (c x : Point) (t : ℝ) : Covector :=
  ω (ray c x t) + t • fderiv ℝ ω (ray c x t) (x-c)

variable {ω : Form} {c x : Point} {t : ℝ}

theorem ray_mem {U : Set Point} (hv : Convex ℝ U) (hc : c ∈ U) (hx : x ∈ U)
    (ht : t ∈ Set.Icc (0:ℝ) 1) : ray c x t ∈ U := by
  have h := hv hc hx (sub_nonneg.mpr ht.2) ht.1 (sub_add_cancel 1 t)
  rw [sub_smul, one_smul] at h
  unfold ray
  rw [smul_sub, ← add_sub_assoc, add_comm c, add_sub_assoc, add_comm]
  exact h

theorem endpoint_derivative (hd : DifferentiableAt ℝ ω (ray c x t))
    (hs : ∀ v w, fderiv ℝ ω (ray c x t) v w = fderiv ℝ ω (ray c x t) w v) :
    HasFDerivAt (fun y => integrand ω c y t) (slope ω c x t) x := by
  have hx := (hasFDerivAt_id (𝕜 := ℝ) x).sub_const c
  have hr := (hx.const_smul t).const_add c
  have h := (hd.hasFDerivAt.comp x hr).clm_apply hx
  convert h using 1
  ext v
  simp [slope, ContinuousLinearMap.flip_apply]
  rw [hs x v, hs c v]
  rfl

theorem time_derivative (hd : DifferentiableAt ℝ ω (ray c x t)) :
    HasDerivAt (fun s => s • ω (ray c x s)) (slope ω c x t) t := by
  have hr := ((hasDerivAt_id' t).smul_const (x-c)).const_add c
  simp only [one_smul] at hr
  have h := (hasDerivAt_id' t).smul (hd.hasFDerivAt.comp_hasDerivAt t hr)
  simpa [Function.comp_def,slope,ray,add_comm] using h

end
end Evans.Cartesian

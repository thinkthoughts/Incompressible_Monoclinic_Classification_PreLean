import Init

/- Three Cartesian coordinates. At a fixed point, d j f represents the
   j-th partial of a scalar field. Each theorem lists the rules it needs. -/
namespace Evans

abbrev Axis := Fin 3
abbrev Point (K : Type) := Axis → K
abbrev Scalar (K : Type) := Point K → K
abbrev Field (K : Type) := Point K → Axis → K
abbrev Tensor (K : Type) := Point K → Axis → Axis → K

variable {K : Type} [Add K]

def sum3 (f : Axis → K) := (f 0 + f 1) + f 2
def divT (d : Axis → Scalar K → K) (T : Tensor K) (i : Axis) :=
  sum3 fun j => d j (fun y => T y i j)

def dyad [Mul K] (a : Field K) : Tensor K := fun x i j => a x i * a x j

theorem div_dyad [Mul K] (a : Field K) (x : Point K) (d : Axis → Scalar K → K)
    (product : ∀ i j, d j (fun y => a y i * a y j) =
      a x j * d j (fun y => a y i) + a x i * d j (fun y => a y j))
    (shuffle : ∀ b c e f : K, b + c + (e + f) = b + e + (c + f))
    (dist : ∀ b c e : K, b * (c + e) = b*c + b*e)
    (i : Axis) :
    divT d (dyad a) i =
      sum3 (fun j => a x j * d j (fun y => a y i)) +
      a x i * sum3 (fun j => d j (fun y => a y j)) := by
  unfold divT dyad sum3
  simp only [product, dist]
  rw [shuffle (a x 0 * _) (a x i * _) (a x 1 * _) (a x i * _)]
  exact shuffle _ _ _ _

/-- On a plane profile the pressure is the normal stress component.
    Horizontal derivatives of height profiles and derivatives of zero vanish. -/
theorem plane_pressure [Zero K] (T : K → Axis → Axis → K)
    (d : Axis → Scalar K → K)
    (horizontal : ∀ j : Axis, j ≠ 2 → ∀ f : K → K, d j (fun x => f (x 2)) = 0)
    (dzero : d 2 (fun _ => 0) = 0)
    (zero_add : ∀ x : K, 0 + x = x)
    (block : ∀ z i, i ≠ 2 → T z i 2 = 0)
    (i : Axis) :
    divT d (fun y => T (y 2)) i = d i (fun y => T (y 2) 2 2) := by
  simp only [divT, sum3]
  erw [horizontal 0 (by decide) (fun z => T z i 0),
      horizontal 1 (by decide) (fun z => T z i 1), zero_add, zero_add]
  by_cases hi : i = 2
  · subst i
    rfl
  · have h : (fun y : Point K => T (y 2) i 2) = (fun _ => 0) :=
      funext fun y => block (y 2) i hi
    erw [h, dzero, horizontal i hi (fun z => T z 2 2)]

/-- Polarisation recovers the full mixed dyad, with no factor of one half. -/
theorem polarisation [Mul K] (a b : Field K)
    (left : ∀ x y z : K, x * (y+z) = x*y + x*z)
    (right : ∀ x y z : K, (x+y) * z = x*z + y*z)
    (regroup : ∀ x y z w : K, x+y+(z+w) = x+w+(y+z))
    (p : Point K) (i j : Axis) :
    dyad (fun y k => a y k + b y k) p i j =
      dyad a p i j + dyad b p i j + (a p i*b p j + b p i*a p j) := by
  unfold dyad
  rw [right, left, left, regroup]

/-- Every tangential plane stress depending on height has zero divergence. -/
theorem plane_zero [Zero K] (T : K → Axis → Axis → K)
    (d : Axis → Scalar K → K)
    (horizontal : ∀ j : Axis, j ≠ 2 → ∀ f : K → K, d j (fun x => f (x 2)) = 0)
    (dzero : d 2 (fun _ => 0) = 0)
    (zero_add : ∀ x : K, 0 + x = x)
    (tangent : ∀ z i, T z i 2 = 0)
    (i : Axis) : divT d (fun y => T (y 2)) i = 0 := by
  rw [plane_pressure T d horizontal dzero zero_add (fun z j _ => tangent z j)]
  by_cases hi : i = 2
  · subst i
    simp only [tangent, dzero]
  · exact horizontal i hi (fun z => T z 2 2)

/-- In row P the two horizontal vectors may change arbitrarily with height.
    Each of the three frame forces vanishes, even before taking its curl. -/
theorem P_forces [Zero K] [Mul K] (u v : K → Axis → K)
    (hu : ∀ z, u z 2 = 0) (hv : ∀ z, v z 2 = 0)
    (d : Axis → Scalar K → K)
    (horizontal : ∀ j : Axis, j ≠ 2 → ∀ f : K → K, d j (fun x => f (x 2)) = 0)
    (dzero : d 2 (fun _ => 0) = 0)
    (zero_add : ∀ x : K, 0 + x = x) (mul_zero : ∀ x : K, x * 0 = 0)
    (i : Axis) :
    divT d (dyad (fun y => u (y 2))) i = 0 ∧
    divT d (dyad (fun y => v (y 2))) i = 0 ∧
    divT d (fun y j k => u (y 2) j * v (y 2) k + v (y 2) j * u (y 2) k) i = 0 := by
  refine ⟨plane_zero (fun z j k => u z j * u z k) d horizontal dzero zero_add ?_ i,
    plane_zero (fun z j k => v z j * v z k) d horizontal dzero zero_add ?_ i,
    plane_zero (fun z j k => u z j * v z k + v z j * u z k)
      d horizontal dzero zero_add ?_ i⟩
  all_goals intros; simp only [hu, hv, mul_zero, zero_add]

end Evans
#print axioms Evans.div_dyad
#print axioms Evans.plane_pressure
#print axioms Evans.polarisation

#print axioms Evans.plane_zero
#print axioms Evans.P_forces

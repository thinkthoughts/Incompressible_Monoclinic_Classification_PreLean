/- Proposition specifications only. No declarations asserting the results.
   See CONTRACT.md for required interpretations of the parameters. -/
namespace Monoclinic001D

structure Material where
  Ball : Type
  Law : Ball → Type
  Pressure : Ball → Type
  balance : (D : Ball) → Law D → Pressure D → Prop
  experiment : (D : Ball) → Fin 44 → Law D
  small : Ball → Prop
  atlas : Ball → Prop

def Universal (M : Material) (D : M.Ball) : Prop :=
  ∀ W : M.Law D, ∃ p : M.Pressure D, M.balance D W p

def Laws44 (M : Material) : Prop :=
  ∀ D : M.Ball, Universal M D ↔
    ∀ i : Fin 44, ∃ p : M.Pressure D, M.balance D (M.experiment D i) p

def Restore (M : Material) : Prop :=
  ∀ D : M.Ball, M.small D → (Universal M D ↔ M.atlas D)

structure Isotropic where
  Patch : Type
  Energy : Patch → Type
  Pressure : Patch → Type
  balance : (D : Patch) → Energy D → Pressure D → Prop
  localFamilies : Patch → Prop

def Imported (I : Isotropic) : Prop :=
  ∀ D : I.Patch, (∀ W : I.Energy D, ∃ p : I.Pressure D, I.balance D W p) ↔
    I.localFamilies D

structure Frame where
  Domain : Type
  curlDivUZero : Prop
  curlDivVZero : Prop
  curlDivMixedZero : Prop
  twistZero : Prop
  straight : Prop
  leaves : Prop
  plane : Domain → Prop
  polar : Domain → Prop
  shell : Domain → Prop

def Tests (F : Frame) : Prop :=
  F.curlDivUZero ∧ F.curlDivVZero ∧ F.curlDivMixedZero

def LocalRows (F : Frame) : Prop :=
  ∀ x : F.Domain, F.plane x ∨ F.polar x ∨ F.shell x

def Frames (F : Frame) : Prop :=
  (Tests F → F.twistZero ∧ F.straight ∧ F.leaves ∧ LocalRows F) ∧
  (LocalRows F → Tests F)

end Monoclinic001D

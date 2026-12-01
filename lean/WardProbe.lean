import YM.Massive.Target.Statement

/-! Smeared operator identity at the Wightman interface of the release.
    This file needs only the target statements and has explicit physical
    witnesses as hypotheses; ReleaseChannels.lean extracts them from the
    submitted existence theorem. -/

set_option autoImplicit false
noncomputable section
namespace YM.Massive.PionGap
open Function Filter QCD QCD.Lat Lattice Wilson UV Fields
open scoped Topology BigOperators ComplexOrder

theorem divergence_in_reconstruction {F : Fields} {R : Reconstruction F}
    {S : Fields.Kernel F} (h : R.Theory S)
    (J : Axis → F.W) (X : F.W) (b : ℝ)
    (hdiv : Signals.divergence F J = (b : ℂ) • X) (f : YM.Boundary.Test4) :
    (b : ℂ) • (R.φ X f) =
    ∑ a, (-(if a = timeAxis then Complex.I else 1)) •
      R.φ (J a) (Reconstruction.direction a f) := by
  have eq := congrArg (fun x : F.W => R.φ x f) hdiv
  simpa only [Signals.divergence, map_sum, LinearMap.sum_apply, map_smul,
    LinearMap.smul_apply, h.derivative] using eq.symm

theorem reconstructed_pcac {F : Fields} {R : Reconstruction F}
    {S : Fields.Kernel F} (h : R.Theory S) {A : MassFields} {s : Signals}
    (pairs : s.PCAC F A) (i j : Copies) (hij : i ≠ j) (f : YM.Boundary.Test4) :
    (((s.bMass i+s.bMass j : ℝ) : ℂ)) • R.φ (s.renP F A i j) f =
    ∑ a, (-(if a=timeAxis then Complex.I else 1)) •
      R.φ (A.axial F i j a) (Reconstruction.direction a f) :=
  divergence_in_reconstruction h _ _ _ ((pairs.pairs i j hij).pcac) f

theorem reconstructed_vector {F : Fields} {R : Reconstruction F}
    {S : Fields.Kernel F} (h : R.Theory S) {A : MassFields} {s : Signals}
    (pairs : s.PCAC F A) (i j : Copies) (hij : i ≠ j) (f : YM.Boundary.Test4) :
    (((s.bMass i-s.bMass j : ℝ) : ℂ)) • R.φ (s.renS F A i j) f =
    ∑ a, (-(if a=timeAxis then Complex.I else 1)) •
      R.φ (A.polar F i j a) (Reconstruction.direction a f) :=
  divergence_in_reconstruction h _ _ _ ((pairs.pairs i j hij).vector) f

#print axioms reconstructed_pcac
#print axioms reconstructed_vector
end YM.Massive.PionGap

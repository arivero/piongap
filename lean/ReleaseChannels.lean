import YM.Plata.Massive

/-! A downstream client of the massive-QCD existence theorem.
    The fields and the vacuum family in the conclusion come from one
    scaling witness. A positive separated reading is a nonnull probe. -/

set_option autoImplicit false
noncomputable section
namespace YM.Massive.PionGap
open Function Filter QCD QCD.Lat Lattice Wilson UV Fields
open scoped Topology BigOperators ComplexOrder

def reading {F : Fields} (S : Fields.Kernel F) (r : ℝ) (x : F.W) : ℂ :=
  S 2 (points ![0, r • basis timeAxis]) ![F.adj timeAxis x, x]

def visible {F : Fields} (S : Fields.Kernel F) (x : F.W) : Prop :=
  ∃ r : ℝ, 0 < r ∧ 0 < reading S r x

/-- The same real density renormalization occurs in both reflected slots. -/
theorem reading_real_smul {F : Fields} (S : Fields.Kernel F) (r c : ℝ) (x : F.W) :
    reading S r ((c : ℂ) • x) = (c : ℂ)^2 * reading S r x := by
  let v : Fin 2 → F.W := ![F.adj timeAxis x,x]
  let X := points ![0,r • basis timeAxis]
  have slots : ![F.adj timeAxis ((c : ℂ) • x), (c : ℂ) • x] =
      fun j : Fin 2 => (c : ℂ) • v j := by
    funext j
    fin_cases j
    · change (F.adj timeAxis) ((c : ℂ) • x) = (c : ℂ) • (F.adj timeAxis) x
      rw [(F.adj timeAxis).map_smulₛₗ, Complex.conj_ofReal]
    · rfl
  unfold reading
  rw [slots, (S 2 X).map_smul_univ (fun _ => (c : ℂ)) v]
  simp [v,X]

/-- At every separation, a meson density and its PCAC-renormalized version
give proportional diagonal correlators. Division by either correlator is
unnecessary for this cross-multiplied normalization test. -/
theorem pcac_shape {F : Fields} (S : Fields.Kernel F) (A : MassFields) (s : Signals)
    (i j : Copies) (r t : ℝ) :
    reading S r (s.renP F A i j) * reading S t (A.pseudo F i j) =
    reading S t (s.renP F A i j) * reading S r (A.pseudo F i j) := by
  simp only [Signals.renP, reading_real_smul]
  ring

theorem positive_probes {C : Sequence} {P : Calibration C} {F : Fields}
    {A : MassFields} {s : Signals} {B : Bases F} {T : Momentum F}
    {S : Fields.Kernel F} {V : Vacua F}
    (pair : s.PCAC F A) (masses : s.Masses) (content : B.Content P T)
    (vacua : V.Decomposes S T B) :
    (∀ p i j, i ≠ j → visible (V.ensemble p) (s.renP F A i j)) ∧
    ∃ (i j k : Pinor) (b : UV.Label 9), b.val = UV.baryon i j k ∧
      F.homogeneous true (F.quotient none 9 b) ∧
      (∀ u : UV.FlavorTorus, F.flavor u (F.quotient none 9 b) =
        ((u 0).val * (u 1).val * (u 2).val) • F.quotient none 9 b) ∧
      ∀ p, visible (V.ensemble p) (F.quotient none 9 b) := by
  constructor
  · intro p i j hij
    apply (vacua.euclidean p).faithful
    unfold Signals.renP
    apply smul_ne_zero
    · exact_mod_cast (div_pos (masses.signAxial i j hij)
                         (add_pos (masses.positive i) (masses.positive j))).ne'
    · exact (pair.pairs i j hij).pseudo
  · obtain ⟨i,j,k,b,hb,hne,hodd,hcharge⟩ := content.odd
    exact ⟨i,j,k,b,hb,hodd,hcharge,fun p => (vacua.euclidean p).faithful _ hne⟩

/-- These probes belong to one and the same released Wilson sequence, with its
actual calibration, scaling correlations and reconstructed selected vacuum. -/
theorem released_probe_family (ε : ℝ) (hε : 0 < ε) :
    ∀ᶠ β in atTop, ∃ (C : Sequence) (P : Calibration C) (F : Fields)
      (A : MassFields) (s : Signals) (S : Fields.Kernel F) (V : Vacua F),
      C.Path β ε ∧ P.System ∧ F.System P ∧ Fields.Scaling S C P ∧ s.Read C ∧
      s.PCAC F A ∧ s.Masses ∧
      (∃ R : Reconstruction F, R.Theory (V.ensemble V.chosen)) ∧
      (∀ p i j, i ≠ j → visible (V.ensemble p) (s.renP F A i j)) ∧
      ∃ (i j k : Pinor) (b : UV.Label 9), b.val = UV.baryon i j k ∧
        F.homogeneous true (F.quotient none 9 b) ∧
        (∀ u : UV.FlavorTorus, F.flavor u (F.quotient none 9 b) =
          ((u 0).val * (u 1).val * (u 2).val) • F.quotient none 9 b) ∧
        ∀ p, visible (V.ensemble p) (F.quotient none 9 b) := by
  filter_upwards [interacting_six ε hε] with β h
  obtain ⟨C,P,F,A,s,B,T,S,V,_,_,hp,hcal,hr,hf,hs,_,hpc,hm,_,_,hc,_,_,hv⟩ := h
  have hpairs := positive_probes hpc hm hc hv
  exact ⟨C,P,F,A,s,S,V,hp,hcal,hf,hs,hr,hpc,hm,hv.success,hpairs⟩

#print axioms pcac_shape
#print axioms released_probe_family
end YM.Massive.PionGap

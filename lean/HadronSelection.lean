import YM.Plata.Massive

/-! A consequence for hadronic matching on the released massive-QCD witness.
    The parity below is the fermion grading of field words. -/
set_option autoImplicit false
noncomputable section
namespace YM.Massive.PionGap
open Function Filter QCD QCD.Lat Lattice Wilson UV Fields
open scoped Topology BigOperators ComplexOrder

/-- At separated points a product of eigenfields with total grading factor
different from one has vanishing Euclidean moment. -/
theorem grading_selection {F : Fields} {S : Fields.Kernel F} (h : Fields.Euclidean S)
    {n : ℕ} (x : Points n) (hx : x ∈ conf n) (v : Fin n → F.W) (c : Fin n → ℂ)
    (hv : ∀ i, F.parity (v i) = c i • v i) (hc : ∏ i, c i ≠ 1) :
    S n x v = 0 := by
  have he : F.parity ∘ v = fun i => c i • v i := funext hv
  have hi := h.parity n x hx v
  rw [he, (S n x).map_smul_univ] at hi
  have hz : ((∏ i, c i) - 1) * S n x v = 0 := by
    simpa [sub_mul, sub_eq_zero] using hi
  exact (mul_eq_zero.mp hz).resolve_left (sub_ne_zero.mpr hc)

/-- The odd baryon has zero mixed two-point function with every even field. -/
theorem even_baryon_moment {F : Fields} {S : Fields.Kernel F} (h : Fields.Euclidean S)
    (x : Points 2) (hx : x ∈ conf 2) (a b : F.W)
    (ha : F.homogeneous false a) (hb : F.homogeneous true b) :
    S 2 x ![a,b] = 0 := by
  apply grading_selection h x hx ![a,b] ![(1 : ℂ),-1]
  · intro j
    fin_cases j
    · simpa [Fields.homogeneous] using ha
    · simpa [Fields.homogeneous] using hb
  · norm_num [Fin.prod_univ_two]

/-- The PCAC rescaling preserves the even grading of the actual meson bilinear. -/
theorem renormalized_density_even {C : Sequence} {P : Calibration C} {F : Fields}
    (hF : F.System P) (A : MassFields) (s : Signals) (i j : Copies) :
    F.homogeneous false (s.renP F A i j) := by
  have hl : P.sym.parity 8 (A.mesonFour i j g5) = A.mesonFour i j g5 := by
    apply Subtype.ext
    rw [P.sym.parityActs, A.fixedFour]
    unfold UV.parityAct UV.bilinear
    simp_rw [TensorProduct.map_tmul, LinearMap.id_apply, AlgHom.toLinearMap_apply,
      map_sum, map_smul, map_mul, QCD.Grass.psi, QCD.Grass.bar, QCD.Grass.grade_atom, neg_mul_neg]
  change F.parity (_ • _) = _ • _
  rw [map_smul]
  unfold MassFields.pseudo
  rw [hF.parity, hl]

/-- On one release sequence a fixed odd baryon has a positive reflected
signal in every phase and vanishing separated moments against any even field. -/
theorem released_baryon_selection (ε : ℝ) (hε : 0 < ε) :
    ∀ᶠ β in atTop, ∃ (C : Sequence) (P : Calibration C) (F : Fields)
      (A : MassFields) (s : Signals) (S : Fields.Kernel F) (V : Vacua F),
      C.Path β ε ∧ P.System ∧ F.System P ∧ Fields.Scaling S C P ∧
      s.PCAC F A ∧ s.Masses ∧
      ∃ (i j k : Pinor) (b : UV.Label 9), b.val = UV.baryon i j k ∧
        let B := F.quotient none 9 b
        F.homogeneous true B ∧
        (∀ p, ∃ r : ℝ, 0 < r ∧ 0 < V.ensemble p 2 (points ![0,r • basis timeAxis])
            ![F.adj timeAxis B,B]) ∧
        (∀ p (x : Points 2), x ∈ conf 2 → ∀ a : F.W, F.homogeneous false a →
            V.ensemble p 2 x ![a,B] = 0) ∧
        ∀ p (x : Points 2), x ∈ conf 2 → ∀ a b : Copies,
            V.ensemble p 2 x ![s.renP F A a b,B] = 0 := by
  filter_upwards [interacting_six ε hε] with β h
  obtain ⟨C,P,F,A,s,B,T,S,V,_,_,hp,hcal,_,hf,hs,_,hpc,hm,_,_,hc,_,_,hv⟩ := h
  obtain ⟨i,j,k,b,hb,hne,hodd,_⟩ := hc.odd
  exact ⟨C,P,F,A,s,S,V,hp,hcal,hf,hs,hpc,hm,i,j,k,b,hb,hodd,
    fun p => (hv.euclidean p).faithful _ hne,
    fun p x hx a ha => even_baryon_moment (hv.euclidean p) x hx a _ ha hodd,
    fun p x hx a b => even_baryon_moment (hv.euclidean p) x hx _ _
      (renormalized_density_even hf A s a b) hodd⟩

#print axioms grading_selection
#print axioms released_baryon_selection
end YM.Massive.PionGap

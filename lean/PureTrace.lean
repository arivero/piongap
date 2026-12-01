import Comparators.Existence.Solution

/-! A downstream client of the November pure Yang–Mills release.
The nonzero short-distance signal and the continued conserved tensor
are properties of the same volume refinement. -/
set_option autoImplicit false
noncomputable section
namespace PionGap.Pure
open Filter Set YangMills YangMills.Wilson
open scoped Topology

theorem short_trace_nonzero {g : GaugeGroup} {C : WilsonFamily g}
    {T : Hierarchy C} (h : T.TraceTest) :
    ∀ᶠ r : ℝ in 𝓝[>] 0, T.traceTwo r ≠ 0 := by
  have hn : ((3 * (Module.finrank ℝ g.lieAlgebra : ℝ) / Real.pi^4 : ℝ) : ℂ) ≠ 0 := by
    exact_mod_cast h.amplitudePositive.ne'
  filter_upwards [h.shortDistance.eventually_ne hn] with r hr
  intro hz
  exact hr (by simp [hz])

theorem released_trace (g : GaugeGroup) (hg : g.IsSimple) (p : ℕ → ℕ)
    (hp : StrictMono p) :
    ∃ (B : Maxwell.Reference g) (run : Construction g),
      run.Realizes B ∧
      let T := (run.refine p hp).hierarchy
      (∃ phases : Reconstruction.Phases T,
        ∀ x : T.Character, Reconstruction.ContinuedStress T (phases.phaseTheory x).2) ∧
      T.TraceTest ∧ (∀ᶠ r : ℝ in 𝓝[>] 0, T.traceTwo r ≠ 0) := by
  obtain ⟨B,run,h⟩ := YangMills.jointExistence g hg
  refine ⟨B,run,h,?_⟩
  obtain ⟨_,_,_,_,hlim⟩ := h
  have limit := hlim p hp
  obtain ⟨ph⟩ := limit.vacuumSectors
  exact ⟨⟨ph,ph.continuedStress⟩,limit.trace,short_trace_nonzero limit.trace⟩

#print axioms released_trace
end PionGap.Pure

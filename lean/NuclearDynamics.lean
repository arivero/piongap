import Mathlib.Analysis.InnerProductSpace.LinearPMap
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.Deriv.Slope
import Mathlib.Tactic

/-! Bounded interactions on the domain of a possibly unbounded kinetic operator.
The kinetic operator is an input. The perturbation and its adjoint are constructed
on the stated domains in an arbitrary complex Hilbert space. -/

set_option autoImplicit false
noncomputable section
namespace PionGap.NuclearDynamics

open LinearPMap
open Filter
open scoped Topology

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]

/-- Sum a partially defined kinetic operator and an everywhere-defined bounded interaction. -/
def perturb (T : E →ₗ.[ℂ] E) (V : E →L[ℂ] E) : E →ₗ.[ℂ] E where
  domain := T.domain
  toFun := T.toFun + V.toLinearMap.comp T.domain.subtype

omit [CompleteSpace E] in
theorem perturb_domain (T : E →ₗ.[ℂ] E) (V : E →L[ℂ] E) :
    (perturb T V).domain = T.domain := rfl

private theorem adjoint_domain (T : E →ₗ.[ℂ] E) (V : E →L[ℂ] E) :
    (perturb T V).adjoint.domain = T.adjoint.domain := by
  ext z
  rw [LinearPMap.mem_adjoint_domain_iff, LinearPMap.mem_adjoint_domain_iff]
  change Continuous (fun x : T.domain => inner ℂ z (T x + V x)) ↔
    Continuous (fun x : T.domain => inner ℂ z (T x))
  simp_rw [inner_add_right]
  have hV : Continuous (fun x : T.domain => inner ℂ z (V x)) :=
    (innerSL ℂ z).continuous.comp (V.continuous.comp continuous_subtype_val)
  constructor
  · intro h
    have hsub := h.sub hV
    change Continuous (fun x : T.domain =>
      (inner ℂ z (T x) + inner ℂ z (V x)) - inner ℂ z (V x)) at hsub
    simpa only [add_sub_cancel_right] using hsub
  · exact fun h => h.add hV

/-- The adjoint of the sum has exactly the old adjoint domain and gains the bounded adjoint. -/
theorem adjoint_perturb (T : E →ₗ.[ℂ] E) (hT : Dense (T.domain : Set E))
    (V : E →L[ℂ] E) : (perturb T V).adjoint = perturb T.adjoint V.adjoint := by
  apply LinearPMap.ext (g := perturb T.adjoint V.adjoint) (adjoint_domain T V)
  intro z hz hza
  apply LinearPMap.adjoint_apply_eq (T := perturb T V) hT
  intro u
  change inner ℂ (T.adjoint ⟨z, hza⟩ + V.adjoint z) (u : E) =
    inner ℂ z (T u + V u)
  rw [inner_add_left, inner_add_right, V.adjoint_inner_left]
  exact congrArg (· + inner ℂ z (V u))
    (LinearPMap.adjoint_isFormalAdjoint hT ⟨z, hza⟩ u)

/-- Bounded self-adjoint interactions preserve self-adjointness on the kinetic domain. -/
theorem selfAdjoint_perturb {T : E →ₗ.[ℂ] E} (hT : IsSelfAdjoint T)
    {V : E →L[ℂ] E} (hV : IsSelfAdjoint V) : IsSelfAdjoint (perturb T V) := by
  rw [LinearPMap.isSelfAdjoint_def, adjoint_perturb T hT.dense_domain V,
    hV.adjoint_eq, LinearPMap.isSelfAdjoint_def.mp hT]

/-- The regulated strong interaction, signed electromagnetic coefficient and adjoint pair
of transition maps preserve the self-adjoint Hamiltonian on precisely the kinetic domain. -/
theorem regulated_hamiltonian {T : E →ₗ.[ℂ] E} (hT : IsSelfAdjoint T)
    (strong coulomb channel : E →L[ℂ] E) (hs : IsSelfAdjoint strong)
    (hc : IsSelfAdjoint coulomb) (a : ℝ) :
    IsSelfAdjoint (perturb T (strong + a • coulomb + (channel + channel.adjoint))) := by
  apply selfAdjoint_perturb hT
  exact (hs.add ((show IsSelfAdjoint a from by simp [IsSelfAdjoint]).smul hc)).add
    (IsSelfAdjoint.add_star_self channel)

omit [CompleteSpace E] in
/-- On a differentiable orbit, an initially empty projected channel has a quadratic
probability coefficient given by the projected velocity. -/
theorem channel_leakage {ψ : ℝ → E} {w : E} (hψ : HasDerivAt ψ w 0)
    (Q : E →L[ℂ] E) (hzero : Q (ψ 0) = 0) :
    Tendsto (fun t : ℝ => ‖Q (ψ t)‖^2 / t^2) (𝓝[≠] 0) (𝓝 (‖Q w‖^2)) := by
  have hd : HasDerivAt (fun t => Q (ψ t)) (Q w) 0 :=
    (Q.restrictScalars ℝ).hasFDerivAt.comp_hasDerivAt 0 hψ
  have ht := hd.tendsto_slope.norm.pow 2
  simpa [slope, hzero, norm_smul, Real.norm_eq_abs, mul_pow, sq_abs,
    div_eq_inv_mul] using ht

/-- In the rest frame a positive relative momentum is possible exactly above
the sum of the two cluster rest masses. -/
theorem open_two_body_iff {d a M : ℝ} (hd : 0 < d) (ha : 0 < a) :
    (∃ k : ℝ, 0 < k ∧ Real.sqrt (d^2+k^2) + Real.sqrt (a^2+k^2) = M) ↔ d+a < M := by
  let e (k : ℝ) := Real.sqrt (d^2+k^2) + Real.sqrt (a^2+k^2)
  have h0 : e 0 = d+a := by simp [e, Real.sqrt_sq hd.le, Real.sqrt_sq ha.le]
  have hmono : StrictMonoOn e (Set.Ici 0) := by
    intro x hx y _ hxy
    have hsq : x^2 < y^2 := by
      have hx' : 0 ≤ x := hx
      nlinarith [mul_pos (sub_pos.mpr hxy) (show 0 < y+x by linarith)]
    exact add_lt_add (Real.sqrt_lt_sqrt (by positivity) (add_lt_add_right hsq _))
      (Real.sqrt_lt_sqrt (by positivity) (add_lt_add_right hsq _))
  constructor
  · rintro ⟨k, hk, h⟩
    change e k = M at h
    rw [← h, ← h0]
    exact hmono (by simp) hk.le hk
  · intro h
    have hM : 0 < M := by linarith
    have heM : M ≤ e M := calc
      M = Real.sqrt (M^2) := (Real.sqrt_sq hM.le).symm
      _ ≤ Real.sqrt (d^2+M^2) := Real.sqrt_le_sqrt (by nlinarith [sq_nonneg d])
      _ ≤ e M := le_add_of_nonneg_right (Real.sqrt_nonneg _)
    have he : Continuous e := by dsimp [e]; fun_prop
    obtain ⟨k, hk, heq⟩ := intermediate_value_Icc hM.le he.continuousOn
      (show M ∈ Set.Icc (e 0) (e M) from ⟨h0 ▸ h.le, heM⟩)
    refine ⟨k, lt_of_le_of_ne hk.1 ?_, heq⟩
    rintro rfl
    linarith [h0, heq]

#print axioms adjoint_perturb
#print axioms selfAdjoint_perturb
#print axioms regulated_hamiltonian
#print axioms channel_leakage
#print axioms open_two_body_iff

end PionGap.NuclearDynamics

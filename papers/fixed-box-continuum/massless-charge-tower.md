# Massless charge tower and an exact density-coverage control

This is a comparator for the [unit-coupling box sweep](https://github.com/arivero/piongap/blob/42fbaa700463d3dc439de6face3965b6e8377e05/papers/fixed-box-continuum/unit-coupling-box-sweep.md), not a new estimate at m=1/4. Use the same open, one-flavour SU(3) fixed-box continuum form, in the colour-singlet sector of baryon number zero, with m=0 and any fixed g. [Standard massless colour/charge separation](https://arxiv.org/abs/hep-th/0011043) motivates the argument; the result here uses the actual folded half-integer box modes and the same cosine densities as the sweep.

![Certified gap bounds at m=2 and m=1/4, with the exact massless charge line](./massless-gap-by-length.svg)

*The orange markers are upper bounds, not estimates of the gap. The massless line is an exact excitation and hence an upper bound on the first positive gap.*

## Factorization on the free excitation core

At m=0 the signed one-particle orbitals have energies πr/L for r in Z+1/2, with negative orbitals filled. Let A_k be the sea-normal-ordered field of S_{−k} I_3, where S shifts the signed orbital label. The CAR give [A_k,A_l†]=3k δ_kl. Also [H_f,A_k†]=(πk/L)A_k†. A_k and A_k† commute with each colour current, since the one-body shifts commute, and the central term is proportional to tr T^A=0. They preserve total baryon number and commute with global colour.

For completeness, in each integer charge sector of one colour the Heisenberg descendants of the charge vacuum exhaust the occupation basis grade by grade: the two graded dimensions are the partition numbers, and oscillator independence is fixed by the central commutator. For three colours, rotate each triple of modes orthogonally into the identity-colour sum mode and two relative modes, leaving all allowed charge labels in the multiplicity factor. The neutral and singlet projections act on that factor because they commute with the sum oscillator and its adjoint. The colour currents act on this factor on the finite excitation core: they map the kernel of all sum annihilators into itself and commute with sum creation polynomials. So do their vacuum-subtracted squares. The free form is the sum of the oscillator energy and the remaining free form. The ultraviolet estimates of the original fixed-box construction remain valid at m=0, using LE_s≥πs and the half-integer lowest shell. Closing on the product core gives H=H_charge⊗I+I⊗H_colour as a form sum. Compact resolvent gives a ground eigenvalue on the physical multiplicity factor, and every ground state has the charge oscillator in its vacuum.

Fix any normalized colour ground vector. All creation monomials with grade n=Σ k n_k produce p(n) orthogonal neutral eigenvectors at energy nπ/L above the ground energy. Here p is the partition function. In particular a positive level at π/L exists at every L. The first strictly positive gap is at most π/L even if the ground state is degenerate; the ordered first spacing is also bounded by π/L. Thus no positive lower bound on the neutral gap can hold uniformly as L grows at m=0. The colour factor can have additional low states; the argument does not assert an exact first gap.

| L | First charge excitation π/L | Largest grade strictly below 7.4 | Positive tower states below 7.4 |
|---:|---:|---:|---:|
| 4 | 0.785398 | 9 | 96 |
| 5 | 0.628319 | 11 | 194 |
| 6 | 0.523599 | 14 | 507 |
| 7 | 0.448799 | 16 | 914 |
| 8 | 0.392699 | 18 | 1596 |
| 9 | 0.349066 | 21 | 3505 |
| 10 | 0.314159 | 23 | 5762 |

The count is Σ_{n=1}^N p(n), with N defined by strict inequality nπ/L<7.4. The table counts only the tower over a single colour ground direction.

![Massless charge-tower count versus the number of directions visible to single densities](./massless-density-coverage.svg)

*Counts use a logarithmic vertical scale. The lower series counts one visible direction per charge grade.*

## Exact poles do not certify multiplicities

The cosine density is R_k=(A_k+A_k†)/2, with the normalization of the fixed-box paper. Consequently its ground-state two-point matrix is δ_kl(3k/4)exp(−πkt/L). At any grade n all single densities, including arbitrary Euclidean translates, span only the one-quantum A_n† direction in the p(n)-dimensional tower eigenspace. At grade two, (A_1†)^2Ω/√18 is normalized and exactly invisible to every single density, even though A_2†Ω has the same energy and is visible. At L=8 this entire single-density family accesses 18 directions below 7.4 versus the 1596 tower directions, with the same statement for continuous times. No extra density line reaches colour excitations from the given colour ground vector.

The repair has a sharp degree cost in this control. Normally ordered density products of degree ≤d applied to Ω give exactly the tower monomials with at most d quanta, since the creation part of every R_k is A_k†/2. Their rank at grade n is the number of partitions of n with at most d parts; the generating function for that rank is Π_{k=1}^d (1−x^k)^{-1} by conjugating partitions. Full coverage of the tower through grade N therefore needs degree at least N, witnessed at grade N by N quanta all at k=1; allowing all modes and degree N achieves it. This claim is about the tower over the chosen colour ground state, not the entire interacting spectrum.

## Relation to m≠0

At fixed L,g compare on the same excitation labels. The massive rotations approach identity in Hilbert–Schmidt norm as O(|m|L), the free excitation weights converge in free-form norm, and every finite retained set of current forms converges in that norm. The common ultraviolet estimate is uniform for m in a bounded interval. Fixed-box norm-resolvent continuity follows, so an isolated finite set of massless spectral clusters strictly inside the relative window retains its dimension for sufficiently small |m| at that L. The proof supplies no neighbourhood reaching m=1/4 or uniform in L.

There is also an exact mass-sign symmetry: multiply signed orbital r by (−1)^(r−1/2). The phases of r and −r are opposite, flipping the sign of the off-diagonal mass term, and S_{±k} gains the scalar (−1)^k. This maps the sea at m into the sea at −m, preserves the neutral singlet restriction, and leaves each current square and its vacuum subtraction invariant. Thus the boxed spectrum is even as a set with multiplicity. Evenness and continuity alone do not rule out an ordered-level cusp at m=0, and do not keep the density selection rule exact at positive m.

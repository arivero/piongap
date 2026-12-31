---
title: "The fixed-box continuum limit of the open staggered colour chain"
subtitle: "A uniform ultraviolet estimate and a meson seen by the on-site quark density"
date: 3 December 2026
---

## Abstract

We take the spatial continuum limit of the open one-flavour $SU(3)$ Hamiltonian at fixed length $L$, quark mass $m>0$ and gauge coupling $g$. Subtracting the electric expectation in the exact free Dirac sea makes the contribution of spatial modes $k>M$ smaller than $C_{mL} g^2 L\sqrt{\log(2M)/M}$ relative to the dimensionless free excitation form. The bound holds on every even mesh. The finite-box Hamiltonians converge in generalized norm resolvent sense to a semibounded operator with compact resolvent. A cosine-weighted sum of the on-site quark numbers has nonzero inelastic strength in a bounded energy window at any fixed coupling. At weak coupling its first cosine mode creates the lowest neutral meson. The coefficient of $g^2$ in that meson's excitation energy is positive for every $m>0$. At $L=8$, $m=2$, it lies between $2.1120262728$ and $2.1120262755$. The construction treats one spatial dimension and keeps the physical box fixed throughout.

## 1. The physical limit and the electric kernel

An even chain of $N$ sites at spacing $a=L/N$ has open ends, zero exterior flux and one staggered fermion of three colours. Put $t=1/(2a)$ and $K=g^2a/2$, and normalize the eight Hermitian colour generators by $\operatorname{tr}(T^A T^B)=\delta^{AB}/2$. On an interval the unique path from an endpoint fixes axial gauge. Gauss's law fixes each electric field by the charges to its left. The other boundary restricts the matter space to global colour singlets. Reinstating a link in any bilocal quark insertion amounts to inserting the Wilson line along the unique path. This open-chain formulation and the use of staggered quarks are established Hamiltonian methods. A massless current construction on a spatial circle has a dynamical gauge zero mode and different boundary conditions. [Farrell et al., axial-gauge lattice Hamiltonians](https://arxiv.org/abs/2207.01731) · [Langmann and Semenoff, massless theory on a cylinder](https://arxiv.org/abs/hep-th/9404159)

The heavy-meson count in this project keeps $t^2/(mK)<2/3$. For the physical parameters above that ratio is $1/(2mg^2a^3)$ when $g>0$. Here the free reference is the filled negative spectrum of the *hopping and mass together*. A physical prediction will be the response of the first neutral excitation energy to $g^2$ at zero coupling. [Heavy-meson band count](https://github.com/arivero/piongap/blob/c571fffe2bff2cec7af02fd8d9a49de74490311f/papers/heavy-meson-band-count/paper.md)

Number the sites $x=1,\ldots,N$. The one-particle Hamiltonian $h_N$ has diagonal entries $m(-1)^x$ and nearest-neighbour entries $1/(2a)$. Additive constants in the staggered mass drop out. Write $\Omega_f$ for the free sea, $H_{f,N}\ge0$ for the free many-body excitation Hamiltonian and $q_x^A=c_x^\dagger T^A c_x$. In axial gauge
$$
 V_N=\frac{g^2a}{2}\sum_{\ell=1}^{N-1}\sum_A
           \bigg(\sum_{x\le\ell}q_x^A\bigg)^2 .
$$
Define the spatial modes and their coefficients by
$$
 f_{N,k}(x)=\cos\frac{\pi k(x-1/2)}N,\qquad
 J_{N,k}^A=\sum_x f_{N,k}(x)q_x^A,\qquad
 w_{N,k}=\frac{a}{4N\sin^2(\pi k/(2N))}.
$$
On singlets $V_N=g^2\sum_{k=1}^{N-1} w_{N,k}\sum_A(J_{N,k}^A)^2$. Indeed, a zero-sum site charge has cosine expansion with normalization $2/N$. The sum up to $\ell$ of one cosine is $\sin(\pi k\ell/N)/(2\sin(\pi k/(2N)))$. Orthogonality of these sines over the links gives the coefficient above. The total-charge term annihilates singlets, and each component commutes with the total charge of the same colour component. Also $w_{N,k}\le L/(4k^2)$ and $w_{N,k}\to L/(\pi^2k^2)$ at fixed $k$.

Our energy origin subtracts the free sea energy and the scalar $\langle\Omega_f,V_N\Omega_f\rangle$. Write $\mathcal H_N$ for the resulting Hamiltonian. This subtraction preserves every excitation energy. In the following estimates we use the cosine expression as a form on the whole particle–hole Fock space and then restrict to singlets.

## 2. A uniform estimate on pairs created out of the sea

In the sine basis $\sqrt{2/(N+1)}\sin(\pi jx/(N+1))$, label modes by $s=(N+1)/2-j$. Each $s$ is a half-integer. In the pair $(s,-s)$ for $s>0$ the free operator is $p_{N,s}\sigma_z-m\sigma_x$, where
$$
 p_{N,s}=\frac N L\sin\frac{\pi s}{N+1},\qquad
 E_{N,s}=\sqrt{m^2+p_{N,s}^2},\qquad
 p_s=\frac{\pi s}L,\quad E_s=\sqrt{m^2+p_s^2}.
$$
The two ends fix this half-integer quantization. It follows directly from $(-1)^x\sin(\pi jx/(N+1))=-\sin(\pi(N+1-j)x/(N+1))$. Uniformly for the modes present, $cE_s\le E_{N,s}\le E_s$ with an absolute $c>0$, and $E_{N,s}\to E_s$ for fixed $s$.

Let $P_\pm$ be the free spectral projections, temporarily suppressing the mesh index. Take $F=f_{N,k}T$ where $T$ is one colour generator or the colour identity, and $C=P_+FP_-$. The only contribution to $[h_N,F]$ comes from neighbouring values of the cosine. The absolute row sum bound on the hopping commutator gives $\|[h_N,F]\|\le\pi k\|T\|/L$. In eigenstates $i,j$ of opposite energy, $(E_i+E_j)C_{ij}=[h_N,F]_{ij}$. Thus for a positive row of orbital index $s_i$
$$
 \sum_j|C_{ij}|^2\le C_0\min\{1,k^2/s_i^2\}.
 \tag{1}
$$
The same estimate holds for a negative column. Summing below and above $s=k$ gives
$$
 S_k:=\|C\|_{\rm HS}^2\le C_1 k,\qquad
 \sum_{ij}\frac{|C_{ij}|^2}{L E_i}\le C_1\log(2k).
 \tag{2}
$$
Constants absorb the finite colour multiplicity and are independent of $N$. The bound on a high row uses the *sum* of the particle and hole energies, even when their momenta have nearly equal magnitudes.

Write a sea-centred current as $J=D+B+B^\dagger$, with $B=\sum_{ij}\overline{C_{ij}}b_j a_i$. Here $a_i$ annihilates a particle and $b_j$ annihilates a hole. $D$ is the number-preserving particle block minus the transposed hole block. For colour generators the current already has zero sea expectation. For the colour identity we explicitly subtract the scalar. If $n$ counts particles plus holes and $G_N=1+L H_{f,N}$, then $n^2\le C L H_{f,N}$. To see this, order the excitation orbitals by energy. There are six per positive half-integer and $LE_{N,s}\ge c' s$. Filling the lowest $n$ costs at least a constant times $n^2$.

The row operator $\sum_j\overline{C_{ij}}b_j$ has norm $(\sum_j|C_{ij}|^2)^{1/2}$ by the canonical anticommutation relations. Weighted Cauchy–Schwarz in $i$ and (2) give
$$
 \|B\psi\|^2\le C_1\log(2k)\langle L H_{f,N}\rangle_\psi,\qquad
 \|D\psi\|\le\|T\|\|n\psi\|.
 \tag{3}
$$
We use $\langle A\rangle_\psi=\langle\psi,A\psi\rangle$ for an unnormalized vector. The pair commutator is
$$
 [B,B^\dagger]=S_k I-d\Gamma_p(CC^\dagger)
                       -d\Gamma_h((C^\dagger C)^{\mathsf T}).
 \tag{4}
$$
The last two terms are positive before their minus signs, with sum bounded by $\|T\|^2 n$. In particular $S_k=\|J\Omega_f\|^2$.

## 3. The ultraviolet bound

**Theorem 1.** At fixed $m,L$, for every even $N$ and $M\ge1$ the vacuum-subtracted electric tail satisfies
$$
 \left|g^2\sum_{M<k<N} w_{N,k}\sum_A
   \left(\|J_{N,k}^A\psi\|^2-S^A_{N,k}\|\psi\|^2\right)\right|
 \le C_{mL}\,g^2 L\sqrt{\frac{\log(2M)}M}\,\langle G_N\rangle_\psi .
 \tag{5}
$$
The same bound holds for every partial sum of that tail and for the limiting modes on the interval.

To prove it, expand $\|J\psi\|^2$ into the square norms of $B^\dagger\psi$ and $(D+B)\psi$ and their cross term. In the first square, (4) cancels $S_k\|\psi\|^2$ exactly. The remainder of that square and the second square have absolute value at most $C\log(2k)\langle G_N\rangle_\psi$. For the cross term use
$$
 \|B^\dagger\psi\|\le\sqrt{S_k}\|\psi\|+\|B\psi\|,\qquad
 \|(D+B)\psi\|\le C\sqrt{\log(2k)}\,\langle G_N\rangle_\psi^{1/2}.
$$
The resulting additional cost is at most $C\sqrt{k\log(2k)}\langle G_N\rangle_\psi$. Multiplication by $w_{N,k}\le L/(4k^2)$ gives (5). For example, on $2^jM<k\le2^{j+1}M$ the sum of the larger term is bounded by $C(2^jM)^{-1/2}\sqrt{\log(2^{j+2}M)}$, which is summable in $j$. Keeping the scalar in (4) until the two squares have been compared is what makes this estimate decay.

## 4. The limiting Hamiltonian and its spectrum

Use $\ell^2(\mathbb Z+1/2)$ for the continuum one-particle orbitals, with the three colour components understood. The free operator has the blocks $p_s\sigma_z-m\sigma_x$. Multiplication by the $k$th spatial cosine is the operator $F_k e_s=(e_{s-k}+e_{s+k})/2$. This representation follows from the actual endpoints. Replacing $f_{N,k}(x)$ by $\cos(\pi kx/(N+1))$ changes its operator norm by at most $\pi k/(2N)$. The replacement shifts the sine index by $\pm k$ with coefficient $1/2$, with the usual sine reflection at the far ends of the index range. Any fixed list of indices centred at the Fermi momentum eventually avoids those ends.

Embed each particle and hole energy eigenmode by its label $(s,\text{sign},\text{colour})$ in the common excitation Fock space, choosing real block eigenvectors continuously in $p_{N,s}$. Write $I_N$ for this isometry. The projections $I_NI_N^*$ increase to the identity. At fixed $k$, the one-body blocks converge strongly and the particle–hole block converges in Hilbert–Schmidt norm. For the second assertion, (1) bounds the sum of squared entries in rows *or* columns $s>R$ by $C k^2/R$. The remaining finite rectangle converges entrywise. Consequently $S_{N,k}^A\to S_k^A$ and $J_{N,k}^A\phi\to J_k^A\phi$ on finite linear combinations of occupation vectors. Pair creation on such a vector is continuous in the Hilbert–Schmidt norm, by (4) or by expanding on its fixed particle-number sectors. The same arguments give (1)–(5) on the limit form domain.

**Theorem 2.** On physical singlets the limiting quadratic form is
$$
 \mathfrak h[\psi]=\langle H_f\rangle_\psi+
 \frac{g^2L}{\pi^2}\sum_{k\ge1}\frac{1}{k^2}\sum_A
     \left(\|J_k^A\psi\|^2-S_k^A\|\psi\|^2\right),
 \qquad \psi\in D(H_f^{1/2}).
 \tag{6}
$$
It defines a semibounded self-adjoint Hamiltonian $\mathcal H$ with compact resolvent. For a sufficiently large fixed $b$,
$$
 \big\| I_N(\mathcal H_N+b)^{-1}I_N^*-(\mathcal H+b)^{-1}\big\|
 \longrightarrow0 .
 \tag{7}
$$
The same conclusion holds in each fixed baryon-number sector. In particular every ordered finite-box level, including multiplicities, converges after the specified scalar subtractions. Subtracting the interacting ground energy instead gives convergence of excitation energies.

Here are the form and compactness arguments. Keep $k\le M$ as a finite sum of positive squares less their constants. Their upper bound on the free form domain follows from (2)–(4). Choose $M=M(m,L,g)$ so that (5) costs at most half the free kinetic form, plus a constant. For finite and infinite meshes alike this gives
$$
 \tfrac12 H_f-C_{m,L,g}\le\mathcal H\le C'_{m,L,g}(H_f+L^{-1})
 \tag{8}
$$
in the sense of forms, with the appropriate free operator on each side. The finitely many sea constants at $k\le M$ are bounded uniformly by (2). The form series converges in the free form norm by (5). The shifted form norm is equivalent to the complete free form norm, which proves closedness. The free form ball is compact in Fock norm because only finitely many occupations lie below any fixed free energy. The uniform lower bound $E_{N,s}\ge cE_s$ gives the same compactness for embedded finite-mesh form balls.

For (7), take any bounded, weakly convergent forcing sequence $y_N\rightharpoonup y$ on the common physical space. Set $\psi_N=I_N(\mathcal H_N+b)^{-1}I_N^*y_N$. Choosing $b$ in (8) bounds the free form norms uniformly. Every subsequence has a further subsequence converging strongly in Fock space to $\psi\in D(H_f^{1/2})$. For fixed $k$, $J_{N,k}^A\psi_N$ is bounded and converges weakly to $J_k^A\psi$. Test against finite occupation vectors in the ambient Fock space using current symmetry and the convergence just proved. Symmetry extends to the free form domain by (2)–(4) and density. In the resolvent form equation test against a physical finite-mode vector $\phi$. The free term converges since $H_{f,N}\phi\to H_f\phi$. Each fixed current square converges in the mixed form because $J_{N,k}^A\phi$ converges strongly. Polarization of (5) bounds the remaining mixed tail by a constant times $\sqrt{\log(2M)/M}$ uniformly in $N$. The limit equation on the form core gives $\psi=(\mathcal H+b)^{-1}y$. Finite-mode singlet vectors are a core since finite-mode truncation commutes with the colour action and baryon number. Finally the limiting resolvent is compact. A weakly convergent subsequence of any proposed unit-vector witnesses to failure of (7) would give strong convergence to the same vector on both sides. This proves norm convergence with the isometric identifications specified above.

## 5. A local density with inelastic spectral weight

Take the neutral singlet sector and write $e$ for its lowest energy, on either mesh or continuum. Use the same sea-centred cosine density with $T=I_3$,
$$
 R_{N,k}=\sum_x f_{N,k}(x)\left(c_x^\dagger c_x-
                    \langle c_x^\dagger c_x\rangle_{\Omega_f}\right),
 \qquad \widehat R_{N,k}=\frac{2R_{N,k}}{\sqrt{3k}} .
 \tag{9}
$$
The two quark fields in each summand occupy the same site. The smearing extends across the box. The coefficient is fixed by the massless free sea. In the continuum its negative orbitals are $s<0$, and exactly $k$ of them shift to $s>0$ with amplitude $1/2$. This gives $S_k=3k/4$. For $m>0$ the difference of the massive and massless negative projections is Hilbert–Schmidt. Its squared norm is bounded by a constant times $\sum_{s>0}(1-p_s/E_s)$, finite at fixed $mL$. Expanding the difference of the two opposite-energy blocks therefore gives
$$
 \left|\sqrt{S_k}-\frac{\sqrt{3k}}2\right|\le C_{mL}.
 \tag{10}
$$
At fixed $k$ the finite-mesh $S_{N,k}$ tends to this continuum value.

**Theorem 3.** Fix any $m,L,g$ as above and any physical excitation threshold $\omega>0$. For every sufficiently large integer $k$ and every normalized neutral ground state $\Omega$,
$$
 \left\|\mathbf1_{(\omega,\,2\pi^2 k/L]}(\mathcal H-e)
                    \widehat R_k\Omega\right\|^2\ge\tfrac12 .
 \tag{11}
$$
For each such $k$ the estimate also holds on every sufficiently fine lattice. The order is to choose a physical Fourier mode and then refine the lattice. The theorem gives a window for the density response at arbitrary fixed coupling. Its upper edge grows with the chosen momentum.

To prove the lower bound on total strength, (8) and the free-sea trial energy zero bound the free form norm of every normalized vector below $e+\omega$ by a constant depending on $m,L,g,\omega$. On a ground state, (4) gives $\|B^\dagger\Omega\|^2\ge S_k-C\langle n\rangle_\Omega$, and (3) bounds the norm of the remaining terms by $C\sqrt{\log(2k)}$. Thus $\|\widehat R_k\Omega\|^2\to1$ as $k\to\infty$, using (10) and the corresponding upper triangle bound. For every unit vector $\eta$ below $e+\omega$,
$$
 |\langle\eta,R_k\Omega\rangle|
 \le\|B\eta\|+\|(D+B)\Omega\|\le C_{\omega,m,L,g}\sqrt{\log(2k)} .
$$
Taking the supremum controls the projection onto the *whole* low-energy space. Its squared strength after normalization tends to zero. Both estimates hold with uniform constants on the lattices, using convergence of $S_{N,k}$ at the already chosen $k$.

The upper edge comes from a finite-lattice sum rule. Every local number commutes with all colour charges and with the mass. With $h_\ell^{\mathrm{hop}}$ denoting the original hopping term on bond $\ell$, one obtains the exact identity
$$
 [R_{N,k},[\mathcal H_N,R_{N,k}]]
     =-\sum_{\ell=1}^{N-1}(f_{N,k}(\ell+1)-f_{N,k}(\ell))^2 h_\ell^{\mathrm{hop}}.
 \tag{12}
$$
The single-colour hopping plus its adjoint has norm one before multiplication by $t$. The squared discrete differences sum to $2N\sin^2(\pi k/(2N))$. In a ground state the energy-weighted strength is half the expectation of (12), so
$$
 \langle R_{N,k}\Omega_N,(\mathcal H_N-e_N)R_{N,k}\Omega_N\rangle
 \le \frac{3\pi^2 k^2}{8L}.
 \tag{13}
$$

The same inequality holds for each continuum ground state. To include a degenerate ground space, use (7) to approximate any of its unit vectors by unit vectors $\psi_N$ in the full converging ground cluster. Its width tends to zero. Thus $s_N=(\mathcal H_N-e_N)\psi_N$ tends to zero in norm and also in free form norm by (8) applied inside the cluster. The additional term in the double-commutator identity is $\operatorname{Re}\langle R_{N,k}\psi_N,R_{N,k}s_N\rangle=o(1)$ by (2)–(4) at fixed $k$. Equation (13) with this error and (8) give compactness of $R_{N,k}\psi_N$. Testing against finite occupations identifies its strong limit as $R_k\Omega$. To pass the energy upper bound, first use bounded continuous truncations of the nonnegative excitation energy, which converge in these matrix elements by (7), and then increase the truncation. After the normalization in (9), (13) bounds the strength strictly above $2\pi^2 k/L$ by $1/4$. Choose $k$ so that the total strength exceeds $7/8$ and that at or below $\omega$ is less than $1/8$, with strict room for lattice convergence. This gives (11).

## 6. The lowest neutral meson at weak coupling

At $g=0$ the lowest neutral excitation is simple. Its quark and hole each occupy the shell $s=1/2$ and their colours have the unique singlet contraction. Its energy above the sea is $2E_0$, where $p_0=\pi/(2L)$ and $E_0=\sqrt{m^2+p_0^2}$. All other neutral free excitations require a higher orbital or at least four excitations. In this section the subscript $0$ denotes the first shell. Let $u,v$ be its normalized positive and negative eigenvectors. Denote the normalized colour singlet by $\Phi=3^{-1/2}\sum_c a^\dagger_{u,c}b^\dagger_{v,c}\Omega_f$.

The finite relative form bound gives analytic perturbation in $g^2$ near zero for the isolated neutral vacuum and first neutral level. Explicitly, sandwich the coupling form by $(1+LH_f)^{-1/2}$ to obtain a bounded operator. Invert the perturbed resolvent on small contours around the two free eigenvalues by a convergent Neumann series in $(gL)^2$. The resulting rank-one eigenprojections are analytic into the free form domain, so (3)–(4) also control their density matrix element. On the first shell $F_1$ restricts to $\sigma_x/2$ and $|\langle u,F_1v\rangle|=p_0/(2E_0)$. For the true normalized vacuum $\Omega(g)$ and first neutral eigenstate $\Phi(g)$,
$$
 |\langle\Phi(g),R_1\Omega(g)\rangle|^2
   =\frac{3p_0^2}{4E_0^2}+O_{mL}((gL)^2).
 \tag{14}
$$
Thus the on-site density resolves the first neutral meson for sufficiently weak coupling at any fixed $mL$. Its free strength can be small for a heavy quark.

For the slope of $\Delta(g)=E_{\rm meson}(g)-E_{\rm vac}(g)$, insert the free meson and sea in the electric form. Put $S=\operatorname{sgn} h$. On $\Phi$ the pair annihilator of a colour current vanishes since $\operatorname{tr} T^A=0$. From (4), Pauli blocking subtracts $\|P_- F_k u\|^2+\|P_+ F_k v\|^2$ from the pair creation intensity after the common colour factor is removed. The number-preserving term acts on the particle and hole with opposite signs. Its intensity is $\|P_+F_k u\|^2+\|P_-F_k v\|^2-2\langle u,F_k u\rangle\langle v,F_k v\rangle$. These contributions lie in orthogonal particle-number sectors. The sum over colours gives $C_F=\sum_A\operatorname{tr}((T^A)^2)/3=4/3$. The spatial part of the excess is therefore
$$
 D_k=\langle F_ku,S F_ku\rangle-\langle F_kv,S F_kv\rangle
                -2\langle u,F_ku\rangle\langle v,F_kv\rangle .
$$
Let $p_\pm=\pi(k\pm1/2)/L$ and $E_\pm=\sqrt{m^2+p_\pm^2}$. The shifted orbital has amplitudes $I/2$ in the upper shell and $\sigma_x/2$ in the lower. Only at $k=1$ does a shift return to the original shell. Taking the two-dimensional traces gives
$$
 D_k=\frac{m^2(E_+^{-1}+E_-^{-1})+
               p_0(p_+/E_+-p_-/E_-)}{2E_0}
                 +\mathbf1_{\{k=1\}}\frac{m^2}{2E_0^2}.
 \tag{15}
$$
The velocity $p/\sqrt{m^2+p^2}$ increases with $p$ when $m>0$, so every term in the series is positive. We obtain the physical energy prediction
$$
 \Delta(g)=2E_0+\frac{g^2 C_F L}{\pi^2}\sum_{k\ge1}\frac{D_k}{k^2}
                    +O_{mL}\!\left(\frac{(gL)^4}{L}\right).
 \tag{16}
$$
In the $L=8$, $m=2$ box the [finite-coupling comparison](unit-coupling-box-sweep.md#how-soon-does-the-weak-coupling-slope-change) bounds the secant slope from zero by $2.045$ at $g^2=0.01$ and $1.533$ at $g^2=0.05$. Thus even at the former point the change falls short of the tangent prediction by more than three percent of that prediction.

For the previously simulated box $L=8$, $m=2$, the free gap is $4.0192303453$, and the bracket on the coefficient of $g^2$ is
$$
 2.1120262728 < \Delta'(0) < 2.1120262755 ,
 \qquad \Delta'(0)=\left.\frac{d\Delta}{d(g^2)}\right|_0 .
$$
The verifier sums 32,768 modes with outward interval arithmetic. For $k>1$ the mean-value bound on the velocity difference gives
$$
 0<D_k\le\frac{m^2 L}{\pi E_0(k-1/2)}
                \left(1+\frac{1}{4(k-1/2)^2}\right).
$$
Use $k-1/2\ge k(1-1/(2(M+1)))$ and $\sum_{k>M}k^{-3}\le1/(2M^2)$ for the remaining tail. The value in the last row of the table is the continuum value rounded to the displayed precision. [Reproducible calculation](check_meson.py)

| Sites | Free gap | Slope in $g^2$ | Free first-cosine strength |
|---:|---:|---:|---:|
| 2 | 4.007805 | 2.651102 | 0.005837 |
| 4 | 4.011919 | 2.698687 | 0.005637 |
| 6 | 4.013902 | 2.584732 | 0.006026 |
| 16 | 4.016991 | 2.336706 | 0.006709 |
| 64 | 4.018641 | 2.163202 | 0.007049 |
| 256 | 4.019081 | 2.122597 | 0.007132 |
| Continuum | 4.019230 | 2.112026 | 0.007160 |

At two, four and six sites the verifier also diagonalizes the free Hamiltonian in the independent full neutral singlet basis, evaluates the link Casimir on the two eigenstates, and measures their on-site density matrix element. The gap, derivative and intensity agree with the orbital calculation within $3\,10^{-10}$. To reproduce, run the following command at the repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 papers/fixed-box-continuum/check_meson.py
~~~

The compact-resolvent limit establishes convergence of excitation energies in one fixed box. The high-mode estimate supplies a physical energy window for a local density and the weak-coupling slope identifies a particular low meson. At $g=1$, $L=8$ and $m=2$, the [box sweep](unit-coupling-box-sweep.md) bounds the first neutral gap between $0.907$ and $4.725$ and certifies at least 47 positive neutral excitations below $7.4$. The exact gap and the overlap of short sources with *every* such state remain open. Passing to growing physical volumes would require new estimates uniform in $L$.

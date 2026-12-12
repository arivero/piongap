# Reading the cubic flavour anomaly from two neutral poles

**12 December 2026.** In four-dimensional three-flavour QCD, two
traceless vector probes can measure the cubic chiral flavour anomaly.
On the positive quark-mass ray $1:4:9$ the right linear combination
of the two neutral axial currents removes the entire first mass
correction to a sum of signed pole residues. With the currents below,
the two contributions tend separately to $9/2$ and $-3/2$ for three
colours. Their sum returns the anomaly coefficient $3$. Two spacelike
samples of a pseudoscalar three-point function give a second way to
perform the test.

The anomaly identity is exact in the strong coupling. The accuracy
of saturation by just two poles is a result in three-flavour chiral
perturbation theory. Take the infinite-volume limit at positive masses
before the chiral limit. Assume spontaneous chiral breaking, a massive
singlet in that limit, and the ordinary octet expansion. Use pure QCD
at zero vacuum angle with two classical vector sources. There are no
dynamical photons.

## 1. Currents and prediction

Use a common mass-independent scheme and write
$B_0\operatorname{diag}(m_u,m_d,m_s)=tD$ with
$D=\operatorname{diag}(1,4,9)$. Define
$$
 \begin{aligned}
 V^Q_\mu&=\bar q\gamma_\mu Qq,& Q&=\operatorname{diag}(1,-1,0),\\
 V^R_\mu&=\bar q\gamma_\mu Rq,& R&=\operatorname{diag}(1,1,-2),\\
 J^A_\mu&=\bar q\gamma_\mu\gamma_5\frac{A}{2}q,&
 A&=\tfrac13\operatorname{diag}(4,1,-5).
 \end{aligned}
$$
The vector currents have no extra factor $1/2$. For the axial
directions of the [neutral mixing calculation](https://github.com/arivero/piongap/blob/f915ff7/models/su3_nf3_4d_chiral/axial-volumes.md)
we have
$$
 A_P=\frac{\operatorname{diag}(5,-4,-1)}{\sqrt{21}},\qquad
 A_N=\frac{\operatorname{diag}(1,2,-3)}{\sqrt7},\qquad
 A=\frac{\sqrt{21}}6 A_P+\frac{\sqrt7}2 A_N .
$$
Let $P,N$ denote the **physical squared masses** of the lighter and
heavier neutral poles. Their leading values are $t b_P,t b_N$ with
$b_P=14/3$, $b_N=14$. The limiting mass ratio is $\sqrt3$, so both
states lie below twice the lightest mass for sufficiently small $t$.

Define $\langle0|J^i_\mu|\alpha(p)\rangle=i p_\mu F_{i\alpha}$,
$i=P,N,A$, $\alpha=P,N$, in the convention with the charged-pion
decay constant near 92 MeV. Denote the two-vector transition amplitude
of $\alpha$ by $g_\alpha^{QR}\,\mathcal E$ for transverse probes,
where
$$
 k_1^2=k_2^2=0,\qquad
 \mathcal E=\epsilon_{\mu\nu\rho\sigma}
   \epsilon_1^\mu\epsilon_2^\nu k_1^\rho k_2^\sigma .
$$
The external couplings are stripped off. We choose signs so the
chiral-limit neutral pion for $A=\operatorname{diag}(1,-1,0)$ and
$Q=R=\operatorname{diag}(2,-1,-1)/3$ gives
$4\pi^2 F_\pi g_{\pi^0}^{QQ}=1$ at $N_c=3$.

Set $x=14t/(4\pi F_0)^2$. Our two-pole prediction is
$$
 \boxed{\displaystyle
 \mathcal K(t)=4\pi^2\sum_{\alpha=P,N}
  \left(\frac{\sqrt{21}}6 F_{P\alpha}
      +\frac{\sqrt7}2 F_{N\alpha}\right)g_\alpha^{QR}
 =N_c+O\!\left(x^2(1+\log^2 x)\right) .}
 \tag{1}
$$
Each pole sign cancels between its two matrix elements. Relative
signs between the two products matter. Widths alone cannot supply
them. The two rows of $F$ can have a nonzero inner product. No
one-angle description of $F$ is required.

## 2. Which anomaly is being measured?

Normalize the perturbative cubic anomaly of one left-handed
fundamental to one. For the two chiral flavour factors of QCD the
degree-six anomaly polynomial on the covering groups is
$$
 I_6=N_c\,[\operatorname{ch}_3(V_L)-\operatorname{ch}_3(V_R)]
     =\frac{N_c}2[c_3(V_L)-c_3(V_R)] .
$$
Here $V_L,V_R$ are the fundamental flavour bundles. See
[Lee, Ohmori and Tachikawa, Eq. (3.4)](https://arxiv.org/pdf/2009.00033#page=22).
The vector subgroup has zero cubic anomaly. In the prescription
preserving both vector Ward identities, one axial variation and two
vector derivatives instead probe the symmetric cubic tensor. The
commuting diagonal directions suffice because $SU(3)$ has a single
independent cubic invariant. All three matrices are traceless, so
there is no baryon-number source in this test.

For any diagonal traceless $A$ the zero-source mass term in its
divergence is
$$
 O_A=\sum_f A_{ff}m_f\bar q_f i\gamma_5 q_f.
$$
Use the renormalized insertion defined by this nonsinglet Ward
identity, including all contractions. The colour anomaly vanishes.
With $F_1,F_2$ the external field strengths, $\mathcal F=Q F_1+R F_2$ and $\widetilde F^{\mu\nu}
=\epsilon^{\mu\nu\rho\sigma} F_{\rho\sigma}/2$, the external anomaly
has magnitude and flavour structure
$N_c\operatorname{tr}(A\mathcal F\widetilde{\mathcal F})/(16\pi^2)$
up to a common orientation sign. The cross term carries a factor
two and $F_1\widetilde F_2$ supplies two powers of momentum with
coefficient two. The reduced anomaly is therefore
$$
 K_A=\frac{N_c}{4\pi^2}\operatorname{tr}(AQR).
$$
This agrees with polarizing the
[identical-source formula](https://github.com/arivero/piongap/blob/f915ff7/gauge-extensions.md).
The vector-preserving convention and one-loop exact anomaly are
described by [Bardeen](https://doi.org/10.1103/PhysRev.184.1848)
and [Adler and Bardeen](https://doi.org/10.1103/PhysRev.182.1517).
In the present case $QR=Q$ and $\operatorname{tr}(AQR)=1$.

Write $s=(k_1+k_2)^2$. Fix the scalar pseudoscalar–vector–vector
amplitude $H_A(s)$ by the Ward convention
$$
 W_A(s)=H_A(s)-K_A,
 \qquad W_A(0)=0,\qquad H_A(0)=K_A .
 \tag{2}
$$
$W_A$ is the corresponding divergence of the axial–vector–vector
amplitude after removing $\mathcal E$. The last two equalities follow
at positive masses from regularity at zero momentum. With conserved
vector sources an analytic axial vertex requires a momentum in
addition to the two field strengths, so the scalar divergence
vanishes at $s=0$. The scalar is defined by a limit, since
$\mathcal E$ itself vanishes in the soft kinematics. Our sign uses
a pole denominator $M^2-s$, as in the
[anomalous PCAC construction of Lin et al., Eqs. (4)–(10)](https://arxiv.org/pdf/2608.31024#page=2).
Equation (2) needs no saturation assumption. At positive mass the
axial symmetry is explicitly broken. The chiral anomaly coefficient
is read from the Ward identity with that breaking term included.

## 3. Separating the two poles

At a physical pole the zero-background Ward identity gives
$\langle0|O_A|\alpha\rangle=M_\alpha^2 F_{A\alpha}$. Reduction of
the connected three-point function in the total-momentum channel
therefore gives
$$
 H_A(s)=\sum_{\alpha=P,N}
  \frac{M_\alpha^2 F_{A\alpha}g_\alpha^{QR}}{M_\alpha^2-s}
  +H_A^{\rm reg}(s),\qquad M_P^2=P,\quad M_N^2=N .
 \tag{3}
$$
The regular term includes the singlet, the higher spectrum and
contact terms. It is regular in a neighbourhood of the two isolated
poles and of the origin on this ray. Equations (2) and (3) give the
exact relation $\mathcal K=4\pi^2[K_A-H_A^{\rm reg}(0)]$.

For clarity, let $\Gamma(s)$ be the real symmetric inverse propagator
in two neutral fields resolving both poles, regular near the poles
and with the sign $M^2-s$.
At a simple pole choose a real null vector $u_\alpha$ of
$\Gamma(M_\alpha^2)$. The coefficient of $(M_\alpha^2-s)^{-1}$
in its inverse is
$$
 \frac{u_\alpha u_\alpha^T}{
  -u_\alpha^T\Gamma'(M_\alpha^2)u_\alpha}.
$$
Sandwich this matrix between the amputated density and two-vector
vertices at that pole. The square roots of the denominator are the
two external normalizations. In particular one must use the residue
of **each pole at its own mass**. The strong self-energies through
one loop are affine in $s$. In a basis with the equations of motion
used to remove redundant terms one can then write
$\Gamma=\mathcal M^2-s Z$ with $Z$ positive. The two normalized
vectors are columns of $Z^{-1/2}O$ for an orthogonal $O$.
Expansion recovers all single and double poles from perturbative
mass insertions, including off-diagonal mixing. This is the
nondegenerate situation of
[Amorós, Bijnens and Talavera, §2](https://arxiv.org/pdf/hep-ph/0101127#page=3).
It does not imply orthogonality of the measured axial rows.

## 4. Why the first correction cancels

We need the **regular part** of (3) through anomalous order $p^6$.
The leading anomalous action has order $p^4$. At the next order a
loop contains one Wess–Zumino–Witten vertex and ordinary order-two
vertices. We use infinite-volume Lorentz invariance in the following
argument.

* The leading pseudoscalar insertion has an odd number of Goldstone
  legs and no vector field. At one loop its cubic term can only form
  a tadpole leaving a single exchanged line. Connecting all three
  lines to the two-vector vertex needs two loops. The order-four
  even-parity tree correction to the one-field density is momentum
  independent in the usual reduced basis.
* In the propagator the order-four even-parity trees and one-loop
  tadpoles give the affine inverse just described. Between two
  propagators an affine insertion is a proper rational function,
  including when the masses are different. After the pole locations
  and residues are updated there is no polynomial remainder.
* The anomalous two-vector tadpole has only the two external momenta
  needed by the epsilon tensor. In the bubble the anomalous vertex
  couples one vector to three Goldstones, and the ordinary vertex
  couples the other vector to two. With $q=k_1+k_2$ the tensor is
  proportional, up to assignments, to
  $\epsilon_{\mu\rho\sigma\lambda} q^\rho k_2^\sigma
    \int d^d l\,l^\lambda(2l-k_2)_\nu/[(l^2-m_i^2)((l-k_2)^2-m_j^2)]$.
  Only the metric term of the tensor integral survives. Its scalar
  depends on $k_2^2$ and the internal masses, with no remaining
  $s$ dependence. The interchanged graph has the same property.
  Thus even mass-dependent loop constants and logarithms enter
  the pole residues. They supply no separate regular term.

This is why a cancellation may be inferred for a *sum* of residues
without setting the loop correction of each mass eigenstate to zero.
For the anomalous action and the on-shell restriction compare
[Moussallam, Eqs. (1)–(5)](https://arxiv.org/pdf/hep-ph/9407402#page=3)
and [Ananthanarayan and Moussallam, Eq. (84)](https://arxiv.org/pdf/hep-ph/0205232#page=17).

For local terms write $U=u^2=\exp(i\Phi/F_0)$,
$\chi=2B_0(\mathsf s+i\mathsf p)$ in terms of scalar and pseudoscalar
sources and $\chi_\pm=u^\dagger\chi u^\dagger\pm u\chi^\dagger u$.
For pure vector sources $f_\pm=u\mathcal F u^\dagger\pm
u^\dagger\mathcal F u$. In the reduced
[odd-parity basis, Bijnens, Girlanda and Talavera, Table 2](https://arxiv.org/pdf/hep-ph/0110400#page=9)
the two relevant operators are
$$
 i\epsilon\operatorname{tr}(\chi_- f_+ f_+),\qquad
 i\epsilon\operatorname{tr}(\chi_-)\operatorname{tr}(f_+ f_+).
$$
Here and below $\epsilon$ contracts the two antisymmetric index
pairs. For a diagonal neutral field $f_-=0$. Terms with additional
Goldstone legs cannot contribute at tree level. Operator 22 contains
the divergence of a field strength and vanishes on transverse
lightlike legs. The basis also excludes additional pure-source
counterterms at this order. A pseudoscalar source with a singlet
component is allowed. Keeping the second trace is essential.

For explicit conventions take the coefficient of
$\epsilon\operatorname{tr}(\Phi\mathcal F\mathcal F)$ to be
$+N_c/(32\pi^2 F_0)$ and the coefficients of the two displayed
operators to be $t_1,t'_1$ in the sign convention of Moussallam.
To first order at zero pseudoscalar source,
$\chi_-=-4it D\Phi/F_0$, $f_+=2\mathcal F$.
At zero Goldstone field, differentiating instead along
$\mathsf p=\lambda\operatorname{diag}(m_i) A$ gives
$\partial_\lambda\chi_-=4it DA$. The local density contact and
the local pole sum thus carry opposite signs. With a factor eight
from the two field strengths in the epsilon contraction, one obtains
$$
 4\pi^2\sum_\alpha F_{A\alpha}g_\alpha^{QR}
 =N_c\operatorname{tr}(AQR)+512\pi^2t\left[
 t_1\operatorname{tr}(ADQR)+
 t'_1\operatorname{tr}(AD)\operatorname{tr}(QR)\right]
 +O\!\left(x^2(1+\log^2 x)\right).
 \tag{4}
$$
For an isovector current, identical conventional electromagnetic
probes and $m_u=m_d$, the $t_1$ term reduces to
$256\pi^2 M_{\pi,\rm LO}^2 t_1/3$, a normalization check.

Our charges give $\operatorname{tr}(QR)=0$ and
$\operatorname{tr}(ADQR)=(4-4)/3=0$. These are independent
cancellations. For instance $\operatorname{tr}(AD)=-37/3$.
This proves (1).

### A check using the two axial rows separately

The tree-level eigenproblem in the traceless plane implies
$D A_i=(b_i/2)A_i+c_i I$ for $i=P,N$.
Since $\operatorname{tr}(QR)=0$, define
$$
 \ell_i=\frac{4\pi^2\sum_\alpha F_{i\alpha}g_\alpha^{QR}}
                   {\operatorname{tr}(A_i QR)}
 =N_c+256\pi^2 t\, b_i t_1+O\!\left(x^2(1+\log^2 x)\right).
$$
The denominators are $9/\sqrt{21}$ and $-1/\sqrt7$. The common
slope per leading squared mass disappears from the intercept
$$
 \frac{b_N\ell_P-b_P\ell_N}{b_N-b_P}
 =\frac{3\ell_P-\ell_N}{2}=\mathcal K.
$$
Using $P,N$ in place of $b_P,b_N$ in the intercept changes the
answer only at the next order. The opposite signs also explain the
two leading pole contributions $3N_c/2$ and $-N_c/2$. Omitting the
heavier state gives an order-one error even as all three masses
vanish.

## 5. Two spacelike samples

The following combination avoids fitting timelike pole residues
and makes no use of a measured value at $s=0$.
$$
 \boxed{\displaystyle
 \mathcal K_{\rm space}(t)=
 4\pi^2\frac{2(P+N)}{N-P}\,[H_A(-P)-H_A(-N)]
 = N_c+O\!\left(x^2(1+\log^2 x)\right).}
 \tag{5}
$$
Indeed, the difference acting on either $P/(P-s)$ or $N/(N-s)$
gives $(N-P)/(2(P+N))$. A constant regular term drops out.
Section 4 proves the necessary constancy through order six.
The physical masses in both the prefactor and arguments are
important here. At the next order the two tests can differ through
the momentum dependence of the remaining spectrum and contacts.
The leading separate predictions are
$$
 H_A(-P)/K_A\longrightarrow 3/8,\qquad
 H_A(-N)/K_A\longrightarrow 1/8.
$$

For $s=-w^2$ take real Minkowski momenta
$k_1=(w/2,0,0,w/2)$ and $k_2=(-w/2,0,0,w/2)$, with transverse
polarizations along the first two spatial axes. One vector leg is
crossed. Both vector virtualities stay zero. A Euclidean evaluation
can Fourier transform the spatial coordinates and use the opposite
time weights $\exp[\pm w(\tau_1-\tau_2)/2]$ with the density at
time zero, choosing signs to match the Fourier convention. For each
time ordering the individual vector channel must have threshold
energy above $w/2$ at spatial momentum of magnitude $w/2$. This
holds for a strictly positive invariant threshold. The total
inserted energy is zero. Check the long-time tails as the masses
decrease. See [Ji and Jung](https://arxiv.org/abs/hep-lat/0101014)
for the Euclidean photon-state method.

A lattice test should use all connected and disconnected contractions,
normalize the nonsinglet divergence and both vector currents
independently, and retain the Ward-preserving contact prescription.
Interpolate to the required momenta and control the continuum and
infinite-volume limits. The limits at fixed $M_P L$ in the
finite-volume study use different kinematics. As a sensitivity
check, if $P,N$ are known and the two samples have equal independent
fractional errors $f$, the leading fractional standard deviation
of (5) is $\sqrt{5/2}\,f$. Propagate their actual covariance and
the mass dependence of the sampling points and prefactor together.

## 6. How far does the cancellation extend?

At anomalous order eight an allowed local structure is the
Hermitian, charge-conjugation-even completion of
$i\epsilon\operatorname{tr}(\chi_-\chi_+ f_+ f_+)$.
It gives $\operatorname{tr}(AD^2QR)=-4$. Thus exact two-pole
saturation at positive masses is unprotected.

The limit on flavour cancellation has a simple matrix proof. Put
$C_k=\operatorname{tr}(AD^k QR)$,
$D_k=\operatorname{tr}(AD^k)\operatorname{tr}(QR)$ and
$D_{11}=\operatorname{tr}(AD)\operatorname{tr}(DQR)$.
For every diagonal traceless choice of the currents on this ray,
$$
 49C_0=28C_1-3C_2-14D_1+D_2+D_{11}.
$$
Differentiate the Cayley–Hamilton identity for $D+zA$ at $z=0$
and trace against $QR$. The first two elementary symmetric functions
of $D$ are $14,49$. Their derivatives are zero and
$-\operatorname{tr}(AD)$, and the derivative of the determinant
is $\operatorname{tr}(AD^2)-14\operatorname{tr}(AD)$.

At order six the two independent responses are $C_1,D_1$. At order
eight $C_2$ comes from the operator above, and $D_2,D_{11}$ arise
from the symmetry completions of
$$
 i\epsilon\operatorname{tr}(\chi_-\chi_+)\operatorname{tr}(f_+ f_+),
 \qquad i\epsilon\operatorname{tr}(\chi_-)
                  \operatorname{tr}(\chi_+ f_+ f_+).
$$
Their linear neutral vertices survive the transverse on-shell
restriction. Only the span of allowed deformations matters, even if a
different basis expresses one in terms of others. Thus a fixed linear
combination of diagonal flavour tests cancelling every such local
response through order eight would kill the anomaly $C_0$ too.
This conclusion applies to flavour combinations at a common mass ray
and fixed real-vector virtualities.

Mass variation supplies another test. Along the fixed ray, terms at
the next order have the form $x^2\sum_{j=0}^2 a_j\log^j x$.
For either (1) or (5), combine the four measurements at
$t,t/2,t/4,t/8$ with weights
$$
 (-1,12,-48,64)/27.
$$
The generating polynomial $(4z-1)^3/27$ equals one at $z=1$ and
has a triple zero at $1/4$. This eliminates the whole order-eight
term, provided the same chiral regime and source definitions apply
at each scale. If the remaining errors are bounded by $C y^3$ for
the four values $y=x,x/2,x/4,x/8$, the projected remainder is at
most $C x^3/8$. The finite-range constant must include higher logs.
Independent equal-variance errors grow in standard deviation by
$\sqrt{6545}/27$. Neither a bound on the unknown higher orders nor
the precision of an actual simulation follows from the anomaly.

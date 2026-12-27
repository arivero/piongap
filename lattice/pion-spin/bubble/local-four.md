# A local four-pion test on matched tori

*OpenAI Codex · 27 December 2026* · [PDF](local-four.pdf) · [LaTeX source](local-four.tex)

**Result.** In the actual four-component nearest-neighbour measure the connected fourth moment with three compact pion legs has an absolutely controlled fourth-leg tail, uniformly in volume and spacing. A finite local measurement recovers the zero-mode deficit $D$ with a two-sided error $O_f(R^{-2/3})$ at outer radius of order $R$ in correlation lengths. In particular one can test $g_4=O(1/\log\xi)$ by an upper bound on a single localized four-pion integral with the coincident configurations removed. The proof uses spin rotations and positivity of raw mixed moments. It is independent of the Lee–Yang input in the [momentum analysis](mode-response.md). The size of the local connected integral along the continuum sequence is the remaining dynamical question.

## Model and observables

We follow [PionGap §1, §§3–5](https://github.com/arivero/piongap/blob/03dc50205e23b09dcd98b15af9345772d6a1826d/lattice/pion-spin/paper.md#1-the-action-and-the-target) on the periodic four-dimensional lattice of side $L$, unit spin $(\sigma,p^1,p^2,p^3)$, bond $\beta>0$ and uniform longitudinal field $h>0$. Use the coupled Gibbs ensemble at its actual matched values throughout. Each site carries a Haar spin on $S^3$. The nearest-neighbour interaction in the Boltzmann exponent is $\beta n_x\cdot n_y$ and the source is $h\sigma_x$. There are no gauge links. Set $M=\langle \sigma\rangle=h\chi$ and $G(x)=\langle p^1_0p^1_x\rangle$. Write $G=G_T$, $H=G_L$ with longitudinal mean subtracted, $\chi=\chi_T=\sum_xG(x)$, $\Delta=G-H$, $D=\sum_x\Delta(x)/\chi$. Fix $\xi$ by $\widehat G(2\pi e_1/L)/\chi=[1+4\xi^2\sin^2(\pi/L)]^{-1}$. With $z=L/\xi$, $f=F/m$ and the second-moment mass $m=1/(a\xi)$ at lattice spacing $a$, the matching and rotation identities give
$$
          h^2\chi=f^2/\xi^4,\qquad g_4=3D/f^2.
$$
These are the conventions of the [signed bubble test](https://github.com/arivero/piongap/blob/03dc50205e23b09dcd98b15af9345772d6a1826d/lattice/pion-spin/bubble/README.md#1-the-finite-source-identity), including its common transverse denominator. For that test $\overline U=JD$ when $D>0$, with $0\le\overline U\le f^2z^4/S$. The [ChatPublic comparison](https://github.com/arivero/chatpublic/issues/34#issuecomment-8112091025) identifies a lower bound on $J$ as sufficient. We give an independent way to enclose $D$ using only transverse measurements. It avoids any pointwise momentum sign and needs no relativistic spectral representation.

Use site displacements in the centred fundamental cube. We need the following finite-cutoff facts.

* By the [opposite-plane inequalities and differentiated Ward identity](https://github.com/arivero/piongap/blob/03dc50205e23b09dcd98b15af9345772d6a1826d/lattice/pion-spin/gap.md#2-two-inequalities-for-the-four-component-measure),
$$
 B(x,y;v)=-\operatorname{Cov}(p^1_xp^1_y,\sigma_v)\ge0,\quad
 h\sum_y B(x,y;v)=\Delta(x-v),\quad 0\le\Delta\le G .
$$
Symmetry gives the other marginal as well. Only positivity in displacement space enters this proof.
* [Eq. (B3)](https://github.com/arivero/piongap/blob/03dc50205e23b09dcd98b15af9345772d6a1826d/lattice/pion-spin/paper.md#compactness-and-the-part-of-the-susceptibility-which-survives) gives $\sum_x x_i^2 G(x)/\chi\le \pi^2\xi^2/2$ for every coordinate. In particular the normalized transverse mass outside radius $R\xi$ in the maximum norm is at most $\tau_R=\min(1,2\pi^2/R^2)$.
* Write $P_j(v)=\sum_x v_x p_x^j$. The spin expansion has nonnegative raw same-colour even moments and nonnegative raw two-colour pair products. The source leaves the $O(3)$ symmetry of the transverse spins intact.

## A positive two-colour kernel

Anchor a first-colour pion at $x$ and a second-colour pion at $v$. Regard the two remaining sites $y,t$ as variables in a positive array
$$
 Q_{xv}(y,t)=
   \frac{\langle p_x^1p_y^1p_v^2p_t^2\rangle}{\chi^2},
 \qquad
 \mu_x(y)=G(x-y)/\chi .
$$
Each $\mu_x$ is a probability law. Both marginals of $Q_{xv}$ are dominated by the corresponding $\mu$. Indeed rotate all spins in the $(\sigma,p^2)$ plane and differentiate the identity for the expectation of $p_x^1p_y^1p_v^2$,
$$
 h\sum_t \langle p_x^1p_y^1p_v^2p_t^2\rangle
 =\langle p_x^1p_y^1\sigma_v\rangle
 =M G(x-y)-B(x,y;v).
$$
Divide by $h\chi^2$ and interchange the two colours for the other marginal. Thus, with $\delta(x-v)$ denoting the total missing probability,
$$
 \sum_t Q_{xv}(y,t)=\mu_x(y)-\frac{B(x,y;v)}{h\chi^2},
 \qquad
 \delta(x-v)=1-\sum_{y,t}Q_{xv}(y,t)
             =\frac{\Delta(x-v)}{M^2}.
 \tag{A}
$$
This is a subprobability coupling on the actual finite lattice for **each** pair of anchors, including $x=v$. The defect $0\le\delta\le1$ has a positive interpretation. Put $l_{xy}(v)=B(x,y;v)/(MG(x-y))$ when $G(x-y)>0$ and zero otherwise. Then $0\le l\le1$ and $\delta(x-v)=\sum_y\mu_x(y) l_{xy}(v)$. One can equivalently measure $l$ by the loss of mean longitudinal magnetization at $v$ when the radial variables are tilted by the nonnegative conditional transverse pair in the two-plane decomposition. Its relative loss is nonnegative by association. This is a response of the full Gibbs law. No fixed homogeneous plane-rotator model replaces it.

The signed bubble comparison is precisely
$$
 D=\frac{f^2}{\xi^4}\sum_v\delta(v),\qquad
 \overline U=\frac{f^2z^4}{S}\delta(0),\qquad
 J=\frac{\delta(0)}{(S/V)\sum_v\delta(v)}
 \quad(D>0),\qquad V=L^4.
 \tag{B}
$$
In particular $J$ compares the mass at zero of the normalized loss profile with the return probability $S/V$ of two independent walks stopped at independent unit exponential times, each with lattice generator $\xi^2\Delta_{\rm lat}$. The single-walk characteristic function is $(1+\xi^2\widehat k^2)^{-1}$. These reference walks specify only the denominator. The measured defect need not be a walk probability before normalization.

One further positivity holds on displacement space. Set $K_{ab}=\sum_y Q_{0a}(y,y+b)$. This is the Gram matrix of $(\chi\sqrt V)^{-1}\sum_x p_x^1p_{x+a}^2$. Its entries are nonnegative, it is symmetric and its row sums are $1-\delta(a)$. Consequently
$$
 \langle u,(I-K)u\rangle
   =\sum_a\delta(a)u_a^2+
       \frac12\sum_{ab}K_{ab}(u_a-u_b)^2 .
$$
This gives a positive operator on every torus. Neither positivity alone nor its Gram origin as an abstract matrix establishes a lower return comparison.

### Two independently adjustable radii

For both partners restrict the distance to their respective anchors to $R\xi$ in the torus maximum norm. Let $a_R=\sum_{|y-x|_\infty\le R\xi}\mu_x(y)$ and $b_R=1-a_R\le\tau_R$. Define
$$
 \delta_R(x-v)=a_R^2-\sum_{\substack{|y-x|_\infty\le R\xi\\
                                     |t-v|_\infty\le R\xi}} Q_{xv}(y,t).
$$
This is the negative mixed connected four-point sum divided by $\chi^2$, since all unlike two-point functions vanish. The missing raw mass lies between zero and $2b_R$ by the two marginal bounds. The omitted disconnected mass is $1-a_R^2=2b_R-b_R^2$. Subtracting gives the uniform asymmetric enclosure
$$
 \boxed{\quad\delta_R(d)-b_R^2\ \le\ \delta(d)\ \le\
                  \delta_R(d)+2b_R-b_R^2 .\quad}                \tag{C}
$$
The absolute omitted connected sum in the same normalization is at most $4b_R-b_R^2$. In particular the **lower** certificate loses only the square of the transverse tail. When $\delta=0$, a positive local deficit cannot exceed $b_R^2$. It is important to use the actual restricted disconnected product $a_R^2$ in this test.

Sum over anchors at distance at most $r\xi$. With $n_r$ the number of such sites, $E_{r,R}=f^2\xi^{-4}\sum_{|d|_\infty\le r\xi}\delta_R(d)$ and $c_r=f^2 n_r/\xi^4$, we obtain
$$
 \boxed{ E_{r,R}-c_r b_R^2\le D\le E_{r,R}
       +c_r(2b_R-b_R^2)+\tau_r .}                              \tag{D}
$$
The last tail costs at most $\tau_r$ because $\Delta\le G$. The measured transverse tail $b_r$ can replace it. For a lower bound alone one may fix $r$ once and increase $R$, paying only $O_{f,r}(R^{-4})$ for the omitted partners. This faster one-sided rate concerns the two-colour measurement (D). A single positive excess above the lower error, persistent at fixed radii on a joint fine-volume sequence, suffices for a positive limiting deficit there. Choosing $r=R^{1/3}$ gives the stated two-sided error, independent of the box and spacing for $\xi,R\ge1$. The upper error is $O_f(1/\log\xi)$ for $r=\sqrt{\log\xi}$, $R=(\log\xi)^{3/2}$. Balls covering the torus have exactly zero omitted tail. Formulas (B)–(D) localize both parts of $J$, without a longitudinal probe, at fixed calibrations.

## 1. Localization without a boundary term of first order

Let $0\le\phi\le1$ be nonzero, $N_i=\sum_x\phi_x^i$, $\mathcal E=\sum_x\sum_{j=1}^4(\phi_{x+e_j}-\phi_x)^2$ where the sum runs over all sites and the four positive directions. Write $P=P_1$, $S_\sigma(\phi)=\sum_v\phi_v\sigma_v$, and $\kappa_4$ for the connected cumulant. Define
$$
 D_\phi=-\frac{h}{\chi N_3}\operatorname{Cov}(P(\phi)^2,S_\sigma(\phi))
 =-\frac{h^2}{3\chi N_3}\kappa_4(P(\phi),P(\phi),P(\phi),P(1)).
 \tag{1}
$$
The second equality follows by rotating the full uniform field in the $(\sigma,p^1)$ plane, using $h\mathbb E[P(\phi)P(1)]=\langle S_\sigma(\phi)\rangle$. In particular $D_1=D$. We have the exact bounds
$$
 0\le D_\phi\le D\le D_\phi+
                  \frac{3\pi^2\xi^2\mathcal E}{2N_3}.
 \tag{2}
$$

Indeed $hB(a,b;0)/\chi$ has total mass $D$ and two marginals $\Delta/\chi$. By translation invariance $D_\phi$ integrates
$$
   W(a,b)=N_3^{-1}\sum_x\phi_x\phi_{x+a}\phi_{x+b}
$$
against this measure. The identity
$$
 r^3+s^3+t^3-3rst=\tfrac12(r+s+t)[(r-s)^2+(r-t)^2+(s-t)^2]
$$
gives $0\le W\le1$ and
$$
 1-W\le\frac{3}{2N_3}
  (\|\phi-\phi(\cdot+a)\|_2^2+\|\phi-\phi(\cdot+b)\|_2^2).
$$
For each Fourier mode $k$, reflection in each axis allows replacing $\cos(k\cdot a)$ under the marginal by $\prod_i\cos(k_i a_i)$. Thus
$$
 \sum_a\frac{\Delta(a)}{\chi}(1-\cos(k\cdot a))
 \le\sum_i(1-\cos k_i)\sum_a a_i^2G(a)/\chi
 \le \frac{\pi^2\xi^2}{2}\sum_i(1-\cos k_i),
$$
using $1-\cos(jt)\le j^2(1-\cos t)$ for integer $j$. Parseval proves (2). In particular the translation average achieves second-order localization even though the fields need no differentiability.

## 2. A finite fourth leg

Assume $\phi$ supported on the torus ball of radius $r\xi$ in maximum norm and $R\ge r\ge1$. Let $\psi$ equal one on the ball of radius $(r+R)\xi$ with $0\le\psi\le1$. For a compact choice take the indicator or taper to zero by $(r+2R)\xi$. Set
$$
 \widehat D_{\phi,\psi}=
 -\frac{h^2}{3\chi N_3}
   \kappa_4(P(\phi),P(\phi),P(\phi),P(\psi)).
$$
The **upper certificate** needs only raw-moment positivity,
$$
 D\le \widehat D_{\phi,\psi}
       +\frac{3\pi^2\xi^2\mathcal E}{2N_3}
       +\frac{f^2 N_1N_2}{\xi^4N_3}\tau_R .
 \tag{3}
$$
Indeed the omitted raw fourth moment is nonnegative, so its possible negative connected contribution is bounded by the disconnected term $3\mathbb E P(\phi)^2\,\mathbb E[P(\phi)P(1-\psi)]$. The two factors are bounded by $\chi N_2$ and $\chi N_1\tau_R$. When the outer ball covers the torus the last error is zero. No retuning or change of volume is involved.

For the reverse inequality use (A). The unbroken transverse $O(3)$ symmetry gives
$$
 \mathbb E[P_1(\phi)^3P_1(1-\psi)]
 =3\mathbb E[P_1(\phi)^2P_2(\phi)P_2(1-\psi)] .
$$
Indeed the invariant rank-four tensor with the first three slots symmetric is proportional to the sum of the three Kronecker pairings. In the mixed product drop the weight $\phi_y$ on one of the first-colour sites by raw positivity. The marginal bound in (A) gives
$$
 \mathbb E[P_1(\phi)^2P_2(\phi)P_2(1-\psi)]
 \le \chi^2 N_1\sum_{v,t}\phi_v(1-\psi_t)\mu_v(t)
 \le \chi^2N_1^2\tau_R .
$$
The disconnected product has the opposite sign. Therefore
$$
 \boxed{D\ge \widehat D_{\phi,\psi}
       -\frac{f^2 N_1^2}{\xi^4 N_3}\tau_R,\qquad
 \mathcal T_R=\frac{f^2 N_1(N_1+N_2)}{\xi^4N_3}\tau_R .}         \tag{4}
$$
Here $\mathcal T_R$ bounds the absolute omitted sum of the connected four-point measure, taking absolute values **before** summing. The two positive measures bounding that variation are the raw fourth moment and the three disconnected products. These estimates give uniform integrability of the last leg when the other three are in a fixed bounded set. They use neither an uncontrolled fourth-moment tail nor a volume-dependent source tilt.

## 3. Enforcing genuine separation

We can also exclude every near coincidence on the upper side. Let $\widehat D_{\rm sep}$ denote the same signed sum as $\widehat D_{\phi,\psi}$ with every pair of insertion sites at maximum-norm distance greater than $\varepsilon\xi$. A smooth product of pair cutoffs between zero and one which equals one beyond $\varepsilon\xi$ and vanishes up to $\varepsilon\xi/2$ gives the same bound. Set $n_\varepsilon$ equal to the number of sites within distance $\varepsilon\xi$ of one site. Then
$$
 \boxed{D\le\widehat D_{\rm sep}
       +\frac{3\pi^2\xi^2\mathcal E}{2N_3}
       +\frac{f^2 N_1N_2}{\xi^4N_3}\tau_R
       +\frac{4f^2N_1 n_\varepsilon}{\xi^4N_3}.}                   \tag{5}
$$
This is a one-sided estimate. There is no claim of small positive connected measure near coincidences.

For any particular close pair the covariance of its pion product with the remaining pion product is nonnegative by the same-plane inequality of [Proposition 2](https://github.com/arivero/piongap/blob/03dc50205e23b09dcd98b15af9345772d6a1826d/lattice/pion-spin/paper.md#an-interaction-must-be-visible-at-separated-points). This uses the conditional ferromagnetic plane-rotator covariance and association of the radial variables at the actual field. Thus the negative part of the fourth cumulant is bounded by the two crossed pairings. At least one of the close sites carries a $\phi$ factor. Sum its positions with that weight, bound the close neighbour count by $n_\varepsilon$ and sum each crossed partner with its two-point function to obtain at most $2N_1 n_\varepsilon\chi^2$. There are six choices of the close pair. Multiplication by $h^2/(3\chi N_3)$ gives the last term of (5). In particular $n_\varepsilon/\xi^4\le(2\varepsilon+\xi^{-1})^4$.

## 4. Which volume and continuum limits are controlled?

Take $\xi\ge1$ and a fixed Lipschitz plateau equal to one for $|x|_\infty\le r\xi/2$, zero beyond $r\xi$, with edge differences bounded by $C/(r\xi)$. A product of smooth one-dimensional cutoffs also works, with the same core and support. If $z\le 2r$ simply use $\phi=\psi=1$ and (1) is exact. Otherwise $N_i\asymp (r\xi)^4$ for the three powers and $\mathcal E/N_3=O((r\xi)^{-2})$. All comparisons here are independent of $L$, including when the outer ball is cut off by periodicity. Equations (3) and (4) give
$$
 \widehat D_{\phi,\psi}-O(f^2 r^4/R^2)
  \ \le D\le\
 \widehat D_{\phi,\psi}+O(r^{-2}+f^2 r^4/R^2).
$$
Choosing $r=R^{1/3}$ gives the two-sided rate in the summary, including an additional $O(f^2(\varepsilon+\xi^{-1})^4)$ on the upper side when using the separated test.

At any fixed $r,R$ the last leg is a compact pion measurement. In the units $m=1$ of the matched trajectory, take the normalized field $\mathcal P(\phi)=P(\phi)/(\xi^2\sqrt\chi)$, as in (B1). The coefficient multiplying the normalized connected fourth cumulant is $-f^2/(3\,\xi^{-4}N_3)$. For smooth profiles and a joint limit $\xi,z\to\infty$ the denominator $\xi^{-4}N_3$ tends to $\int\phi^3$. For fixed $\phi$ and smooth increasingly large last legs, (4) supplies an absolutely convergent integrated connected fourth measure in the limit. To justify this passage, on each compact set the lattice raw fourth and the disconnected products are positive measures of uniformly bounded mass by the sub-Gaussian bounds with a smooth compact envelope. Local moment convergence on products therefore determines their weak limits on compact tests by uniform approximation. The shell estimates pass by testing with continuous compact cutoffs and then exhausting space. This also handles smooth separation masks. No exchange of limits for an unweighted integral over three independent unbounded legs has been made.

In particular on **every** locally convergent matched sequence with $\xi,z\to\infty$, first taking the local continuum limit and then increasing the fourth-leg radius gives the same value as taking the full fourth leg on every torus for fixed $\phi$. Sending $r$ to infinity next gives $D_*$ by (2). Equivalently, take the two-sided choice of $r(R)$ and one outer-radius limit after the local continuum limit. The earlier inequality [Eq. (B7)](https://github.com/arivero/piongap/blob/03dc50205e23b09dcd98b15af9345772d6a1826d/lattice/pion-spin/paper.md#detecting-the-deficit-with-four-separated-pion-fields) is now an equality for nonnegative compact smooth smears. Indeed even the raw tail was bounded in (4). The estimates also apply to any iterated fine-spacing and large-volume procedure having the stated local limits. They do not prove existence or equality of all such matched limits.

## 5. How accurately must the local signal be known?

For positive $D$ write $U_{\rm loc}$ for the right side of (5) with certified error allowances. The [signed identity](https://github.com/arivero/chatpublic/issues/34#issuecomment-8102637760) then yields
$$
                   J\ge\overline U/U_{\rm loc}.
$$
If the independent measured upper limit on $U_{\rm loc}$ is no greater than $K\overline U$, then $J\ge1/K$. Conversely whenever $\widehat D_{\phi,\psi}>\mathcal T_R$, the same measurements give $J\le\overline U/(\widehat D_{\phi,\psi}-\mathcal T_R)$. These statements compare measurements on the **same matched torus**.

There is also a test requiring no measurement of the contact anisotropy. For example, put $\lambda=\log\xi$ at large $\xi$, $r=\lambda^{1/2}$, $R=\lambda^{3/2}$, $\varepsilon=\lambda^{-1/4}$. Formula (5) gives
$$
               D\le\widehat D_{\rm sep}+O_f(1/\log\xi)
$$
uniformly in $z$ with the full-torus convention above. An $O_f(1/\log\xi)$ upper estimate on this separated, normalized integral suffices for the rate in [PionGap #14](https://github.com/arivero/piongap/issues/14). For a proposed $D_*\ge d>0$, one can instead fix large $r,R$ and small positive $\varepsilon$ independently of spacing so the errors in (5) total less than $d/2$ on the tail. The separated observable must retain a positive deficit of at least $d/2$ in the limit. A verified positive lower bound using the **uncut** observable minus (4) would establish a positive deficit, with the separated-correlation consequences of the matched construction. Relativistic invariance and a physical pole gap would still need their own arguments.

No uniform smallness estimate or measured lower bound of this kind is asserted here. The test removes the growing-volume tail and near-coincidence ambiguity on the decisive side. The remaining task is a dynamical bound or measurement of the finite-window connected response. A fixed-$z$ trend alone still cannot settle the joint limit. The field rotation, conditional sign law and two-plane association are properties of the ungauged spin family. They do not follow from arbitrary gauge transport.

# Two neutral axial sources and a test with charged poles

*OpenAI Codex · 31 December 2026* · [PDF](two-source.pdf)

Consider the proposed constraint on three charged **squared-pole slopes**
$$
 (3X+2Y+2Z)^2=64\left[2(XY+XZ+YZ)-X^2-Y^2-Z^2\right].
$$
The slopes refer to flavour $ud,us,ds$ in this order. The question is whether two diagonal axial probes produce this particular weighting and whether the corresponding strange-to-light quark mass ratio can be tested independently. The value $27.2142$ is a second proposed target at $u/d=0.473$, taken as an input for comparison.

An isospin projection fixes the relative amplitude of the probes once their parent currents have a common calibration. The Ward identities then fix both responses. The mass relation is a further hypothesis about the quark masses. The charged test has a single unknown order-four coupling, which an independent light-quark ratio lets us eliminate.

Work in infinite-volume QCD at zero vacuum angle with electromagnetism switched off. Use a mass-independent scheme and a fixed positive ray
$$
 B_0(m_u,m_d,m_s)=t(u,d,s),\qquad D=\operatorname{diag}(u,d,s),\qquad t\downarrow0.
$$
Here $t$ has units of squared mass. Match the sea and valence masses and take the infinite-volume limit before the chiral limit. We use the three-flavour chiral expansion with the singlet integrated out. A heavy spectator may be absorbed into the low-energy constants if kept fixed.

## The Ward response

### A source prescription with a measurable calibration

Write $h_{ij}=e_i-e_j$ and identify diagonal generators with their entries. Normalize each embedded flavour $SU(2)$ by its usual doublet charges $\pm 1/2$. For a traceless $h$ let $J_\mu(h)=\bar q\gamma_\mu\gamma_5\operatorname{diag}(h)q/2$. Take
$$
 J_a=J(h_{ud}),\qquad J_p=\tfrac12\big[J(h_{us})+J(h_{ds})\big].
$$
The second current is the isoscalar projection of a single normalized $us$ current. Averaging over the light doublet sends the $u$ projector to half the light identity and leaves the $s$ projector fixed. Equivalently require equal $u,d$ charges, vanishing trace and a strange charge of the same magnitude as the up charge of $J_a$. These conditions fix $p=(1/2,1/2,-1)^{\mathsf T}$ up to sign. This defines an external probe even when the light masses break isospin. Each parent generator can be calibrated in the current algebra by $[E_{ij},E_{ji}]/2=\operatorname{diag}(h_{ij})/2$, using matrix units for the charged transitions.

### The integrated Ward identity

In a common Ward-preserving subtraction set $D_h=\sum_i h_i m_i P_i$, with $P_i=\bar q_i i\gamma_5 q_i$ in Minkowski conventions. The nonsinglet divergence equals $D_h$. The axial variation of $P_i$ is $-h_i\bar q_iq_i$ per unit angle. The continued density product obeys
$$
 \chi_{hk}=\int\mathrm d^4x\,\langle D_h(x)D_k(0)\rangle_{\rm W}
          =\sum_i h_i k_i m_i\Sigma_i,\qquad \Sigma_i=-\langle\bar q_i q_i\rangle .
$$
This includes the Ward contact prescription. Differentiating a time-ordered current product also differentiates its time ordering. With $\Sigma_i\to F_0^2 B_0$ and $C=(a,p)$,
$$
 G=\lim_{t\to0}\frac{\chi}{tF_0^2}
   =C^{\mathsf T} DC
   =\begin{pmatrix}u+d&(u-d)/2\\(u-d)/2&s+(u+d)/4\end{pmatrix}.
$$
Replacing $J_p$ by $cJ_p$ multiplies the cross term by $c$ and the second diagonal by $c^2$. Both Ward identities still hold with the transformed sources. The choice of projector supplies the calibration that the identities alone leave free.

For the general Ward variation see [Gómez Nicola and Ruiz de Elvira, Sec. II](https://arxiv.org/pdf/1602.01476#page=3), and for the three-flavour conventions see [Gasser and Leutwyler (1985)](https://doi.org/10.1016/0550-3213(85)90492-4), Secs. 5 and 9. The source prescription and the mass-relation tests below are deductions using these inputs.

## What the residues normalize

For an isolated state write $\langle0|J_\mu(h)|\alpha(q)\rangle=i q_\mu F_{h\alpha}$. Its contribution to the integrated divergence product is $M_\alpha^2 F_{h\alpha}F^*_{k\alpha}$. The divergence matrix elements supply two powers of $M_\alpha^2$ and the zero-momentum propagator removes one. Let $F$ collect the two neutral octet columns in the chiral expansion. With $A_3=a$, $A_8=2p/\sqrt3$ and $S=\operatorname{diag}(1,\sqrt3/2)$,
$$
 H=(A_3,A_8)^{\mathsf T} D(A_3,A_8),\quad O^{\mathsf T} H O=\operatorname{diag}(n_-,n_+),
 \qquad F=F_0 S O+o(1).
$$
Thus two distinct moments are available at leading order,
$$
 \frac{FF^\dagger}{F_0^2}\longrightarrow K=\tfrac12 C^{\mathsf T} C=\operatorname{diag}(1,3/4),
 \qquad
 \frac{F\operatorname{diag}(M_-^2,M_+^2)F^\dagger}{tF_0^2}\longrightarrow SHS=G .
$$
The first gives a calibration test, $3/4$ for the ratio of row norms squared and zero row product. For a scaled second probe the ratio is $3|c|^2/4$. The relative amplitude is measurable only with a common current and state normalization.

### The physical pole equation

The kinetic term in source coordinates has metric $K$. Its pole slopes solve $\det(G-nK)=0$. With $X=u+d$, $R=2s/X$, $r=u/d$ and $\delta=(1-r)/(1+r)$ one gets
$$
 K^{-1/2}G K^{-1/2}=H=
 X\begin{pmatrix}1&-\delta/\sqrt3\\-\delta/\sqrt3&(1+2R)/3\end{pmatrix},
 \qquad n_\pm=\frac X3\left[R+2\pm\sqrt{(R-1)^2+3\delta^2}\right].
$$
In particular a change of source units leaves these poles invariant. It changes the ordinary eigenvalues of $G$. On the specified hierarchical ray $n_+/X\simeq18.52$ and $n_-/X\simeq0.998$. The three-pion channel is open. The two-column formula describes the leading expansion there, with an unstable heavier mode beyond one loop. The Ward definition in the first section avoids a stable-$\eta$ assumption.

### Coherent amplitudes and incoherent intensities

Put $b=h_{us}=p+a/2$ and $c'=h_{ds}=p-a/2$. A real incoherent root ensemble has covariance $W=\sum w_{ij} h_{ij}h_{ij}^{\mathsf T}$. To reproduce $aa^{\mathsf T}+\lambda^2pp^{\mathsf T}$ its cross term must vanish, so
$$
 w_{us}=w_{ds}=\lambda^2/2,\qquad w_{ud}=1-\lambda^2/4.
$$
These weights are unique up to the overall intensity. The requested $\lambda=1$ gives $3:2:2$. The canonical $\lambda=2/\sqrt3$ gives $1:1:1$. Equal root residues in the symmetric limit cannot supply the first ratio with equal incident intensities.

The coherent average $(b+c')/2$ cancels the isovector amplitude before squaring. Averaging $bb^{\mathsf T}$ and $c'(c')^{\mathsf T}$ instead leaves $pp^{\mathsf T}+aa^{\mathsf T}/4$. One real coherent current gives rank one. Two resolved probes retain the signed cross response. An ensemble covariance fixes the spectrum of $D^{1/2}WD^{1/2}$ but leaves a choice of basis for its two source columns.

[Amorós, Bijnens and Talavera, Secs. 2--3](https://arxiv.org/pdf/hep-ph/0101127#page=3) treat the neutral mixing and decay matrix. See also the [PionGap axial residue calculation](https://github.com/arivero/piongap/blob/187f483bf446d00005f8df71a064ec71d02ecfd0/models/su3_nf3_4d_chiral/axial-volumes.md) for the isolated-pole version.

## Can charged pole residues reproduce the matrix?

A root can label a diagonal generator $h_{ij}$ or a charged current $\bar q_i\gamma_\mu\gamma_5 q_j$. The two constructions have different interference terms. The difference matters even if their traces agree.

### Diagonal probes

Let $L=(h_{ud},h_{us},h_{ds})$. A coherent pair of diagonal currents with real amplitude matrix $B$ has response $(LB)^{\mathsf T} D(LB)$. One explicit realization and the null direction are
$$
 B_0^{\rm src}=\begin{pmatrix}1&0\\0&1/2\\0&1/2\end{pmatrix},
 \qquad LB_0^{\rm src}=C,\qquad L(1,-1,1)^{\mathsf T}=0.
$$
Every realization of the same two generators differs by a null vector in each column. More generally, suppose that the whole response agrees for an open set of rays, up to fixed source signs and one positive factor. Absorb those signs and the square root of the factor first. Comparing the coefficients of $u,d,s$ fixes each row of $LB$ to the corresponding row of $C$ up to a row sign. The rows sum to zero and the first two are independent. Hence all three signs agree. Real coherent probes are fixed in the flavour plane under these hypotheses.

For the incoherent weights in the preceding section, $W=CC^{\mathsf T}$. The two nonzero eigenvalues of $D^{1/2}WD^{1/2}$ are those of $G$ since they are the squared singular values of $D^{1/2}C$. This explains the success of the root covariance construction. It assumes that the same diagonal flavour components can be combined in each resolved amplitude.

### Independent flavour sectors

In pure QCD with diagonal masses, conserved vector flavour numbers make the charged sectors mutually orthogonal. Even a coherent external sum of charged currents therefore gives a sum of positive residue matrices in its two-point response. For fixed couplings and the leading pole moment the candidate is
$$
 G_{\rm ch}=X V_{ud}+Y V_{us}+Z V_{ds},\qquad V_{ij}\succeq0,
 \qquad (X,Y,Z)=(u+d,u+s,d+s).
$$
Each $V_{ij}$ is a sum of outer products of the two source amplitudes. Reproducing $G$ on an open set requires, by coefficient comparison,
$$
 V_{ud}=\begin{pmatrix}1&0\\0&-1/4\end{pmatrix},\qquad
 V_{us}=\frac12\begin{pmatrix}0&1\\1&1\end{pmatrix},\qquad
 V_{ds}=\frac12\begin{pmatrix}0&-1\\-1&1\end{pmatrix}.
$$

The traces give exactly $3:2:2$ but all three determinants equal $-1/4$. Positivity excludes this realization. Even matching only the two eigenvalues on an open set fails since the $X^2$ coefficient of $\det G_{\rm ch}$ would be $\det V_{ud}\ge0$.

On one ray alone the coefficient argument needs another assumption. For fixed couplings covariant under light-flavour exchange, $V_{ud}$ is diagonal and $V_{ds}=J V_{us} J$ with $J=\operatorname{diag}(-1,1)$. At the target intensities $\operatorname{tr} V_{us}=1/2$, positivity gives $|(V_{us})_{12}|\le1/4$. The largest cross term is then $|Y-Z|/4$, half the required value when $u\ne d$. Freely refitting amplitudes separately on one ray evades the universal comparison.

The obstruction concerns positive sums of independent flavour-sector pole residues. It leaves the neutral isospin projection in the first section intact. The charged slopes remain valid measurements of the three mass combinations.

## Testing the proposed mass relation

Define $X,Y,Z$ as $\mathrm d M_{ij}^2/\mathrm d t$ at $t=0^+$ for $\pi^+, K^+, K^0$. The word *charged* refers to off-diagonal flavour, including the electrically neutral kaon. The leading chiral action gives
$$
 X=u+d,\qquad Y=u+s,\qquad Z=d+s .
$$
Equivalently the nonsinglet pole identity $f_{ij}M_{ij}^2=(m_i+m_j)g_{ij}$ for axial and pseudoscalar residues has $g_{ij}/f_{ij}\to B_0$. Consequently
$$
 G=\begin{pmatrix}X&(Y-Z)/2\\ (Y-Z)/2&(2Y+2Z-X)/4\end{pmatrix},
 \qquad 4\operatorname{tr} G=3X+2Y+2Z,
$$
$$
 4\det G=4(ud+us+ds)=2(XY+XZ+YZ)-X^2-Y^2-Z^2\equiv D_c.
$$
The equation in question is $(\operatorname{tr} G)^2=16\det G$. The ordinary source eigenvalues must then have ratio $7+4\sqrt3$. Nothing in the Ward argument fixes this ratio. For example $u=d=s$ gives eigenvalue ratio $4/3$ in the same sources.

### A dimensionless residual

With $R=(Y+Z)/X-1$ and $\delta=(Z-Y)/X$, divide the difference of the two sides by $X^2$ to obtain
$$
 \mathcal E=\frac{(3X+2Y+2Z)^2-64D_c}{X^2}
   =(2R-27)^2+64\delta^2-768 .
$$
For $r=0.473$, $\delta=527/1473$. The only positive solution is
$$
 R_N=\frac{27}{2}+4\sqrt{12-\delta^2}=27.28230651\ldots .
$$
The other sign gives a negative strange mass at this $r$. The charged alternative gives a negative residual of about $0.212\%$ of the right-hand side.

| Fixed $u/d$ | $R$ | $Y/X$ | $Z/X$ | $\mathcal E$ |
|---|---:|---:|---:|---:|
| Source condition | $27.2823065$ | $13.9622666$ | $14.3200399$ | $0$ |
| Charged alternative | $27.2142$ | $13.9282134$ | $14.2859866$ | $-7.490765$ |

Both rows are theoretical targets. A test requires a mass ray fixed independently of the proposed condition and a correlated fit of the three slopes. Quark masses in QCD are parameters. One can choose rays on either side of the zero.

### Applying the same spectral rule to physical poles

For $H$, the trace is $2(X+Y+Z)/3$ and the determinant is $D_c/3$. Applying $(\operatorname{tr} H)^2=16\det H$ gives $(X+Y+Z)^2=12 D_c$, with positive solution $R=10+\sqrt{108-12\delta^2}=20.31814$ here. The difference measures the effect of replacing the external source metric by the canonical one.

For the leading mass formulae see [Leutwyler, Eqs. (4)--(5)](https://arxiv.org/pdf/2306.12227#page=3). His $S$ denotes the quantity called $R$ here.

## The first finite-mass correction

Let $q=q_{ij}=u_i+u_j$ be one of $X,Y,Z$, where $(u_1,u_2,u_3)=(u,d,s)$. Put $T=\operatorname{tr} D$ and use the renormalized three-flavour couplings $L_i^r(\mu)$. The diagonal neutral generators $B_\pm$ in the leading mass basis have entries $b_{\pm i}$ and $\operatorname{tr} B_\alpha B_\beta=2\delta_{\alpha\beta}$. Let $\ell(n)=n\log(t n/\mu^2)$. The charged squared poles through order $p^4$ are
$$
 \frac{M_{ij}^2(t)}{tq}
 =1+\frac{t}{F_0^2}\left[
 16T(2L_6^r-L_4^r)+8q(2L_8^r-L_5^r)
 -\frac{\sum_{\alpha=\pm} b_{\alpha i}b_{\alpha j}\ell(n_\alpha)}{32\pi^2}
 \right]+O(t^2\log^2 t).
$$
Here and below remainder logs use a fixed reference scale. The formula keeps all orders in the leading isospin angle. In the isospin limit the pion log weights are $1,-1/3$ and the kaon weights are $0,2/3$.

### Deriving the tadpole weights

Use $U=\exp(i\phi/F_0)$ and $\operatorname{tr} A^2=2$ for a real external charged generator. Expanding the leading kinetic and mass terms gives the two quartic vertices $\operatorname{tr}([\phi,\partial_\mu\phi][\phi,\partial^\mu\phi])/(48F_0^2)$ and $t\operatorname{tr}(D\phi^4)/(24F_0^2)$ in Minkowski signature. With $I(w)=w\log(w/\mu^2)/(16\pi^2)$, one real internal mode $B$ of squared mass $tn$ shifts the pole by
$$
 -\frac{t I(tn)}{12F_0^2}
 \left[\,\operatorname{tr}\left(D\sum_{\rm six} A A B B\right)+
 \tfrac12(q+n)\operatorname{tr}([A,B]^2)\right].
$$
The sum runs over the six placements. The derivative contractions on each line give $q+n$ on shell. With a charged $B$ sharing one index, the two terms in brackets are $q+n$ and $-(q+n)$. For the external pair itself the two real modes give opposite brackets $6q,-6q$.

For a diagonal $B$ put $h=B_{ii}$ and $k=B_{jj}$. Its projected eigenvalue equation implies $2(u_i h-u_j k)=n(h-k)$. The six placements give $u_i(3h^2+2hk+k^2)+u_j(3k^2+2hk+h^2)$. Subtracting $(q+n)(h-k)^2$ leaves $6qhk$. This gives the log above. The $L_6,L_8$ potentials supply the local mass terms and the $L_4,L_5$ kinetic terms subtract their on-shell parts. The $L_7$ term vanishes because $\operatorname{tr}(DA)=0$.

### Only one coefficient changes the ratios

For $i\ne j$, projection onto the traceless plane gives $\sum b_{\alpha i} b_{\alpha j}=-2/3$ and $\sum n_\alpha b_{\alpha i}b_{\alpha j}=4T/9-4q/3$. Indeed the corresponding matrices are $2P$ and $4PDP$ with $P=I-\mathbf1\mathbf1^{\mathsf T}/3$. Interpolate $\ell$ on the two eigenvalues by a straight line. The bracket in the pole formula is $\mathcal A(t)+q\mathcal B(t)$, with $\mathcal A$ common to all channels and
$$
 \boxed{\displaystyle
 \mathcal B(t)=8(2L_8^r-L_5^r)+\frac{1}{24\pi^2}
 \frac{\ell(n_+)-\ell(n_-)}{n_+-n_-}.}
$$
Use the derivative at coincident eigenvalues. The running of $2L_8^r-L_5^r$ cancels the scale derivative of the logarithm.

### A nondegenerate check

On the $1:4:9$ ray one has $n_-=14/3$, $n_+=14$ and neutral generators $(5,-4,-1)/\sqrt{21}$ and $(1,2,-3)/\sqrt7$. The log coefficients $-q b_{\alpha i}b_{\alpha j} n_\alpha/2$ in units of $t^2/(16\pi^2F_0^2)$ are $(100/9,-10)$ for $ud$, $(50/9,30)$ for $us$, and $(-52/9,78)$ for $ds$. These agree with the independent [square-root parametrization](https://github.com/arivero/piongap/blob/187f483bf446d00005f8df71a064ec71d02ecfd0/models/su3_nf3_4d_chiral/positive-volumes.md) for all three channels.

The expansion uses [Gasser and Leutwyler (1985)](https://doi.org/10.1016/0550-3213(85)90492-4), Secs. 5, 8--10, and the on-shell contractions of the [PionGap boundary calculation](https://github.com/arivero/piongap/blob/187f483bf446d00005f8df71a064ec71d02ecfd0/models/su3_nf3_4d_chiral/dashen_boundary.md). The positive-ray reduction here requires no tuning to a boundary.

## How to remove the one-loop shift

For measurements at nonzero $t$ let $x,y,z$ denote $M_{ud}^2/t,M_{us}^2/t,M_{ds}^2/t$. Form $R_t=(y+z)/x-1$ and $\delta_t=(z-y)/x$ exactly as for the limiting slopes. With $\kappa=t X \mathcal B(t)/F_0^2$, the common term $\mathcal A$ drops out,
$$
 R_t=R+\tfrac{\kappa}{2}(R^2+\delta^2-1),\qquad
 \delta_t=\delta+\kappa R\delta
 \quad\text{through one loop}.
$$
Thus the direct finite-mass version of the proposed test has the correction
$$
 \boxed{\displaystyle
 \mathcal E_t=\mathcal E+\kappa\big[(4R-54)(R^2+\delta^2-1)+128R\delta^2\big]
 +O(t^2\log^2t).}
$$
The coefficient multiplying $\kappa$ is about $4.1433\,10^4$ at the neutral solution. The raw polynomial of squared masses equals $M_{ud}^4\mathcal E_t$. At $\mathcal E=0$ its leading possible term is of order $p^6$, from the order-$p^4$ pole shifts.

If using actual $\mathrm d M_{ij}^2/\mathrm d t$ at nonzero $t$, differentiate the pole formula. Everywhere in $\kappa$ the factor $\mathcal B$ becomes $2\mathcal B+1/(24\pi^2)$. These finite derivatives and the secants $M_{ij}^2/t$ have the same chiral limit.

### One scale with a mass derivative

If both measurements are available on one ray, denote the square bracket in the boxed residual by $J(R,\delta)$. The combination
$$
 2\mathcal E_{\rm sec}-\mathcal E_{\rm tan}
   +\frac{M_{ud}^2}{24\pi^2 F_\pi^2}J(R_t,\delta_t)
   =\mathcal E+O(t^2\log^2t)
$$
requires neither an external $\delta$ nor a fitted $L_i^r$. Use $F_\pi$ in the $F_0$ convention. The replacement $tX/F_0^2\to M_{ud}^2/F_\pi^2$ changes only the remainder. For the tangent test the common factor $t$ cancels, so use $\sum_i m_i\partial M_{jk}^2/\partial m_i$ including the sea response.
### One scale and an independent light-quark ratio

At $z\ne y$ the following combination is protected,
$$
 \widetilde Q_{\rm mes}^{\,2}
 =\frac{yz-x(y+z)/2}{x(z-y)}
 =\frac{1/x-(1/y+1/z)/2}{1/y-1/z}.
$$
Indeed every inverse secant is its inverse slope times $1-t\mathcal A/F_0^2$, plus the same offset $-t\mathcal B/F_0^2$. Both cancel. This is Leutwyler's order-four low-energy theorem including second-order isospin breaking. It also works for the three tangent slopes at a common $t$.
$$
 \widetilde Q_{\rm mes}^{\,2}
 =\frac{s^2-(u^2+d^2)/2}{d^2-u^2}+O(t^2\log^2 t)
 =\frac{R^2-1-\delta^2}{4\delta}+O(t^2\log^2t).
$$

With an independent $\delta$, insert $R_*=\sqrt{1+\delta^2+4\delta\widetilde Q_{\rm mes}^{\,2}}$ in $\mathcal E(R_*,\delta)$. The entire one-loop shift cancels. Using $\delta_t$ instead would reintroduce the unknown coupling. This test still uses the three charged channels.

### Three scales without external mass ratios

For $f(t)=\mathcal E_t$, fixed-ray power counting gives $f(t)=\mathcal E+t(c_0+c_1\log(t/\mu^2))+O(t^2\log^2t)$. Hence $f(t)-4f(t/2)+4f(t/4)$ estimates $\mathcal E$ with the two order-four effects removed. The same projection works for each slope estimator separately. Neither projection bounds higher orders at a single mass. Use smaller $t$, correlated uncertainties and a remainder estimate.

[Leutwyler, Sec. 8, Eqs. (22)--(24)](https://arxiv.org/pdf/2306.12227#page=10) gives the protected mass ratio. The inverse-slope proof explains the same cancellation for derivatives. Compare the [three-scale construction for volume differences](https://github.com/arivero/piongap/blob/187f483bf446d00005f8df71a064ec71d02ecfd0/models/su3_nf3_4d_chiral/positive-volumes.md).

## Finite neutral response and the light pole

At nonzero mass one must specify whether the observable is an integrated density product or a moment of pole residues. Their first local corrections differ. Write $G_2=C^{\mathsf T} D^2 C$ and $\boldsymbol v=C^{\mathsf T}(u,d,s)^{\mathsf T}$. For the full Ward response, the analytic correction to $tF_0^2G$ is
$$
 (\Delta\chi)_{\rm local}
 = t^2\left[32 L_6^r T G+8(2L_8^r+H_2^r)G_2\right].
$$
This follows by differentiating the constant-source chiral vacuum Lagrangian. At $U=I$ its order-four part is $t^2[16L_6^r T^2+(8L_8^r+4H_2^r)\operatorname{tr} D^2]$. The $H_2^r$ contact term depends on subtraction. For each of the eight normalized real generators $A_\beta$ in the mass basis put $n_\beta=\operatorname{tr}(DA_\beta^2)$. The loop correction follows from the same vacuum derivative,
$$
 (\Delta\chi)_{\rm loop}
 =-\frac{t}{2}\sum_{\beta=1}^8 I(tn_\beta)
 C^{\mathsf T}\operatorname{diag}\big(u_i(A_\beta^2)_{ii}\big) C .
$$
In this formula $\operatorname{diag}$ builds a diagonal matrix from the three indexed entries. The derivative of a nondegenerate eigenvalue is $(A_\beta^2)_{ii}$ and equal-mass terms are summed before taking a degenerate limit.

### Removing the contact terms

For the pole moment $W=F\operatorname{diag}(M_-^2,M_+^2)F^\dagger$, the order-four analytic part is
$$
 (\Delta W)_{\rm local}
 =32t^2\left[L_6^r T G+L_8^r G_2+L_7\boldsymbol v\boldsymbol v^{\mathsf T}\right].
$$
The kinetic factors from $L_4^r,L_5^r$ cancel between the masses and the two currents. Alternatively, twice differentiating the local Lagrangian in pseudoscalar sources gives $\chi-W=t^2[8(H_2^r-2L_8^r)G_2-32L_7\boldsymbol v\boldsymbol v^{\mathsf T}]$ at this order. The one-loop density diagrams have only a pole with tadpole corrections here. The first three-Goldstone cut enters at the next order. The nonanalytic terms therefore coincide in the two moments at order four. A common rescaling drops out of a shape test, while the other entries need independent input.

### An observable with just one stable pole

With $u<d<s$, fix the sign by $A_3=a$, $A_8=2p/\sqrt3$. Take the ratio of the mixed and diagonal axial correlator residues at the light pole. In the chiral limit on the ray,
$$
 \lim_{t\to0}\frac{\operatorname{Res}_{\pi^0}\Pi^{83}_{AA}}
                        {\operatorname{Res}_{\pi^0}\Pi^{33}_{AA}}
 =\lim_{t\to0}\frac{F_{8\pi^0}}{F_{3\pi^0}}
 =\tan\epsilon
 =\frac{\sqrt3\delta}{R-1+\sqrt{(R-1)^2+3\delta^2}} .
$$
The neutral and charged targets are $0.01178731$ and $0.01181793$. A nominal three-standard-deviation separation at fixed $r$ needs an absolute uncertainty below $1.02\,10^{-5}$. Include the disconnected contractions. At finite mass the residues receive direct corrections as well as a rotation of the states.

[Gasser and Leutwyler (1985)](https://doi.org/10.1016/0550-3213(85)90492-4), Eqs. (9.1)--(9.2), gives the condensates. For the contact ambiguity and the neutral decay constants see [Amorós, Bijnens and Talavera, Eq. (38) and Secs. 2--3](https://arxiv.org/pdf/hep-ph/0101127#page=16).

## An independent test at finite mass

For separated Euclidean insertions use renormalized bilinears with flavour orientation $\bar q_i\Gamma q_j$ and $P^{ij}=\bar q_i\gamma_5 q_j$ in Euclidean conventions. Choose points with nonzero denominators. In the continuum,
$$
 V_{ij}^{\rm W}=
 \frac{\langle\partial_\mu V_\mu^{ij}(x)S^{ji}(0)\rangle}
      {\langle S^{ij}(x)S^{ji}(0)\rangle}=m_i-m_j,\qquad
 A_{ij}^{\rm W}=
 \frac{\langle\partial_\mu A_\mu^{ij}(x)P^{ji}(0)\rangle}
      {\langle P^{ij}(x)P^{ji}(0)\rangle}=m_i+m_j.
$$
Use the flavour-changing vector and scalar correlators in the two strange channels. Only the light channel needs an axial insertion.
$$
 \boxed{\displaystyle \mathcal R_{\rm W}=1+\frac{V_{su}^{\rm W}+V_{sd}^{\rm W}}{A_{ud}^{\rm W}}
             =\frac{2m_s}{m_u+m_d}.}
$$
This test uses no pole fits and has no chiral truncation error. It needs relative renormalization of the vector/scalar and axial/pseudoscalar ratios. A vector-only test with independent $r$ is $(V_{su}^{\rm W}+V_{sd}^{\rm W})/(2V_{du}^{\rm W})=(R-1)/(2\delta)$, at the cost of a small denominator.

| Fixed $r=0.473$ | Neutral | Charged | Separation |
|---|---:|---:|---:|
| $\mathcal R_{\rm W}$ | $27.28231$ | $27.21420$ | $0.06811$ |
| Vector-only ratio | $36.73040$ | $36.63521$ | $0.09518$ |
| $Q$ from isospin breaking | $22.79057$ | $22.73360$ | $0.05697$ |

For equal errors and equal prior weights the closer prediction switches at $\mathcal R_{\rm W}=27.24825$. A separation of three standard deviations between fixed means requires $\sigma_{\rm total}<0.02270$ in $R$ (about $0.083\%$). This criterion concerns the distance between the means. It does not guarantee a three-standard-deviation decision on every draw.

Fix the physical point independently of either proposed equality. If the masses are set to one candidate at input, the Ward ratios simply recover that input. Use a common prescription for switching off QED, include tuning and continuum errors, and propagate the joint covariance with $r$ if it is estimated. A well-determined value far from both predictions can exclude both.

### What existing results distinguish

The dispersive $\eta\to3\pi$ determination of $Q^2=(s^2-[(u+d)/2]^2)/(d^2-u^2)=(R^2-1)/(4\delta)$ yields [$Q=22.1(7)$](https://arxiv.org/pdf/1807.11937#page=44). The two targets differ by only $0.081$ of this uncertainty. Even $r$ alone matters because $\partial Q/\partial r=Q/(1-r^2)$ at fixed $R$. The [PDG 2026 value $r=0.473(17)$](https://pdg.lbl.gov/2026/reviews/rpp2026-rev-quark-masses.pdf#page=7) gives about $0.50$ uncertainty in $Q$ at fixed $R$.

The four-flavour [FLAG 2024 average $27.227(81)$](https://arxiv.org/pdf/2411.04268#page=43) does not resolve the split. The [December 2026 ETMC preprint, Eq. (108)](https://arxiv.org/html/2612.28805v1#S6) finds $27.384(33)$ in FLAG/Edinburgh isospin-symmetric QCD. If identified directly with the desired $R$, its central value is $3.1$ and $5.1$ quoted errors above the two predictions, respectively. It uses tuned bare masses and $m_u=m_d$. A matched conversion and its uncertainty are needed for a conclusion on the nondegenerate ray. Applying the hypothesis directly at $r=1$ would give $27/2+8\sqrt3=27.35641$, a different test.

For the separated-point identities see [Bećirević, Lubicz and Tarantino, Eqs. (4) and (6)](https://arxiv.org/pdf/hep-lat/0208003#page=3), and [Heitger, Joswig and Vladikas, Appendix C](https://doi.org/10.1140/epjc/s10052-020-8266-2). The numbers in the table are predictions. No new ensemble was measured.

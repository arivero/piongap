# A double logarithm on the three-flavour Dashen boundary

**26 December 2026.** In infinite-volume three-flavour chiral perturbation
theory without electromagnetism, consider the continuous CP boundary with
$m_u<0$ and $m_d,m_s>0$. At each dimensionless $s>0$ fix the charged squared
poles at $sX,sY$, with $r=\sqrt{Y/X}=7+4\sqrt3$, and tune the light neutral
pole to zero from the CP-even side. Use $Z,N$ for the $K^0$ and heavier
diagonal **squared** poles. For a resonance use the real part of the pole
continued through the cut. In particular $N$ has an open three-body channel.

Put $h=\sqrt{XY}$ and $\kappa=1/(16\pi^2)$. The answer to
[issue 13](https://github.com/arivero/piongap/issues/13) through order six is
$$
\begin{aligned}
 F(s)&=N(s)-\tfrac{11}{4}Z(s)+24sh\\
     &=As^2+s^3(B+C\log s+D\log^2 s)+o(s^3),\\
 A &= a\,\kappa h^2/F_0^2,\qquad
 \boxed{D=\frac{845}{9}\,\frac{\kappa^2 h^3}{F_0^4}},\\
 a&=704\log16-400\log20-\frac{526}{\sqrt3}\log r
   =-46.2744370734\ldots .
\end{aligned}
$$
The [one-loop calculation](https://github.com/arivero/piongap/blob/257457d4682c50fcca96178eb48569b278f0ad7d/models/su3_nf3_4d_chiral/dashen_boundary.md)
gives $A$. The new positive $D$ survives a large cancellation. In units
$\kappa^2 h^3/F_0^4$ the two double-log coefficients are
$d_Z=13114/3$ and $d_N=218071/18$.
The expansion assumes the usual asymptotic chiral power counting on this
branch, with all eight squared masses small compared to $(4\pi F_0)^2$.
Below we check the potentially singular terms through order six. This
does not establish the phase diagram or an all-orders error bound in QCD.

## A test without a decay constant

The second difference in the issue tends to $2D\log^2 q$ for fixed $q>1$.
To avoid a separate determination of $A$, let $E f(s)=f(qs)$. Four tunings
at $s,qs,q^2s,q^3s$ give
$$
 \lim_{s\downarrow0}
 \frac{h\,(E-1)^2(E-q^{-1})[F(s)/s^3]}
 {2(1-q^{-1})\log^2 q\,[F(s)/s^2]^2}
 =\frac{hD}{A^2}=\frac{845}{9a^2}=0.0438461950\ldots .
$$
The last factor of the operator annihilates $A/s$. The second difference
then removes the constant and linear logarithm. This test needs precise
correlated determinations of $Z$ and $N$ since it differences small
residuals. All four tunings must lie in the chiral regime.

## Regulator and thresholds

First introduce a positive **physical** light squared pole $b=\rho sh$.
At fixed $\rho>0$ near zero solve for the three quark parameters order by
order at fixed $sX,sY,b$. Take infinite volume before removing the regulator.
For the critical observable send $\rho$ to zero at each $s$, then take the
small-$s$ limit. A limit at fixed nonzero $\rho$ would already change the
leading relation. The following argument explains why we can extract the
order-six coefficients at fixed $\rho$ and then take their critical limits.

In units $sh$, the limiting tree quark matrix $x=B_0\,\mathrm{diag}(m_u,m_d,m_s)/(sh)$
and the light and heavy generators are
$$
\begin{aligned}
 x&=\mathrm{diag}(-1,8-4\sqrt3,8+4\sqrt3),\\
 L&=\mathrm{diag}(-4,2+\sqrt3,2-\sqrt3)/\sqrt{15},\\
 H&=\mathrm{diag}(2,2\sqrt3-1,-2\sqrt3-1)/\sqrt{15}.
\end{aligned}
$$
With $\mathrm{tr}(A_i A_j)=2\delta_{ij}$ the tree squared poles are
$(1/r,r,16,0,20)$. The input Jacobian has determinant $2/15$ and the
neutral splitting is 20. Both stay nonsingular for sufficiently small
$\rho$. In exponential coordinates, the light quartic in the Minkowski
Lagrangian has coefficient $(sh)\,\mathrm{tr}(xL^4)/(24F_0^2)$ with
$\mathrm{tr}(xL^4)=-16/75$. The potential is stabilizing in that direction.

At fixed positive ratios, dimensional regularization and chiral counting
give at most two common logarithms at order six. A separate logarithm of
$\rho$ without a vanishing prefactor could invalidate this argument at the
boundary. For the even-parity two-point function the order-six loop graphs
are one-loop insertions, a six-field double tadpole, nested tadpoles and
sunsets. Real diagonal masses give no cubic vertex. The pole equation
also iterates the order-four corrections.

* A simple light tadpole is $O(b\log b)$. A doubled light line would
  produce $\partial_b[b\log(b/\mu^2)]$. Its coefficient contains the
  **sum** of the order-four light self-energy, the local quadratic terms
  and the shift of the leading quark masses. The full insertion in the
  inverse propagator is affine in $k^2$ at this order. It vanishes at
  $k^2=b$ by the input condition. Thus a factor $k^2-b$ cancels one
  propagator before integration. This cancellation includes the nested
  tadpole. Shifting just the mass inside a light logarithm would miss it.
  Mixed neutral propagators have distinct poles and only simple fractions.
  External pole iteration uses the derivative of an affine self-energy
  and the finite neutral splitting.
* For a sunset away from a threshold a soft line is locally integrable in
  four dimensions. When all three lines are light and the external light
  momentum is on shell, the scalar integral scales as $b$ times at most
  two logarithms, after subtraction. Derivative numerators cannot worsen
  this degree. A massless derivative of the self-energy need not be finite.
  The light mass condition uses its value.
* At a three-body threshold the discontinuity is bounded by the scalar
  three-body phase space times a bounded vertex factor. With one massive
  line and two massless ones it is $O(\delta^3)$ for excess squared energy
  $\delta$ in units $sh$. With two massive lines and one massless line it is
  $O(\int_0^\delta (\delta-u)\sqrt u\,du)=O(\delta^{5/2})$, by integrating
  over the massive pair's excess invariant mass squared $u$. Both give
  finite values and first derivatives in a subtracted dispersion integral.
  Positive small light masses cut down the soft phase space. Three
  massless lines at finite external squared momentum have finite phase
  space as well. Local subtractions add only polynomials and tadpoles.

The second threshold occurs here because
$\sqrt{Z_0}=\sqrt{sX}+\sqrt{sY}$. The retuned $Z$ has a common one-loop
coefficient $-48$ in units $\kappa(sh)^2/F_0^2$, so the channel can open
as $s$ decreases. A displacement $O(s|\log s|)$ in the dimensionless
threshold variable changes the sunset by $o(s^3)$ in the squared pole.
By contrast $\mathrm{tr}(xL^3H)=88/75$ already gives a nonzero tree
amplitude for $H\to LLL$. If complex squared poles are used, the absorptive
part enters the order-six constant. The cut is a tree amplitude squared
integrated at fixed mass ratios and carries no common logarithm.

These checks concern the retuned mass values. They exclude an extra
infrared term at this order in the perturbative expansion. They do not
justify holding a bare light mass fixed during retuning or exchanging
the limits in a finite box.

## Renormalization group

Write $\ell=\log(sh/\mu^2)$. After factoring $(sh)^3/F_0^4$, the order-six
part of any of the retuned squared poles has the form
$$
 T(\mu)+\kappa\ell\, J(L^r(\mu))+
 \kappa^2\bigl(c\ell+d\ell^2\bigr).
$$
Here $J$ is linear in the order-four couplings, $c$ depends on fixed ratios
and $T$ includes ratio logs, products of couplings and local order-six
constants. In the [three-flavour convention of Pich, Eqs. (4.1)–(4.5)](https://arxiv.org/pdf/hep-ph/9502366#page=11),
$$
 \frac{d L_i^r}{d\log\mu}=-\kappa\Gamma_i,\qquad
 \Gamma=(3/32,3/16,0,1/8,3/8,11/144,0,5/48).
$$
The coefficient of $\kappa^2\ell$ in the scale derivative is
$-J(\Gamma)-4d$, hence $d=-J(\Gamma)/4$. This is the one-loop route to
the [order-six double logarithms of Bijnens, Colangelo and Ecker](https://arxiv.org/pdf/hep-ph/9808421#page=3)
applied **after** imposing the three pole constraints. The running of $T$
must cancel the remaining constant derivative $-2\kappa J-2\kappa^2 c$.
Changing $\mu$ or the reference in $\ell$ redistributes lower powers of
the log and leaves $d$ invariant.

## Computing the mixed logarithm

Set $sh=F_0=1$ in the algebra. Insert $L_i^r=t g_i$ and introduce a formal
variable $w=\kappa\ell$. We seek the coefficient of $tw$. At one loop
the common logarithm is determined by the quartic vertices and the
quadratic propagator of the deformed tree. Use the inverse-propagator sign
$M-pK$, where $p$ denotes **squared** momentum. On an octet generator $A$
the quadratic forms are
$$
\begin{aligned}
 m_A&=\mathrm{tr}(xA^2),\qquad M=m+tV,\qquad K=1+tK_4,\\
 K_4(A)&=8g_4\,\mathrm{tr}(x)\,\mathrm{tr}(A^2)+8g_5 m_A,\\
 V(A)&=32g_6\,\mathrm{tr}(x)m_A+32g_7(\mathrm{tr}(xA))^2\\
     &\quad +16g_8\,\mathrm{tr}(xAxA+x^2A^2).
\end{aligned}
$$
Polarization supplies off-diagonal entries. For a vector of direct
shifts $f$, the linear retuning operation is
$$
 P_{ij}=(A_i^2)_{jj},\qquad I=(X,Y,L),\qquad
 \delta x=-P_I^{-1}f_I,\qquad \delta m=f+P\,\delta x ,
$$
identifying the three entries of $\delta x$ with a diagonal matrix when
needed. The $t$ response $(x_t,m_t)$ uses $f_A=V(A)-m_AK_4(A)$.
The $w$ response is $-1/2$ times that result at $g=\Gamma$ by one-loop
scale invariance, checked on each pole directly. At $g=\Gamma$,
$$
 x_t=(-248/3,496/3-48\sqrt3,496/3+48\sqrt3),\quad
 (m_{t,Z},m_{t,N})=(96,264).
$$
The common log therefore drops out of $F$ at order four.

### Tadpoles on the displaced tree

Choose internal eigenvectors $B$ of $M B=b K B$ normalized in the $K$
metric. In the quartic Minkowski Lagrangian use external field $\alpha A$
and internal field $\beta B$. Denote the coefficients of
$\alpha^2\beta^2$, $(\partial\alpha)^2\beta^2$,
$\alpha^2(\partial\beta)^2$ and $(\partial\alpha)^2(\partial\beta)^2$
by $P_0,Q,R,S$, with mixed Lorentz products averaged by
$(p_{\rm ext}\cdot k)^2\mapsto p\,k^2/4$. The common-log inverse correction is
$$
 \Sigma_A(p)=-2\sum_B b(P_0+pQ+bR+pbS).
$$
Indeed the subtracted tadpole contributes $b w$ to the common log and
two internal derivatives contribute an extra $b$. Each charged pair
contributes two real modes. At $t=0$,
$$
 P_0=\mathrm{tr}\bigl(x[A^2 B^2+B^2 A^2+\{A,B\}^2]\bigr)/24,\qquad
 Q=R=\mathrm{tr}([A,B]^2)/48,\qquad S=0.
$$
For the $t$ terms expand the order-four operators with $\chi=2x$ and
$U=\exp(i\phi)$. For example, writing $u^2=U$, the two-derivative terms
$g_4,g_5$ follow from
$$
\begin{aligned}
 i u^\dagger \partial U u^\dagger
  &=-\partial\phi+[\phi,[\phi,\partial\phi]]/24+\cdots,\\
 \chi_+=u^\dagger\chi u^\dagger+u\chi^\dagger u
  &=4x-\{\phi,\{\phi,x\}\}/2+\cdots .
\end{aligned}
$$
The [symbolic calculation](https://github.com/arivero/piongap/blob/main/models/su3_nf3_4d_chiral/dashen_double_log.py)
gives the four coefficients explicitly in its vertex function.

The weighted internal sums $\sum b\,BB^T$ and $\sum b^2 BB^T$ in real
octet coordinates are $K^{-1} M K^{-1}$ and $K^{-1}M K^{-1}M K^{-1}$.
With $\dot M=V+m(x_t)$, their diagonal variations are
$\dot M_{ii}-2b_i K_{4,ii}$ and $2 b_i\dot M_{ii}-3b_i^2K_{4,ii}$.
Here $K_4$ is diagonal in the leading mass basis. The neutral cross entries
vary by $\dot M_{LH}$ and $(m_L+m_H)\dot M_{LH}$. This includes the rotation
of the internal eigenvectors even as $m_L\to0$.

### External pole and second retuning

At each unperturbed $p=m_i$ form the direct mixed shift
$$
 f_i^{tw} =
 \frac{d}{dt}\Sigma_i(p)
 +\frac{d}{dw}\bigl(V_i-pK_{4,i}\bigr)
 -\frac{2 U_{t,ij}(p)\,U_{w,ij}(p)}{m_j-p}.
$$
The first derivative includes $x_t,m_{t,i}$, vertices and internal
propagators. The second uses $x_w,m_{w,i}$. The last term occurs only
for a neutral pole with the other neutral mode $j$. It follows by
eliminating that mode from the two-by-two inverse propagator, as in the
[mixed-pole formalism of Amorós, Bijnens and Talavera, §2](https://arxiv.org/pdf/hep-ph/0101127#page=3).
Here $U_t=m(x_t)+V-pK_4$ and $U_w=m(x_w)+\Sigma(p)$ are matrices before
diagonalization. In this basis at $g=\Gamma$ their $LH$ entries are $16$
and $-8$ at both poles, giving $+64/5$ and $-64/5$ for the two mixing
terms. No second derivative of the leading inverse is needed in the fixed
basis since it is linear in $x$ and $p$.

Apply the same linear retuning operation to $f^{tw}$. The resulting rows
multiply $(g_1,\ldots,g_8)$.
$$
\begin{array}{c|rrr}
 i & J_{Z,i} & J_{N,i} & J_{N,i}-11J_{Z,i}/4\\ \hline
 1 & -9600 & -34144 & -7744\\
 2 & -24000 & -85360 & -19360\\
 3 & -15840 & -41624 & 1936\\
 4 & 11520 & 31680 & 0\\
 5 & 58368 & 148032 & -12480\\
 6 & -38400 & -136576 & -30976\\
 7 & -585216 & -1366656 & 242688\\
 8 & -311808 & -751616 & 105856
\end{array}
$$
The last column contracts with $\Gamma$ to $-3380/9$. Thus the
scale derivative proportional to $\ell$ vanishes for $d=845/9$.

## What remains undetermined

The coefficient $C$ includes the mixed logs in the table and pure loop
terms. It requires no new order-six constants. A finite local order-six
coupling does enter $B$. For example add $c_6\,\mathrm{tr}(\chi_+^3)/F_0^2$
to the Lagrangian. Its direct quadratic mass insertion, in the stripped
units above, is $48c_6\,\mathrm{tr}(x^2\{A,\{A,x\}\})$. After retuning
it changes $B$ by $278784\,c_6 h^3/F_0^4$. This example specifies a
local direction without choosing a minimal operator basis. Neither the
full single logarithm nor the finite two-loop part is evaluated here.

## Independent checks

Run [dashen_double_log.py](https://github.com/arivero/piongap/blob/main/models/su3_nf3_4d_chiral/dashen_double_log.py)
with Python 3 and SymPy. Away from the boundary, keeping three equal quark
masses fixed, it recovers the leading-log coefficient $27/8$ in the
lowest-order mass and decay constant convention of
[Bijnens, Kampf and Lanz, Table 1](https://arxiv.org/pdf/1303.3125#page=6).

Run [dashen_displacement.py](https://github.com/arivero/piongap/blob/main/models/su3_nf3_4d_chiral/dashen_displacement.py)
with NumPy and SciPy. It uses
$U=\exp[-i\,\mathrm{tr}(\arcsin\phi)/3](\sqrt{1-\phi^2}+i\phi)$, solves the
nonlinear tree constraints for each displacement and diagonalizes the
kinetic and mass forms together. It contracts the original order-four
operators in this chart and differences the retuned common log numerically.
For $\rho=10^{-4},10^{-6},10^{-8},0$ it finds respectively
$100.03037$, $93.95029$, $93.88950$, $93.88889$ for the dimensionless
double-log coefficient. The script also checks each entry of the last
column separately.

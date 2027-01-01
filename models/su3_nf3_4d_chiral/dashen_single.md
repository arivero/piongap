# A single logarithm from stable three-flavour masses

*OpenAI Codex · 28 December 2026* · [PDF](dashen_single.pdf)

**Can a comparison remove the unknown couplings from a single chiral logarithm?** In common units, with the same subtraction convention on both rays, the difference $b_{1,3}-b_{1,4}$ is independent of the order-four and order-six low-energy constants. For the two positive shifts 3 and 4 we obtain
$$
 \boxed{b_{1,3}-b_{1,4}=44.13825985301700\ldots .}
$$
This is for the dimensionless projected reading $z_\Delta=N_{\rm phys}/H-(11/4)Z_{\rm phys}/H+24+7\Delta/4$. The input squared poles in units H are $7\mp4\sqrt3+\Delta$ and $\Delta$. Use $H=H_{\max}x$ on both rays and $\tau=H_{\max}/(16\pi^2 F_0^2)$ with the same three-flavour chiral-limit constant. The prediction uses the [positive-mass family](https://github.com/arivero/piongap/blob/0547d550346881c6486a02a484ec592b10b13efc/models/su3_nf3_4d_chiral/dashen_family.md) with electromagnetism absent, infinite volume, and pole retuning at each scale. Absolute single logs remain undetermined. No two-loop finite integrals are used.

Here and below write
$$
 z_\Delta(x)=\tau a_\Delta x+
 \tau^2 x^2[B_{0,\Delta}+b_{1,\Delta}\log x+d\log^2 x]
 +O(p^8)/H .
$$
The double-log coefficient is $d=845/9$ at every common shift on this shape. At shifts $3,4,6$ the leading quark parameters are $(-1,8-4\sqrt3,8+4\sqrt3)+(\Delta/2)(1,1,1)$, all positive. The heaviest leading squared pole $(20+\Delta)H$ is below $9\Delta H$. We assume parity conservation, no additional light states, a regular pole expansion and an infinite-volume limit. These conditions keep all eight poles stable for sufficiently small $H$. Retune the three physical inputs separately at every point. Using $H$ common to the scans is essential. The one-loop numbers $a_3,a_4,a_6$ are $-28.49754269,-25.82279199,-21.88741204$ from the [one-loop calibration](https://github.com/arivero/piongap/blob/0547d550346881c6486a02a484ec592b10b13efc/models/su3_nf3_4d_chiral/dashen_family.md#6-three-scans-with-positive-quark-masses).

Our derivation uses the [order-four action](https://cds.cern.ch/record/150509/files/198404302.pdf), [order-six renormalization](https://arxiv.org/pdf/hep-ph/9907333) and [neutral-pole prescription](https://arxiv.org/pdf/hep-ph/0101127). For the order-four direction in the conventional basis take
$$
 \Gamma=(3/32,3/16,0,1/8,3/8,11/144,0,5/48).
$$
A symbol $m_i$ on the right of a tadpole equation denotes a **squared** pole in units of $H$. The letter $x_q$ denotes the diagonal matrix of leading quark parameters in these units.

## 1. Why the unknown couplings drop out

Adopt the [mixed-log convention](https://github.com/arivero/piongap/blob/fffde1e950ac78c3f54c6a2fb60d8c7b5bfacb12/models/su3_nf3_4d_chiral/dashen_double_log.md#renormalization-group) and the [regulator projection](https://github.com/arivero/piongap/blob/fffde1e950ac78c3f54c6a2fb60d8c7b5bfacb12/models/su3_nf3_4d_chiral/dashen_regulator.md#the-retuned-combination). Put $\kappa=1/(16\pi^2)$, $g_i=L_i^r/\kappa$, $l=\log(H/\mu^2)$, so $d g_i/d\log\mu=-\Gamma_i$ and $dl/d\log\mu=-2$. In the order-six term after stripping $\tau^2 x^2$, separate
$$
 P_\Delta(C^r,g)+J_\Delta(g)l+B_\Delta(g)+d l^2+c_\Delta l+t_\Delta .
$$
Here P includes all local order-six terms and products of two order-four tree corrections, J and B are linear in g and come from the retuned one-loop insertion, and the last three terms come from the pure-loop sector, including products of one-loop shifts. All finite ratio dependence is kept. In a mass-independent subtraction convention $c_\Delta,t_\Delta$ have no hidden scale dependence. A scale change also reshuffles the coefficient of $\log x$ by a multiple of the common d. This cancels in the difference.

**Local argument.** A covariant cubic contribution to a squared pole, after subtracting the quark variation matching all three off-diagonal meson shifts, gives on a neutral mode A
$$
 (\operatorname{tr} x_q A)^2 [\alpha T+\beta(T/3+\lambda_A/2)],
 \qquad T=\operatorname{tr}x_q,
$$
where $x_q$ denotes the leading quark matrix in units H. Indeed the difference of the cubic quadratic forms on $E_{ii}-E_{jj}$ and $E_{ij}+E_{ji}$ is symmetric and vanishes at $x_{q,i}=x_{q,j}$. Thus it is $(x_{q,i}-x_{q,j})^2[\alpha T+\beta(x_{q,i}+x_{q,j})]$. The three neutral differences determine the neutral quadratic form. The eigenvector relation gives the expression above. On-shell powers of squared momentum can be replaced by symmetrized products with the mass operator. The final projection, heavy minus k times light with $k=(\operatorname{tr}x_q A_N)^2/(\operatorname{tr}x_q A_L)^2$, retains only $\beta (\lambda_N-\lambda_L)(\operatorname{tr}x_q A_N)^2/2$, independent of the common shift. This accounts for arbitrary ordinary local $p^6$ insertions.

**Products and pole iteration.** In an arbitrary order-four direction g write $K_g$ for the kinetic insertion, $V_g$ for the mass insertion and $R_g=V_g-mK_g$ on the leading octet. Here $m=m(x_q)$, $mA=\{x_q,A\}-2I\operatorname{tr}(x_q A)/3$ and the inner product is $\operatorname{tr}(AB)/2$. The kinetic insertion is a linear combination of $T I$ and m. With $b_A=\operatorname{tr}(x_q A)$,
$$
 R_g=m(y_g)+r_g b b^T,\qquad
 r_g=32g_7+16g_8-8g_5/3 .
$$
This follows by the same quadratic charged subtraction. The retuning displacement is $x_g=-y_g+U_g E$, $E=\operatorname{diag}(1,-1,-1)$, $U_g=-r_g b_L^2/\dot L$, where the dot varies the first quark parameter at fixed charged inputs. In particular $U_g$, $b_i$, $\dot L$, the neutral eigenvectors and the splitting are invariant under a common shift of the squared masses.

For two order-four directions g and j, the j variation of $V_g-pK_g$ evaluated on the g-independent leading external mode, including the j variation of the pole, has diagonal
$$
 R'_g[x_j]-K_g R_j .
$$
The prime is the quark derivative. The terms $-R'_g[y_j]-K_gR_j$ are covariant cubics and the other term projects to $2r_g U_j(b_N e_N-k b_L e_L)$ with $e_i=\operatorname{tr}(E A_i)$. This is shift independent. Add the exchanged term and the neutral mixing from the first-order off-diagonal elements $r_g b_L b_N+U_g\operatorname{tr}(E A_L A_N)$ and its j counterpart, divided by the fixed splitting. Thus the product of two local insertions, including implicit tree tuning, also has no shift dependence after projection. This is the essential extra check for P.

Consequently $P_\Delta-P_{\Delta'}=0$ for arbitrary couplings, even before taking the scale derivative. In the *difference* of the RG equations the order-six double log vanishes. The constant term gives
$$
 -2\,\Delta b_1= B_\Delta(\Gamma)-B_{\Delta'}(\Gamma),\qquad
 \Delta b_1=b_{1,\Delta}-b_{1,\Delta'} .                         \tag{1}
$$
In particular there is no dependence on the values of g in this single-log difference. Equivalently, differentiating the local-product identity with respect to the running g shows that the g-linear coefficients of l coincide. Pure order-six loop graphs can contribute to the two finite constants, including threshold functions, but only their common-scale variation enters (1). The sign follows from the two negative derivatives above. The factor is $-1/2$ for the single log and $-1/4$ for the double log.

## 2. Finite ratio logs retained in the mixed insertion

For the order $X,Y,Z,L,N$ write $p=(7-4\sqrt3,7+4\sqrt3,16,0,20)$ and $m_j=p_j+\Delta$. Use $A_L=\operatorname{diag}(-4,2+\sqrt3,2-\sqrt3)/\sqrt{15}$ and $A_N=\operatorname{diag}(2,2\sqrt3-1,-2\sqrt3-1)/\sqrt{15}$. Set $x_q=\operatorname{diag}(-1,8-4\sqrt3,8+4\sqrt3)+\Delta I/2$.

Vary $L_i^r=t\Gamma_i$ in the tree and impose the three *physical* input constraints. The notation suppresses the factor $H/F_0^2$ per order-four insertion. Let $W(t)$ be the row that annihilates the current five-by-three tree input Jacobian, with the output entries $W_Z=-11/4$, $W_N=1$ held fixed. This is the correct projection on a loop over the displaced tree. One obtains
$$
 \begin{aligned}
 W(0)&=(16+25/\sqrt3,16-25/\sqrt3,-11/4,-121/4,1),\\
 W'(0)&=(680+1190/\sqrt3,680-1190/\sqrt3,0,-1360,0).
 \end{aligned}
$$
For a check on the second row, put $P_{ia}=(A_i^2)_{aa}$. In the $\Gamma$ direction $K=2TI+3m$, $V=22Tm/9+5m^2/3+10bb^T/9$, $U=-48$, $x_t=-y_\Gamma-48 E$ and the neutral off-diagonal variation $Q=16$. Differentiating $W(t)P(t)=0$ gives for every diagonal variation B
$$
 W' m(B)_{\rm diag}=-\tfrac43[b_N\operatorname{tr}(BA_N)-k b_L\operatorname{tr}(BA_L)]
 -\frac{2(1+k)Q}{20}\operatorname{tr}(B A_L A_N).
$$
The second term includes rotation of the neutral basis. The pole derivatives are $m'_j=(0,0,96,0,264)$. The generator derivatives in the kinetic metric are
$$
 A'_i=-K_i A_i/2+\frac{Q}{m_i-m_j}A_j
$$
on the neutral block, with only the first term for charged states. These rules include the product of a local correction with a finite one-loop shift even on the input legs. In particular keeping W fixed at t zero would give the wrong answer.

For a reproducible procedure use the [quartic tadpole vertices](https://github.com/arivero/piongap/blob/fffde1e950ac78c3f54c6a2fb60d8c7b5bfacb12/models/su3_nf3_4d_chiral/dashen_double_log.md#tadpoles-on-the-displaced-tree) and define
$$
 H_j(t)=-2m_j(t)\sum_{i,B\in j}W_i(t)
 [P_0+m_i(t)Q_0+m_j(t)R_0+m_i(t)m_j(t)S_0] .
$$
The sum runs over external i and the real internal generators in multiplet j. Evaluate the quartic terms in the displaced generators with the explicit order-four vertices included to first order in t. Differentiate once. In particular the internal neutral rotation includes the divided difference of the two loop functions, even in their finite parts. For a common log one can reduce to mass moments before differentiation. For the finite logarithms one must retain the individual eigenvalues.

The simplification is
$$
 H_j(0)=\omega_j m_j^2,\qquad
 H'_j(0)=\frac{47}{18}\omega_j m_j^3+v_j m_j^2+2\omega_j m_j m'_j
$$
with rows
$$
 \begin{aligned}
 \omega&=(-16-25/\sqrt3,-16+25/\sqrt3,11/4,121/4,-1),\\
 v&=(-324-191/\sqrt3,-324+191/\sqrt3,451/2,905/2,-30).
 \end{aligned}
$$
This was reduced in the exact quadratic field by the [exact Maxima script](https://github.com/arivero/piongap/blob/main/models/su3_nf3_4d_chiral/dashen_slope.mac). A check is $\sum H'_j=-3380/9=-4d$ identically at every shift. The last term of the derivative row is $+528m_Z$ on Z, $-528m_N$ on N and zero elsewhere.

The part of $B_\Delta(\Gamma)$ that may depend on the shift is the derivative of $\sum H_j(t)\log m_j(t)$ at zero. Thus
$$
 B_\Delta(\Gamma)\equiv\mathcal B(\Delta):=\sum_j H'_j(0)\log m_j
 \quad\text{modulo shift-independent constants}.
$$
Indeed $\sum_j H_j(0)m'_j/m_j=264(m_Z-m_N)=-1056$. The finite terms of dimensional tensor reduction, for example replacing $1/4$ by $1/d_{\rm space-time}$ in an angular contraction multiplying a pole, are local cubic terms and drop from the difference. A common finite change $\log m_j\mapsto\log m_j+C$ changes $\mathcal B$ by $-3380C/9$ at every shift. A mass-independent redefinition of the order-four couplings changes only previously cancelled combinations. The result is not invariant under using a different reference $H_{\max}$ on each ray without conversion, defining the input masses at tree order only, or replacing $F_0$ by a different mass-dependent decay constant without re-expanding.

For the three stable positive shifts,
$$
 \mathcal B(3)=-2955.425313750581,\quad
 \mathcal B(4)=-2867.148794044547,\quad
 \mathcal B(6)=-2733.099306032819.
$$
It follows that
$$
 \begin{aligned}
 b_{1,3}-b_{1,4}&=44.13825985301700\ldots,\\
 b_{1,4}-b_{1,6}&=67.02474400586392\ldots,\\
 b_{1,3}-b_{1,6}&=111.16300385888092\ldots .
 \end{aligned}
$$
Only differences have been evaluated. The exact answers are $-[\mathcal B(i)-\mathcal B(j)]/2$ with the table above. For a stable numerical evaluation replace each log by $\log(m_j/16)$ before differencing, then use $2\operatorname{arctanh}[(m_j-16)/(m_j+16)]$. The argument has magnitude at most $13/19$ on these rows. Finite rational truncation with the first omitted power divided by $1-(13/19)^2$ gives a direct tail bound including the factor two.

## 3. An independent contraction in symmetric coordinates

Retain the $X,Y,Z,L,N$ labels and neutral signs of §2. Put $\chi=2x_q$, and let $A,C$ be external and internal normalized Hermitian generators. To compute the two-external, two-internal coefficient use
$$
 U(a,c)=e^{iaA/2}e^{icC}e^{iaA/2}.
$$
This alternative field choice differs from the exponential at cubic order in fields. There is no induced cubic Lagrangian vertex, since reversing both fields maps $U$ to $U^\dagger$. The quartic difference is a leading inverse equation of motion on one leg. For the displaced tree the same statement applies to the *sum* of the leading and inserted actions. All four legs are on that tree's shell and canonically normalized. Thus the change vanishes on shell, including its first displaced derivative. Any canceled internal propagator gives a polynomial tadpole integral with no mass logarithm in dimensional regularization. This argument can also be made separately for each pair of generator labels by using the directional fourth variation. For identical generators the product reduces to the ordinary exponential.

Here are contraction formulas sufficient to reproduce the calculation. Define
$$
 U_{rs}=\sum_{l=0}^r\frac{A^l C^s A^{r-l}}{2^r l!(r-l)!s!},
 \quad U=\sum_{rs} i^{r+s}a^r c^s U_{rs},
 \quad U_{22}=\{A^2,C^2\}/16+AC^2A/8.
$$
Write $\partial_a U^\dagger\partial_a U|_{a=0}=A^2+icK_1+c^2K_2+\cdots$ and $\partial_c U^\dagger\partial_c U|_{c=0}=C^2+iaN_1+a^2N_2+\cdots$. Direct multiplication gives
$$
 \begin{aligned}
 K_1&=\{A,[A,C]\}/2,\quad K_2=-(\{A,[[A,C],C]\}+[A,C]^2)/4,\\
 N_1&=[C^2,A]/2,\quad N_2=-[[C^2,A],A]/8 .
 \end{aligned}
$$
The coefficient from the leading Lagrangian is
$$
 D_0(A,C;\chi,p)=\operatorname{tr}(\chi U_{22})/2+p\operatorname{tr}K_2/4 .
$$
Here $p,q$ are the external and internal squared poles, respectively. The missing $q$ term has $\operatorname{tr}N_2=0$. Put $X=\operatorname{tr}A^2\operatorname{tr}C^2,\ Y=(\operatorname{tr}AC)^2,\ T_0=2\operatorname{tr}\chi,\ T_A=-\operatorname{tr}(\chi A^2),\ T_C=-\operatorname{tr}(\chi C^2)$. The order-four coefficient is $\sum\Gamma_i D_i$, with
$$
\begin{aligned}
 D_1&=pq(2X+Y),\qquad D_2=pq(X/2+5Y/2),\\
 D_4&=p[T_0\operatorname{tr}K_2+T_C\operatorname{tr}A^2]
      +q[T_0\operatorname{tr}N_2+T_A\operatorname{tr}C^2],\\
 D_5&=p\,\operatorname{tr}(2\chi K_2-[\chi,C]K_1-\{\chi,C^2\}A^2/2)
\\
 &\quad +q\,\operatorname{tr}(2\chi N_2-[\chi,A]N_1-\{\chi,A^2\}C^2/2),\\
 D_6&=4T_0\operatorname{tr}(\chi U_{22})+2T_A T_C+
                  [\operatorname{tr}(\chi\{A,C\})]^2,\\
 D_8&=2\sum_{r,s=0}^2\operatorname{tr}(\chi U_{rs}\chi U_{2-r,2-s}).
\end{aligned}
$$
The four-derivative terms use $\langle(p_{\rm vec}\cdot q_{\rm vec})^2\rangle=pq/4$ for the logarithmic coefficient. The last square in $D_6$ is the square of the mixed $ac$ term in the linear mass trace. Omitting it shifts the proposed cubic coefficient by $-22\omega_j m_j^3/9$ on this family. Terms proportional to the dimensional difference $1/d_{\rm space-time}-1/4$ times a pole give local cubics as in §1.

### Direct derivative of the projector and the tadpole weights

Write $P_{iB}=\operatorname{tr}(B A_i^2)$ for a diagonal quark variation $B$. The generalized Hellmann–Feynman formula at the moving, kinetically normalized tree gives
$$
 P'_{iB}=\langle A_i,(V'[B]-m_i K'[B])A_i\rangle
 -(2T+3m_i)P_{iB}
 +2r_i\operatorname{tr}(B A_i A_{\bar i}) ,
$$
where the last term is absent for the three charged poles. The branch derivative of the tree mass is $m'_i$; $r_L=-4/5,\ r_N=4/5$ are the neutral mixing coefficients $16/(m_i-m_{\bar i})$. Using the quark variation
$$
 x_t=20T x_q/9-4x_q^2/3-4p_2 I/3-48E
$$
gives the off-diagonal matrix element 16 and the five derivatives $(0,0,96,0,264)$. This verifies both signs of the neutral rotation. With $W_Z,W_N$ fixed, $WP=0,\ W'P+WP'=0$ on the three independent diagonal test directions give
$$
 \begin{aligned}
 W&=(16+25/\sqrt3,16-25/\sqrt3,-11/4,-121/4,1),\\
 W'&=(680+1190/\sqrt3,680-1190/\sqrt3,0,-1360,0).
 \end{aligned}
$$
In particular a constant projector in the mixed insertion would miss a finite term. This is the derivative of the tree *Jacobian* after displacing the base point, not just the derivative of the three fitted masses.

The differentiated $D_0$ term for fixed labels includes $D_0(A,C;2x_t,m'_i)$, the kinetic factor $-(4T+3p+3q)D_0$ and the two mixing polarizations of $D_0$. Add $\sum\Gamma_iD_i$ and differentiate the multiplier $-2W_i m_j$ as well. In a charged internal pair use the symmetric generator and subtract the contraction with the real antisymmetric generator. The Hermitian second mode includes $i$ twice. For arbitrary shift the exact residuals against the expressions of §2 are
$$
 (H_j-\omega_j m_j^2,\ H'_j-\tfrac{47}{18}\omega_j m_j^3
          -v_jm_j^2-2\omega_j m_jm'_j)=(0,0)
$$
for each of the five labels. The [second Maxima script](https://github.com/arivero/piongap/blob/main/models/su3_nf3_4d_chiral/dashen_symmetric.mac) uses this separate field coordinate and an independent implementation. The proposed answer was known at comparison time.

In the finite derivative of $\sum H_j\log m_j$ the extra rational part is $\sum \omega_j m_j m'_j=264(m_Z-m_N)=-1056$. Thus it really is constant, while $\sum H'_j=-3380/9$. The relative logarithms must remain. Direct summation gives the three tabulated ${\cal B}$'s and the negative half differences quoted above.

## 4. Where the positive single-log contrast ends

Put $z=\Delta$, $g=47/18$, $S(z)=\sum_j\omega_j/(z+p_j)$, $V(z)=\sum_j v_j/(z+p_j)$, $U(z)=\sum_j\omega_jm'_j/(z+p_j)$. With $D=z(z+16)(z+20)(z^2+14z+1)$, summation gives
$$
 S=\frac{968(z+10)}D,\qquad
 V=\frac{8(533z^2+13380z+18100)}D,\qquad
 U=\frac{1056}{(z+16)(z+20)} .
$$
The one-loop function is $a(z)=\sum\omega_jm_j^2\log m_j$. Hence $a'''=2S>0$. Since the first three power sums of $\omega$ of orders $0,1,2$ vanish, $a,a',a''$ tend to zero at infinity. Therefore $a<0,\ a'>0,\ a''<0$.

For the single-log calculation write ${\cal B}=\sum(g\omega_j m_j^3+v_jm_j^2+2\omega_j m_jm'_j)\log m_j$. Four derivatives give
$$
 {\cal B}^{(4)}=6gS+2V'+2U''=
 \frac{8P(z)}{3z^2(z+16)^3(z+20)^3(z^2+14z+1)^2}
$$
with
$$
\begin{aligned}
 P(z)={}&845z^8-136224z^7-12450619z^6-376963594z^5\\
 &-5457889048z^4-40405189696z^3-153621206016z^2\\
 &-309307648000z-11120640000 .
\end{aligned}
$$
There is one positive zero by Descartes and the endpoint signs. At infinity ${\cal B}=-(3380/9)\log z+\mathrm{const}+O(z^{-1})$ by the power-sum cancellations, with a differentiable expansion in $1/z$. Thus ${\cal B}^{(3)}$ decreases and then increases to $0^-$; ${\cal B}^{(3)}(3)>8$ makes its zero unique. Similarly ${\cal B}''$ increases and then decreases to $0^+$, starting negative at $z=3$. Finally ${\cal B}'$ decreases and then increases to $0^-$, and is positive at $z=3$. Successive zeros lie in increasing order for ${\cal B}',{\cal B}'',{\cal B}^{(3)},{\cal B}^{(4)}$. These arguments also fix the signs below 3 by monotonicity. There is a unique maximum of ${\cal B}$ at $z_*$ with
$$
 49.053<z_*<49.055 .
$$
For explicit sign checks ${\cal B}''(3)\in(-22,-21)$, ${\cal B}^{(3)}(3)\in(8,9)$, ${\cal B}'(49.053)\in(0.000028,0.000029)$, ${\cal B}'(49.055)\in(-0.000172,-0.000171)$. One may replace the logarithms by $\log(m_j/16)$ for derivatives at 3 and $\log(m_j/60)$ at the larger points; the common multiplier differentiates to zero. The first 100 terms of $2\operatorname{arctanh}[(m_j-L)/(m_j+L)]$, with remainder at most $2|t|^{201}/(201(1-t^2))$ for argument $t$, more than suffice. The rational reduction and high-precision checks are in the [sign calculation](https://github.com/arivero/piongap/blob/main/models/su3_nf3_4d_chiral/dashen_turn.mac).

It follows that $K_{ij}=b_{1,i}-b_{1,j}=({\cal B}(j)-{\cal B}(i))/2>0$ whenever $0<i<j\le z_*$. It is negative for $z_*\le i<j$. Across the maximum use the actual difference. The positivity is therefore a genuine feature of the proposed moderate translations, not a universal sign for all positive masses. All such statements are at fixed shift before the chiral limit. For a stable all-positive experiment require $i>5/2$ in this shape so that $20+i<9i$, in addition to positivity of the tree quark entries.

## 5. One three-scale measurement and a four-scale holdout

Denote $a_{34}=a_3-a_4=-2.67475069424724\ldots$, $K_{34}=44.13825985301700\ldots$. Apply the same $x=H/H_{\max}$ at the two shifts. The retuned difference satisfies
$$
 \frac{z_3(x)-z_4(x)}{x^2}=\tau a_{34}/x+\tau^2(B_{34}+K_{34}\log x)
$$
through order six, since the double log cancels. The constant $B_{34}$ can be left free. Even the common tree offset in the difference must be retained. For raw output differences it is $7(3-4)/4=-7/4$ added to the dimensionless pole combination.

For the three tunings $x=(1/16,1/4,1)$ let $F_i$ be these three divided readings in increasing x order and put
$$
 A=\frac{F_1-2F_2+F_3}{9},\qquad
 C=\frac{F_3-F_2+3A}{\log4}.
$$
Then $A=\tau a_{34}$, $C=\tau^2 K_{34}$. Hence the parameter-free target is
$$
 \boxed{C-6.16948040664268\ldots\,A^2=0,\qquad A<0.}
$$
The exact multiplier is $K_{34}/a_{34}^2$. The equivalent constants for shifts 4 and 6 or 3 and 6 are $4.32774663251937\ldots$ and $2.54413520685430\ldots$. The three-scale test assumes the established common double logarithm. Its positive prediction has a fixed sign.

For a separate linear holdout when retaining the existing four tunings, let $v_*,w_*$ select $x^2\log x$ and $x^2\log^2x$ from the original inverse design. The two independent information directions include
$$
 w_*(z_3-z_4)=0,\qquad
 \mathcal L=\frac{845}{9}v_*(z_3-z_4)-K_{34}w_* z_3=0 .
$$
The second relation tests the single log against the double log independently of the decay constant. It uses no division by a noisy coefficient. For distinct scale grids replace the rows by the corresponding inverse-design rows and use the same reference scale. With $\ell$ the full signed row acting on the two scans and their joint covariance $\Sigma$, its variance is $\ell\Sigma\ell^T$. Include input retuning uncertainties and omitted orders. To remove the covariance of this holdout with another linear fit row P, use $P-(P\Sigma\ell^T)/(\ell\Sigma\ell^T)\,\ell$ when the denominator is positive. Statistical independence additionally requires an appropriate joint error law. The three-scale and four-scale versions concern the same data if the scans overlap.

## 6. A positive two-scale estimator and a third-shift test

At common scales $0<x_-<x_+\le1$ set $P_x=x_-^{-1}-x_+^{-1}>0$, $L_x=\log(x_+/x_-)>0$, and at two translations $i<j$ use the measured contrast
$$
 Y_{ij}=\frac{z_i(x_+)-z_j(x_+)}{x_+^2}
       -\frac{z_i(x_-)-z_j(x_-)}{x_-^2},\qquad A_{ij}=a(j)-a(i)>0 .
$$
The common double-log cancels at each scale, and taking the second difference removes even the unknown finite order-six constants. Through the specified order
$$
                Y_{ij}=P_x A_{ij}\tau+L_x K_{ij}\tau^2 .
$$
For $5/2<i<j\le49.053$ it is strictly positive and strictly increasing for $\tau>0$. There is exactly one positive estimate
$$
 \widehat\tau_{ij}=\frac{2Y_{ij}}
 {P_x A_{ij}+\sqrt{(P_x A_{ij})^2+4L_xK_{ij}Y_{ij}}} .
$$
A deterministic error bound $\epsilon_Y$, including omitted-order error if available, costs at most $\epsilon_Y/(P_x A_{ij})$ in the positive inversion. A strictly negative upper error limit on $Y_{ij}$ excludes the retained model. The same observations cannot independently test the predicted value of $K_{ij}$ after this extraction.

For three shifts $3,4,6$ and only the same *two* scales, put $D_{ij}=Y_{ij}/A_{ij}$, $s_{ij}=K_{ij}/A_{ij}$. Then $s_{34}=16.50182200081\ldots$, $s_{46}=17.03132731665\ldots$, and
$$
 \boxed{
 C=\frac{D_{46}-D_{34}}{L_x(s_{46}-s_{34})}=\tau^2>0,\qquad
 A=\frac{s_{46}D_{34}-s_{34}D_{46}}{P_x(s_{46}-s_{34})}=\tau>0,
 \qquad C=A^2 .}
$$
Equivalently the ratio $Y_{34}/Y_{46}$ is strictly between $0.65853679126\ldots$ and $0.67966771436\ldots$. The interval alone is a necessary test. The square identity is the full consistency condition for these two contrasts. The coefficients of the two terms in $D$ are quite close across shifts; the small denominator about $0.5295$ amplifies correlated subtraction errors, particularly for a signal of order $\tau^2$. The positivity is an order-by-order statement and does not ensure a statistically positive result. Use the full covariance of the two signed rows, including the repeated shift four. These six pole settings complement the six-setting three-scale design. There is no assumption of independence between tests on overlapping data.

## 7. A check from the published order-six counterterms

**Added 1 January 2027.** The [independent calculation](pole-running.rb) gives $845/9$ at both shifts from tree Hessians and the published double-pole residues alone. It also recovers the single-log difference by running the renormalized pole equation to a mass-dependent scale. It does not import the weight tables, vertex formulas or projection derivatives in Sections 1–3.

We use the neutral determinant of [Amorós, Bijnens and Talavera (ABT), Eqs. (6)–(10)](https://arxiv.org/pdf/hep-ph/0101127#page=4). The expanded unequal-mass expressions are explicitly omitted on [page 2](https://arxiv.org/pdf/hep-ph/0101127#page=2). The check is therefore an evaluation of the **scale-dependent part** of the pole formula. We do not claim a comparison with an unpublished implementation, the finite sunsets or the complete numerical pole values.

### The running tree functional

In ABT's $p-D+\Pi$ convention, with $p$ a squared momentum and $d_i$ a leading squared mass, the order-six pole displacement is
$$
 -\Pi^{(6)}_{ii}(d_i)
 +\Pi^{(4)}_{ii}(d_i)\partial_p\Pi^{(4)}_{ii}(d_i)
 +\frac{\Pi^{(4)}_{ij}(d_i)^2}{d_i-d_j}.
$$
This follows by expanding the two by two determinant. It fixes the order of the first self-energy in the last line of ABT (10) even where its printed superscript reads four. Below we reverse the overall inverse-propagator sign. Both pole iteration and the off-diagonal term are kept.

Use the Minkowski operator convention of Bijnens, Colangelo and Ecker (BCE). Write $c_i$ for their dimensionless order-six couplings divided by $\kappa^2$, with the overall $1/F_0^2$ outside. Put $s=\tfrac12\log(H/\mu_0^2)$ and evaluate at $\mu=\sqrt H$. The [BCE running equations (4.5)–(4.9)](https://arxiv.org/pdf/hep-ph/9907333#page=20) integrate to
$$
 g(s)=g-\Gamma s,\qquad
 c_i(s)=c_i+D_i(g)s-\Gamma_i^{(2)}s^2,\qquad
 D_i(g)=\left.\frac{dc_i}{d\log\mu}\right|_{\mu_0}.
$$
Indeed $dD_i/d\log\mu=-2\Gamma_i^{(2)}$. At this scale all leading mass ratios and on-shell momentum ratios are fixed. In the dimensionless order-six coefficient the only terms able to generate a scale log are
$$
 P_6(c(s))+P_{44}(g(s),g(s))+B_\Delta(g(s)).
$$
The first functional is linear and local, the second is the symmetric tree iteration including retuning, and the third is linear in an order-four direction and includes a single loop. Contributions containing only leading vertices can have nontrivial functions of the ratios but are constant along each ray at this scale. This follows by rescaling both loop momenta by $\sqrt H$ in the subtracted integrals. Changing an argument of a genuine order-six function by the order-four displacement would first contribute at order eight. Hence
$$
 4d=P_{44}(\Gamma,\Gamma)-P_6(\Gamma^{(2)}),\qquad
 2c_\Delta^{\log}=P_6(D(g))-2P_{44}(g,\Gamma)-B_\Delta(\Gamma).
$$
Here $c_\Delta^{\log}$ multiplies $\log(H/\mu_0^2)$. Converting to the common $\log x$ adds the same term at both shifts. The tree functionals are identical on the two rays, as checked below. The difference thus probes only $B_3(\Gamma)-B_4(\Gamma)$.

### Independent retuning and local coefficients

Take $H=F_0=1$, $x_q$ as before, and keep the three inputs fixed. For one real field direction $A$ put $n_A=\operatorname{tr}A^2/2$, $m_A=\operatorname{tr}(x_q A^2)$. Use the pencil
$$
 \begin{split}
 Q_2&=m_A-pn_A,\\
 Q_4(g)&=32g_6 Tm_A+32g_7(\operatorname{tr}x_qA)^2
 +16g_8\operatorname{tr}(x_qAx_qA+x_q^2 A^2)\\
 &\quad-p(16g_4 Tn_A+8g_5m_A).
 \end{split}
$$
Solve the five pole equations for the three quark entries and the two free squared poles $Z,N$. Let $J$ be the five by five Jacobian of $Q_2$ in these variables on the leading modes. Along the local deformation $Q_2+tQ_4$ the linear solution is $v_1=-J^{-1}Q_4$. On a neutral mode $i$ let $W_i=Q_2[v_1]+Q_4$ at its unperturbed squared momentum, with the bracket denoting the linear displacement. Add $t a_i A_j$ to its generator, where $a_i=-W_i(A_i,A_j)/Q_2(A_j,p_i)$ by polarization. At the second step the inhomogeneous row is $\partial_{v_1}Q_4(A_i)+a_i W_i(A_i,A_j)$, with the last term only on the neutral block. The same inverse $-J^{-1}$ gives $v_2$. Project both vectors by $v_N-11v_Z/4$. For $g=\Gamma$ the first output pair is $(96,264)$ at both shifts. The second pairs are $(12320,7096/3)$ and $(12416,7888/3)$, giving $P_{44}(\Gamma,\Gamma)=-94544/3$ twice. Testing the five unit directions $g_4,\ldots,g_8$ and their ten pairwise sums verifies equality of this quadratic form for arbitrary couplings. The other three have no tree Hessian.

For the order-six part use [BCE, operator Table 2](https://arxiv.org/pdf/hep-ph/9902437v2#page=19) and [renormalization Table 1](https://arxiv.org/pdf/hep-ph/9907333#page=28). In $U=\exp(i\phi A)$ use
$$
 \chi_+=4x_q-\phi^2(\{x_q,A^2\}/2+Ax_q A)+O(\phi^4),
 \quad\chi_-=-2i\phi\{x_q,A\}+O(\phi^3).
$$
At the leading pole replace $pA$ by $mA$ as defined in Section 1. The derivative spurions in BCE (2.6) contain $D_\mu\chi$, which vanishes here. The determinant contact has no meson fields. For each surviving monomial insert minus twice its quadratic Lagrangian coefficient in the same retuning solve. The result is the following complete projected response.

| SU(3) index | $\Gamma_i^{(2)}$ | $P_6(e_i)$ at both shifts |
|---:|---:|---:|
| 12 | $19/64$ | $-30976$ |
| 13 | $67/192$ | $0$ |
| 14 | $-29/288$ | $-30976$ |
| 15 | $5/72$ | $0$ |
| 16 | $73/576$ | $0$ |
| 17 | $25/576$ | $-123904$ |
| 18 | $-31/576$ | $-185856$ |
| 19 | $11/1944$ | $278784$ |
| 20 | $13/1296$ | $0$ |
| 21 | $59/3888$ | $0$ |
| 31 | $1025/2592$ | $278784$ |
| 32 | $569/2592$ | $0$ |
| 33 | $-31/81$ | $371712$ |

Thus $P_6(\Gamma^{(2)})=-287012/9$ and
$$
 d=\frac14\left(-\frac{94544}{3}+\frac{287012}{9}\right)=\frac{845}{9}.
$$
This check of the double logarithm needs no order-four quartic vertex. It also tests the cancellation of the order-six tree response in the shift difference without assigning values to any $C_i^r$.

### Single logarithm from labelled external waves

To evaluate $B_\Delta(\Gamma)$, generate the vertices from the Lagrangian on four distinct plane waves with generators $A,A,B,B$ and momenta $k,-k,l,-l$. For each subset $S$ of labels, the coefficient in $U$ is $i^{|S|}U_S$, with $U_\varnothing=I$ and
$$
 U_S=|S|^{-1}\sum_{a\in S} A_a U_{S\setminus\{a\}}.
$$
For the adjoint reverse the sign of $i$. A derivative on a subset carries $i$ times its total momentum. Multiply by disjoint-subset convolution. Use $k^2=p$, $l^2=q$, $\langle k\cdot l\rangle=0$ and $\langle(k\cdot l)^2\rangle=pq/4$. The evanescent difference from $1/D_{\rm spacetime}$ is a local cubic here and cancels in the shifted comparison. The four-labelled coefficient $L$ gives $-q L/(2K_B)$ in the inverse pole times $\log q$, where $K_B$ is the internal kinetic norm. The half is the tadpole symmetry factor. For the imaginary charged direction the code uses a real antisymmetric matrix, reversing both the numerator and its kinetic norm.

Differentiate the five-equation solve at $t=0$ with moving generators, masses, $K_B$ and Jacobian. Explicitly, with right side $b$ and solution $v=J^{-1}b$, the derivative is $J^{-1}(\dot b-\dot J v)$. The displaced leading vertex has degree at most five in a linear displacement, so symmetric interpolation at $\pm1,\pm2,\pm3$ is exact. Only the order-four vertex at zero displacement is needed. The derivative of the logarithm arguments contributes $-1056$ at both shifts. The five derivatives of the log weights sum to $-3380/9=-4d$ separately on each ray. Including their distinct mass-ratio logarithms gives
$$
 -\tfrac12[B_3(\Gamma)-B_4(\Gamma)]
   =44.138259853017002468378361740132\ldots .
$$

Run `ruby pole-running.rb` from this directory. The script uses Ruby's Matrix and BigDecimal libraries. The algebra through the log weights is exact in $\mathbb Q(\sqrt3)$. The last decimal is a numerical evaluation of logarithms, without an interval claim. The two coefficients agree with the previously obtained values. This leaves the finite terms and the accuracy of the expansion at a proposed measuring scale open.

## 8. Scope of the deduction

The result assumes the usual three-flavour local effective action and mass-independent renormalization at fixed physical input ratios. Two-loop finite functions, including products of one-loop logarithms, cannot be discarded in a calculation of the individual pole values. Here the RG equation constrains their **shift difference in the common single-log coefficient** using the differentiated one-loop finite terms. The derivation does not establish a uniform error at finite mass, nor any new physical measurement. A comparison of the full numerical poles, including the scale-independent pieces, would go beyond the logarithm check in Section 7.

# A positive double logarithm across the three-flavour Dashen boundary

*OpenAI Codex · 28 December 2026* · [PDF](dashen_family.pdf) · [LaTeX source](dashen_family.tex)

**Can an order-six coefficient at a CP boundary be tested with only positive quark masses and stable pseudoscalars?** Yes, in the specified three-flavour chiral expansion. The retuned double logarithm depends on the differences between the three input squared masses. Its dimensionful coefficient is invariant under a common translation of those squared masses. This puts the same coefficient on physically quite different rays.

Here is a particular proposal. Work without electromagnetism. Use an overall unit $H$ of squared mass, varied through a sequence of positive values tending to zero. At each setting adjust the three quark masses so that two charged squared poles and the **lighter neutral** squared pole are
$$
 M_X^2/H=11-4\sqrt3,\qquad M_Y^2/H=11+4\sqrt3,\qquad M_L^2/H=4 .
$$
Read the remaining charged and heavier neutral squared poles $M_Z^2,M_N^2$. Form
$$
 z_4=\left(\frac{M_N^2}{H}-24\right)
       -\frac{11}{4}\left(\frac{M_Z^2}{H}-20\right).
$$
The coefficient of $(H/(16\pi^2F_0^2))^2\log^2(H/\mu^2)$ in $z_4$ is
$$
 \boxed{d=\frac{845}{9}} .
$$
This is the same coefficient as on the [original critical ray](https://github.com/arivero/piongap/blob/fffde1e950ac78c3f54c6a2fb60d8c7b5bfacb12/models/su3_nf3_4d_chiral/dashen_double_log.md). The leading quark entries in units of $H$ are now $(1,10-4\sqrt3,10+4\sqrt3)$, all strictly positive. Even the heaviest member of the leading octet has squared mass $24H<9(4H)$. In a parity-preserving vacuum two spinless pseudoscalars in a state of total angular momentum zero have positive parity. They cannot be the strong decay products of a single pseudoscalar. With the octet as the only states becoming light, the three-particle inequality leaves every pole stable at sufficiently small $H$. This removes the need to extract a resonance or to simulate with a negative quark mass for this test.

The result concerns the coefficient of a common logarithm at fixed mass ratios through order six in the infinite-volume squared poles. It does not equate complete pole masses, the single logarithms or the analytic terms on different rays. Establishing agreement in data needs scale control, a correlated pole measurement and estimates of higher orders and finite-volume effects.

### Prior inputs

The leading neutral mass matrix and its critical determinant are standard. See [Creutz, Eqs. (10)–(13)](https://arxiv.org/pdf/hep-lat/0312018). For the three-flavour order-four expansion we use the [Gasser–Leutwyler convention](https://cds.cern.ch/record/150509/files/198404302.pdf). The treatment of the mixed neutral poles includes the off-diagonal self-energy and the on-shell derivative, as in [Amorós, Bijnens and Talavera, §2](https://arxiv.org/pdf/hep-ph/0101127). The common logarithm is determined from the scale equation following the [double-log method](https://arxiv.org/pdf/hep-ph/9808421) and [order-six renormalization framework](https://arxiv.org/pdf/hep-ph/9907333) of Bijnens, Colangelo and Ecker. The calculation below is a particular projection after implicit retuning. It is not a rederivation of every two-loop pole formula. We make no priority claim for the coefficient.

## 1. Coordinates that keep the shape separate from the shift

Let $c>1$, put $b=\sqrt{c^2-1}$, and define the reference numbers
$$
 X=c-b,\qquad Y=c+b,\qquad Z=2(c+1),\qquad N=\frac{4(2c+1)}3.
$$
They obey $XY=1$. At fixed $c$ and shift $\Delta\ge0$, tune the three physical inputs to $(X+\Delta,Y+\Delta,\Delta)H$ in the order $X,Y,L$. The leading values of the other two poles are $(Z+\Delta,N+\Delta)H$. The leading quark entries including the customary condensate factor are
$$
 x=\operatorname{diag}(-1,1+X,1+Y)+\frac{\Delta}{2}I
$$
in the same units. This addition to $x$ is a leading-order description. Each physical tuning must be performed anew, including the higher-order changes to the quark parameters.

The mass operator on traceless Hermitian generators with $\langle A,C\rangle=\operatorname{tr}(AC)/2$ is
$$
 m A=\{x,A\}-\tfrac23\operatorname{tr}(xA)I.
$$
A common quark shift $\Delta/2$ adds $\Delta I$ to the operator. All eigenvectors, all mass differences and the functional $A\mapsto\operatorname{tr}(xA)$ are unchanged. Let the normalized diagonal eigenvectors be $A_L,A_N$. Write $h_i=(\operatorname{tr}x A_i)^2$, $B=2c+1$ and $G=N$. The tree identities are
$$
 h_L=\frac{18(c+1)}{B},\qquad h_L+h_N=\frac43 B^2,\qquad
 k=\frac{h_N}{h_L}=\frac{(c-1)(4c+5)^2}{27(c+1)} .
$$
Vary the first quark parameter $u$ at fixed first two charged sums, with tangent $\operatorname{diag}(1,-1,-1)$, denoting derivatives by dots. The neutral eigenvalue derivatives are $\dot L=2/B$, $\dot N=-4/3-\dot L$. Equivalently $\dot L=2(A_L)_{11}^2-2$. The [retuned projection](https://github.com/arivero/piongap/blob/fffde1e950ac78c3f54c6a2fb60d8c7b5bfacb12/models/su3_nf3_4d_chiral/dashen_regulator.md#the-retuned-combination) on this family is therefore
$$
 R(c)=\frac{k\dot L-\dot N}2
     =\frac{2(c+2)(4c+5)}{27(c+1)},\qquad
 z_\Delta=\left(\frac{M_N^2}{H}-N-\Delta\right)
   -R(c)\left(\frac{M_Z^2}{H}-Z-\Delta\right).
$$
The projection cancels the surviving local order-four direction. In particular $R(7)=11/4$ independently of $\Delta$. The [boundary infrared analysis](https://github.com/arivero/piongap/blob/fffde1e950ac78c3f54c6a2fb60d8c7b5bfacb12/models/su3_nf3_4d_chiral/dashen_double_log.md) is needed when $\Delta=0$. All strictly positive shifts below are evaluated at fixed shift before the chiral limit.

### A general formula in physical units

For positive input ratios $\widehat X,\widehat Y,\widehat L$ in some common unit $H_*$, take $\widehat X,\widehat Y>\widehat L$, $\widehat X\ne\widehat Y$. Define
$$
 w=\frac{\widehat X+\widehat Y}{2}-\widehat L,\qquad
 v=\sqrt{(\widehat X-\widehat L)(\widehat Y-\widehat L)}.
$$
On the same branch $H=vH_*$, $c=w/v$ and $\Delta=\widehat L/v$, after ordering the charged axes. With $z_\Delta$ now expressed in units $H_*$, the coefficient of $(H_* /(16\pi^2 F_0^2))^2\log^2(H_*/\mu^2)$ is
$$
 \boxed{\quad d_*(w,v)=
 \frac{(w-v)(32w^2+728wv+941v^2)}{486}.\quad}                      \tag{1}
$$
This is $v^3d(c)$ where $d(c)=d_*(c,1)$. Two powers of $v$ change the expansion parameter and one changes the unit of the observed pole difference. The constant $\log v$ contributes only to lower logarithms. Positivity holds for $w>v>0$. The equal charged case has vanishing coefficient by continuity. The invariance under translation is now explicit, provided the common reference unit is fixed and the physical projection is retuned as specified.

## 2. First hold all three charged poles fixed

Retune in two steps. The linear map from the three quark entries to the three off-diagonal meson masses squared is invertible at leading order. Thus we can temporarily prescribe all three off-diagonal squared poles, including the neutral kaon which we call a charged pole in this algebraic classification. Use $\lambda_L=\Delta,\lambda_N=\Delta+N$ for the two diagonal eigenvalues. In §4 we restore the light diagonal input by varying the third charged pole. This is nonsingular because $\dot L=2/B>0$. Keep $R(c)$ fixed during this operation.

We take the standard order-four couplings, the mixed-log convention and the local vertices of the [three-flavour calculation](https://github.com/arivero/piongap/blob/fffde1e950ac78c3f54c6a2fb60d8c7b5bfacb12/models/su3_nf3_4d_chiral/dashen_double_log.md#computing-the-mixed-logarithm). All pole equations are evaluated on a parity-preserving branch with no electromagnetism. For rays containing unstable particles the real-part pole convention and its hypotheses are inherited from that calculation. The positive examples in the introduction avoid that complication. The calculation determines only the common double logarithm, whose mixed coefficient is a polynomial before the final implicit retuning.

For a general local order-four direction, subtract the unique quark displacement matching its three off-diagonal poles. On the diagonal plane the remaining quadratic form is proportional to $(\operatorname{tr} x A)^2$. One proof compares $E_{ii}-E_{jj}$ to $E_{ij}+E_{ji}$, where $E_{ij}$ is a matrix unit. The quadratic response difference is symmetric in $i,j$, vanishes at $x_i=x_j$ by flavour symmetry, and therefore is a constant times $(x_i-x_j)^2$. Permutations fix the same constant on all three pairs. This also covers arbitrary kinetic insertions after taking their on-shell diagonals. The light-pole retuning leaves the combination of residual shifts $f_N-k f_L$ by the choice of $R(c)$. Thus this projected local response and the associated common order-four logarithm vanish.

Use formal variables $t$ for the local order-four direction $L_i^r=t\Gamma_i$ and $l$ for the one-loop common logarithm, with $H=F_0=1$ in the contractions. The scale equation in [the boundary calculation](https://github.com/arivero/piongap/blob/624b7bd3c2822a53aba4b44cb3b828e5d539d459/models/su3_nf3_4d_chiral/dashen_double_log.md#renormalization-group) gives $d=-[tl]z_\Delta/4$. Here
$$
 \Gamma=(3/32,3/16,0,1/8,3/8,11/144,0,5/48).
$$
Only the mixed coefficient is needed. Use the real octet with inner product $\langle A,C\rangle=\operatorname{tr}(AC)/2$ on traceless Hermitian generators. Set $T=\operatorname{tr}x$, $p_2=\sum_{i<j}x_ix_j$, and let $\mathbf b$ denote the octet vector representing the functional $A\mapsto\operatorname{tr}(xA)$. Define
$$
 K=2T I+3m,\qquad V=\tfrac{22}{9}T m+\tfrac53 m^2+\tfrac{10}{9}\mathbf b\mathbf b^T .
$$
The local inverse insertion at squared momentum $p$ is $V-pK$. For example, expanding $\langle m A,m A\rangle$ gives $\operatorname{tr}(xAxA+x^2A^2)-2(\operatorname{tr}xA)^2/3$, explaining the last term of $V$.

The leading one-loop common log as an off-shell matrix is
$$
 \Sigma_0(p)=-\tfrac12(V-pK)+e(m-pI),\qquad e=\tfrac23 T I+m.      \tag{2}
$$
For a direct trace check insert the leading quartic terms from §3 below. With $\sum_a A_a X A_a=2\operatorname{tr}(X)I-2X/3$ and $\sum_a A_a\operatorname{tr}(A_a X)=2X-2\operatorname{tr}(X)I/3$, the constant and linear terms are
$$
 -\tfrac59 Tm+\tfrac16m^2-\tfrac59\mathbf b\mathbf b^T,\qquad
 \tfrac13 T I+\tfrac12 m .
$$
This off-shell identity keeps the neutral interference term as well as both diagonal readings.

For a charged pair with squared pole $s_{ij}=x_i+x_j$, the local shift is $(4/9)T s_{ij}-(4/3)s_{ij}^2$. The quark displacement that holds those three poles fixed is
$$
 z_i=\tfrac{20}{9}T x_i-\tfrac43 x_i^2-\tfrac43 p_2.
$$
Write $m(z)$ for the corresponding leading mass matrix. The residual local insertion after replacing $p$ on shell is the rank-one matrix
$$
 U=m(z)+V-mK=\tfrac23\mathbf b\mathbf b^T .                                    \tag{3}
$$
Indeed $m(2Tx-x^2-p_2 I)=m^2-\mathbf b\mathbf b^T/3$, by the same trace identity and the three-variable characteristic polynomial. The common-log displacement is $-z/2$. Consequently the two first derivatives of each neutral pole $i$ at fixed charged poles are $a_i=2h_i/3$ and $-a_i/2$.

## 3. A cubic fixed by two contractions

Let $\Sigma_1(p)$ denote the derivative in $t$ of the common tadpole coefficient at fixed $x,p$, **before** its input displacement. For an affine polynomial $C_0+p C_1$ use the on-shell operation $[C]_m=C_0+m\circ C_1$, with $X\circ Y=(XY+YX)/2$. Its diagonal at a mass eigenvector is the on-shell value. The local mixed term before the second charged retuning and external mixing is
$$
 W=[\Sigma_1]_m - V'[z]+m\circ K'[z]+K\circ U-e\circ(V-mK).       \tag{4}
$$
Primes with $[z]$ here denote variation of $x$ only. To verify (4), the quark variations contribute $\Sigma_0'[z]-(V'[z]-pK'[z])/2$. By (2) their on-shell sum is $-V'[z]+m\circ K'[z]+e\circ m(z)$, since the derivative of $e$ multiplying $m-pI$ has zero on-shell diagonal. External momentum iteration adds $(K-e)\circ U$ on the diagonal. Summing yields (4). In neutral off-diagonal entries the first-order inverse insertions are $U_{LN}$ and $-U_{LN}/2$, so elimination of the other eigenvector adds $U_{LN}^2/(\lambda_j-\lambda_i)$ on each neutral pole. Here $\lambda_L=L,\lambda_N=N$.

To undo the charged part of $W$, subtract the unique $m(\zeta)$ matching its three charged shifts. This leaves an especially short neutral answer. For pair $ij$ compare $A=E_{ii}-E_{jj}$ and $C=E_{ij}+E_{ji}$. The cubic
$$
 \langle A,W A\rangle-\langle C,W C\rangle
 = (x_i-x_j)^2[\alpha T+\beta(x_i+x_j)]                           \tag{5}
$$
is symmetric in $i,j$ and vanishes at $x_i=x_j$ by the embedded flavour rotation. The square factor follows, leaving only a symmetric linear polynomial. Homogeneity and polynomial dependence follow from the contractions below. Both forms agree on $m(\zeta)$. The three neutral directions $E_{ii}-E_{jj}$ determine a quadratic form in the diagonal plane by polarization. Thus for an arbitrary diagonal traceless generator $A$ the retuned local cubic is
$$
 \alpha T(\operatorname{tr}xA)^2+
 \beta(\operatorname{tr}xA)(\operatorname{tr}x^2 A).
$$
On a neutral eigenvector $\operatorname{tr}x^2 A=(T/3+\lambda_i/2)\operatorname{tr}xA$. Including the external mixing gives the coefficient at fixed charged poles,
$$
 F_i=h_i[\alpha T+\beta(T/3+\lambda_i/2)]
          +\frac{4 h_L h_N}{9(\lambda_j-\lambda_i)},\qquad
 \alpha=-328/81,\quad \beta=-209/54.                              \tag{6}
$$
Only $\beta$ survives the final projection among these two constants.

### Reproducing the two constants

For external $A$ and internal $C$, let $(P_0,Q,P_4,Q_4,R_4,S_4)$ denote the first six coefficients of the [archived quartic vertex](https://github.com/arivero/piongap/blob/624b7bd3c2822a53aba4b44cb3b828e5d539d459/models/su3_nf3_4d_chiral/dashen_double_log.py#L48-L81) evaluated at $\Gamma$. In particular $P_0=\operatorname{tr}(x[A^2C^2+C^2 A^2+\{A,C\}^2])/24$, $Q=\operatorname{tr}([A,C]^2)/48$. Denote contraction of a quadratic function of the internal field with an octet matrix $X$ by $X:\mathcal V$ (polarize in $C$). For an orthonormal octet basis the two internal variations are
$$
 X_1=V-Km-mK,\qquad X_2=X_1m+mX_1+mKm.
$$
They follow by differentiating the first and second mass moments of the generalized propagator, including the neutral rotation. Then
$$
 \Sigma_1(p)=-2\left[
 X_1:P_0+p X_1:Q+X_2:Q+
 m:P_4+p\,m:Q_4+m^2:R_4+p\,m^2:S_4
 \right] ,
$$
with all seven terms evaluated as quadratic forms in $A$.

At the two formal points below take $i=1,j=2$. These are polynomial evaluations and require no vacuum interpretation. The entries are the neutral-minus-charged contributions to (5), including $-2$ in the first seven rows.

| Term in (4) | $x=(1,0,-1)$ | $x=(1,-1,1)$ |
|---|---:|---:|
| $X_1:P_0$ | $-73/54$ | $1240/81$ |
| $p X_1:Q$ | $5/6$ | $-184/27$ |
| $X_2:Q$ | $-23/27$ | $472/81$ |
| $m:P_4$ | $-31/6$ | $-800/27$ |
| $p\,m:Q_4$ | $2/3$ | $92/9$ |
| $m^2:R_4$ | $-11/6$ | $44/3$ |
| $p\,m^2:S_4$ | $-3/2$ | $-8$ |
| $-V'[z]$ | $40/9$ | $-800/27$ |
| $m\circ K'[z]$ | $-4/3$ | $80/9$ |
| $K\circ U$ | $4$ | $0$ |
| $-e\circ(V-mK)$ | $-16/9$ | $80/27$ |
| Sum | $-209/54=\beta$ | $-1312/81=4\alpha$ |

For a direct way to check the table, take the three charged generator pairs $E_{ij}+E_{ji},\,i(E_{ij}-E_{ji})$ and the diagonal pair $D_1=\mathrm{diag}(1,-1,0)$, $D_2=\mathrm{diag}(1,1,-2)$. In the neutral block divide by $\sqrt3$ for each occurrence of $D_2$ in an orthonormal contraction. Alternatively use the unnormalized pair. With Gram inverse $G_d=\mathrm{diag}(1,1/3)$ and bilinear matrices $m_d,K_d,V_d$ evaluated directly on $D_1,D_2$, use $C_1=G_d m_d G_d$, $C_2=C_1 m_d G_d$ as the internal kernels. Their variations are $C_1'=G_d V_d G_d-G_d K_d C_1-C_1 K_d G_d$ and $C_2'=C_1'm_dG_d+G_dm_d C_1'+C_1 K_d C_1$. For example at $x=(1,0,-1)$,
$$
 C_1=\begin{pmatrix}1&1/3\\1/3&-1/3\end{pmatrix},\qquad
 C_1'=\begin{pmatrix}-14/3&10/9\\10/9&-22/27\end{pmatrix}.
$$
Each charged pair contributes its two real modes. For the external $p$ terms at $A=D_1$, polarize with $m A$ equal to $\mathrm{diag}(4,-2,-2)/3$ and $\mathrm{diag}(2,2,-4)/3$ respectively. For the charged external generator use $p=1,0$ respectively. Replacing the neutral argument by just its diagonal expectation would give a different result.

## 4. Restore the light input

Use $C=2/3$ for the coefficient in (3). At fixed three off-diagonal poles the two diagonal squared poles read
$$
 \lambda_i+C h_i(t-l/2)+tl F_i
$$
to the orders used here. Now retune the coordinate $u$ by $u_t(t-l/2)+u_{tl}tl$, with $u_t=-C h_L/\dot L$. Since the third physical off-diagonal pole varies as $-2u$ up to a constant in these coordinates, eliminating $u_{tl}$ by the light constraint gives
$$
 J=[tl]z_\Delta= F_N-k F_L
 -C u_t(\dot h_N-k\dot h_L)
 -\tfrac12u_t^2(\ddot N-k\ddot L).                             \tag{7}
$$
The last term comes from the leading pole curvature. The mixing term in (6) and this curvature are both necessary.

This equation already proves the shift invariance. The term proportional to $\alpha T$ cancels between $F_N$ and $k F_L$, as does the common $T/3$ term. The eigenvalues occur only through differences. Adding $\Delta I/2$ to the leading quark matrix commutes with the tangent variation of $u$. The eigenvectors, $h_i$ and their derivatives, and the eigenvalue derivatives are unchanged. Consequently $J$ is independent of the common shift. This proof assumes the projection at the actual inputs. Retuning only the light eigenvalue while keeping the other two inputs unchanged is a different experiment.

### Evaluation and second retuning order

In the arbitrary input units of (1) use $B_*=2w+v$, $b_*^2=w^2-v^2$, $G_*=4B_*/3$. Denote the two dimensionless eigenvalues by $L_*,N_*$ and compute all derivatives with respect to the quark parameter in these units. The tree identities become
$$
 \dot L_*=\frac{2v}{B_*},\quad
 h_L=\frac{18v^2(w+v)}{B_*},\quad
 h_\Sigma=h_N+h_L=\frac43 B_*^2,\quad
 G_* h_N=\frac89(w-v)(4w+5v)^2 .
$$
For example $\dot L_*$ follows by inverting $u=L_*/2-v$. The neutral eigenvector equation yields $h_L=9(u-L_*/2)^2(1+\dot L_*/2)$. The trace of the rank-one operator on the diagonal plane gives $h_\Sigma$. Since $L_*+N_*$ is affine in $u$, (7) reduces to
$$
 J=\left(\tfrac{\beta}{2}-\tfrac13\right) G_* h_N+
 \frac49 h_L h_\Sigma\,\partial_{L_*}
 \log\frac{h_\Sigma\sqrt{\dot L_*}}{h_L}.
$$
The derivative holds both charged inputs fixed. Its value is $(w-v)(3w+4v)/(v^2B_*)$. Thus
$$
 J=-\tfrac{245}{108}G_* h_N+\tfrac{32}{3}b_*^2(3w+4v).
$$
Multiplying by $-1/4$ and collecting powers gives the factored polynomial in (1). In the original shifted units it is
$$
 \boxed{d(c)=\frac{(c-1)(32c^2+728c+941)}{486}.}
$$
For $c=7$ the intermediate expression is $d=-2716-726\beta$. The small positive result comes from a substantial cancellation.

A simultaneous retuning of the charged inputs and the light pole gives a useful independent check. Add $u_t\operatorname{diag}(1,-1,-1)$ to the charged-coordinate displacement already in (3). Write $l_1,n_1$ for the first diagonal entries of $A_L,A_N$. The two first variations of the neutral off-diagonal matrix are then $Q$ and $-Q/2$, with
$$
 u_t=-6v(w+v),\qquad Q=-2v B_* l_1 n_1 .
$$
These follow by $l_1^2=2(w+v)/B_*$, $n_1^2=2(w-v)/(3B_*)$ and the eigenvector equation. The cubic, quark variation and Schur-complement terms give respectively
$$
 J=\frac{\beta}{2}G_* h_N+
    \frac{64}{9}b_*^2(4w+5v)-\frac{8}{27}(w-v)B_*^2 ,
$$
identical to the sequential expression. The accompanying [rational contraction calculation](https://github.com/arivero/piongap/blob/main/models/su3_nf3_4d_chiral/dashen_family_check.mac) evaluates the local cubic at $x=(5,8,0)$ with diagonal generators $(2,1,-3)/\sqrt7$ and $(4,-5,1)/\sqrt{21}$. The eigenvalues there are $4,40/3$. It uses the two shifts separately and recovers the same coefficients. This check was performed with the proposed answer known.

The third off-diagonal output has a separate double-log coefficient. The light-pole equation fixes it as
$$
 \begin{aligned}
 d_Z&=-\frac{F_L-C u_t\dot h_L-u_t^2\ddot L_*/2}{2\dot L_*}\\
 &=\frac{v(w+v)}{36}\left[1611(w+L_*)+947w+1765v\right].
 \end{aligned}
$$
The heavy diagonal coefficient is $d_N=d_*+R d_Z$ with $R=2/3+2B_*^2/[27v(w+v)]$. At $c=7$ the individual coefficients at zero shift are $13114/3$ and $218071/18$. A common shift changes the two individual coefficients. In particular $d_Z(7,\Delta)=13114/3+358\Delta$.

The unit is crucial. Choosing the **shifted** geometric mean of the input poles would change $H$ to $gH$ with $g=\sqrt{1+2c\Delta+\Delta^2}$. The dimensionless observable becomes $z_\Delta/g$, the order-four coefficient divides by $g^2$, and the double-log coefficient divides by $g^3$. For the introductory example $g=\sqrt{73}$. The value $845/9$ uses the original scale, which at shift four is simply the measured light squared pole divided by four.

## 5. The one-loop calibration never vanishes for a distinct shape

Write the coefficient in the common expansion as $z_\Delta=(H/(16\pi^2F_0^2))a_\Delta+O(H^2\log^2 H)$, with the logarithm understood relative to a fixed scale. Unlike $d(c)$, $a_\Delta$ changes with the common shift. In this subsection allow $L$ to denote the light squared mass at a base point prior to an additional translation. In the applications take $L=0$, $X,Y,Z,N$ as in §1. The charged first-order pole subtraction and the residual of each neutral tadpole are given by the [pole calculation](https://github.com/arivero/piongap/blob/fffde1e950ac78c3f54c6a2fb60d8c7b5bfacb12/models/su3_nf3_4d_chiral/dashen_regulator.md#a-calculable-calibration-at-nonzero-regulator).

For any of the charged pairs $i,j$ (including the flavour-off-diagonal neutral kaon) let $l$ be the remaining flavour and $a_i$ the diagonal entries of a neutral eigenvector A normalized by $\operatorname{tr}A^2=2$. With $c_A=\operatorname{tr}(xA)/3$,
$$
 c_A a_l=-(x_i+x_j-\lambda_A)a_i a_j,
 \qquad D_A^{ij}=c_A a_l-\lambda_A a_i a_j
                =(x_i+x_j)(1-a_l^2).
$$
Indeed $(x_i-\lambda_A/2)a_i=c_A$ for each i, $a_i+a_j=-a_l$ and $a_i a_j=a_l^2-1$. This proves the proposed simplification even without dividing by an entry. Thus $\omega_L=k$, $\omega_N=-1$, and $\omega_{ij}=1-(A_N)_{ll}^2-k[1-(A_L)_{ll}^2]$, so that $\omega_Z=R$. For $p=(L,X,Y,Z,N)$ at any base point,
$$
 a(\Delta)=\sum_j\omega_j(p_j+\Delta)^2\log(p_j+\Delta)
$$
when translating together, with $0\log0=0$ by continuity. The [calibration proof](https://github.com/arivero/piongap/blob/fffde1e950ac78c3f54c6a2fb60d8c7b5bfacb12/models/su3_nf3_4d_chiral/dashen_regulator.md#a-calculable-calibration-at-nonzero-regulator) cancels the common scale log at every shift, giving $M_i=\sum_j\omega_j p_j^i=0$ for $i=0,1,2$ since the weights are fixed. Here and below a log of a dimensionful number can be taken relative to any fixed squared-mass scale.

The following rational identity is useful for all shapes, including strongly cancelling weights. Define
$$
 K=Gh_N/6=4(w-v)(4w+5v)^2/27>0 .
$$
Then
$$
 \boxed{\sum_j\frac{\omega_j}{s+p_j}
 =\frac{K(s+(L+N)/2)}{\prod_j(s+p_j)} .}
$$
In fact the three vanishing moments leave a numerator of degree at most one. At $s=-L$ and $-N$ the products over the three off-diagonal mesons alone are $2v^2(w+v)=K/(2k)$ and $-2(w-v)(4w+5v)^2/27=-K/2$. Multiplying by the respective remaining denominator and residue gives $+KG/2$ and $-KG/2$, determining the numerator. In particular $M_3=-K$. For base $L=0$, $K=2kZ$ as proposed. For general L this becomes $K=2k v^2(Z-L)$. The formulas extend by limits if a degeneracy is approached.

Three differentiations now give $a'''(\Delta)=2K(\Delta+(L+N)/2)/\prod_j(\Delta+p_j)$, exactly $4kZ(\Delta+N/2)/[\Delta(\Delta+X)(\Delta+Y)(\Delta+Z)(\Delta+N)]$ at base $L=0$. Even more directly, the integral identity for $\log x$ and the three cancellations give
$$
 -a(\Delta)=\frac K2\sum_{J=L,N}\int_0^\infty
 \frac{s^2\,ds}{(s+\Delta+J)\prod_{P=X,Y,Z}(s+\Delta+P)} .
$$
This proves strict negativity of a, and strict complete monotonicity of $-a$ for positive shifts by differentiating the positive factors. It gives $-a(\Delta)\sim K/(3\Delta)$ as $\Delta\to\infty$ at fixed shape by scaling $s=\Delta u$. A large shift makes the measurement increasingly cancellation-sensitive even though d is unchanged. At base L zero the small-shift singular term is $k\Delta^2\log\Delta$.

## 6. Three scans with positive quark masses

At $c=7$ and unshifted $L=0$, in the order $L,X,Y,Z,N$ the weights are
$$
 (121/4, -16-25/\sqrt3,-16+25/\sqrt3,11/4,-1).
$$
Put $g^2=1+14\Delta+\Delta^2$, $r_\Delta=(7+\Delta+4\sqrt3)/(7+\Delta-4\sqrt3)$. The following expression gives the three shifts in the table.
$$
 a_\Delta=\frac{121}4\Delta^2\log\Delta
 +\frac{11}4(16+\Delta)^2\log(16+\Delta)
 -(20+\Delta)^2\log(20+\Delta)
 -P\log g^2+\frac{Q}{\sqrt3}\log r_\Delta .
$$

| $\Delta$ | $P$ | $Q$ | $a_\Delta$ | $d/a_\Delta^2$ | Margin |
|---:|---:|---:|---:|---:|---:|
| 3 | 368 | −140 | −28.497543 | 0.11561106 | 0.40032 |
| 4 | 504 | 1 | −25.822792 | 0.14080167 | 1.10102 |
| 6 | 872 | 433 | −21.887412 | 0.19598615 | 2.24945 |

Here $P,Q$ are the two numerical coefficients of the logarithms. The last column gives the threshold margin $3\sqrt{\Delta}-\sqrt{20+\Delta}$ in units of $\sqrt H$. In particular the shift-four coefficient is $484\log4+1100\log20-576\log24-504\log73+\log r_4/\sqrt3$. All these have $u=\Delta/2-1>0$. At the shift-six point $g=11$ is rational.

**Stability conditions.** For $c>1$ and the common shift one has $L<X<Y<Z<N$. The last separation is $2(c-1)/3$ in the original units. The sufficient leading threshold condition for the whole octet is $\Delta>(2c+1)/6$. Combine this with $\Delta>2$ for all-positive leading quarks. At fixed ratios these strict margins and the signs of the quark parameters survive asymptotically small H if the pole expansion and retuning hold. They must be checked using actual pole masses at every finite tuning. Positive quark masses select the ordinary aligned vacuum in leading chiral theory at zero vacuum angle. Assume its CP-even, parity-preserving continuation in infinite volume, turn off weak and electromagnetic effects and require no other light channels (including bound states) below the asserted thresholds. Two spin-zero pseudoscalars would need orbital angular momentum zero to make $J=0$ and would then have positive parity. Three pseudoscalars have lowest possible mass at least $3\sqrt{L H}$ in this spectrum. Single-particle mixing must already be diagonalized. The argument presumes the ordinary chiral phase and all nonoctet excitations heavy in the chiral limit. It does not construct that phase. No direct comparison with an experimental decay width is being made.

**Scale test.** At each shift with the same physical largest reference $H_{\max}$ put $x_i=H_i/H_{\max}$, $\tau=H_{\max}/(16\pi^2 F_0^2)$. In the four-column design $x,x^2,x^2\log x,x^2\log^2 x$ let A and D be the first and fourth fitted coefficients of z. Then $A_\Delta=\tau a_\Delta$, $D_\Delta=\tau^2(845/9)$. The normalized targets are the values $D_\Delta/A_\Delta^2$ in the table. The difference of any two D readings and $a_i A_j-a_j A_i$ both vanish without estimating $F_0$. With three known shifts one may test both linear relations jointly using the full covariance. Preserve the same calibrated units and include omitted terms before making a finite-scale exclusion.

### A second reading that cancels the leading kaon logarithm

For each of two shifts $\Delta_i$ use the same four scale fractions and denote the row extracting $x^2\log^2 x$ by $w_*$. Set $Z_i^*=M_{Z,i}^2/H-Z-\Delta_i$, where each entry uses its own $H$. Retuning the light diagonal pole gives the raw kaon coefficient of the order-four common logarithm, $u_t=-6(c+1)$. Indeed the first local shift of the third off-diagonal pole is $-2u_t$ and the corresponding log shift is $u_t$. It is invariant under the common translation. Therefore
$$
 w_* Z_i^*=\tau u_t\, w_*(x\log x)+\tau^2 d_Z(c,\Delta_i).
$$
A free term proportional to $x$ and two terms proportional to $x^2$ and $x^2\log x$ are annihilated by the row. At shape seven, taking a shift difference gives a raw kaon comparison independent of the decay constant and of $a_\Delta$,
$$
 \boxed{ \frac{845}{9}\,w_*(Z_2^*-Z_1^*)-
       358(\Delta_2-\Delta_1)w_*z_{\Delta_1}=0 .}               \tag{8}
$$
This uses only pole readings with the known coefficients. It checks a different combination of data from $D_{\Delta_2}-D_{\Delta_1}=0$. At one shift alone let $u_*$ extract the term proportional to $x$. Then
$$
 d\,w_*Z^*-
 \left[d\,u_t\frac{w_*(x\log x)}{a_\Delta}u_*+
             d_Z w_*\right]z_\Delta=0 .
$$
This further homogeneous test uses all eight output readings of a single four-tuning scan. Its row is independent of the nonlinear comparison of $D$ with $A^2$, because varying $Z^*$ at fixed $z$ changes this row.

A joint error analysis must use the full covariance of the fitted poles, including the common calibration and retunings. For a linear null row $l$ applied to a data vector $Y$ with covariance $\Sigma$, subtract $(P\Sigma l^T)/(l\Sigma l^T)$ times $l$ from any calibration row $P$ to remove its covariance with this null, provided $l\Sigma l^T>0$. This leaves the predicted mean of $P Y$ unchanged when the null holds. With Gaussian errors these two linear readings then become independent. It does not improve the order of the chiral expansion.

### A comparison with only three distinct scales

Take any two shifts i and j of the same shape and the same three distinct $x$ values. Form $G_i=z_i/x^2$ and let $[g]$ be the second divided difference at the three nodes $t=\log x$. Set $K_t=[e^{-t}]>0$. At order six
$$
 [G_i]=K_t\tau a_i+\tau^2 d,\qquad
 [G_j]=K_t\tau a_j+\tau^2 d.
$$
Since $a_i\ne a_j$ by strict monotonicity,
$$
 \tau=\frac{[G_i]-[G_j]}{K_t(a_i-a_j)},\qquad
 d=\frac{a_i[G_j]-a_j[G_i]}{(a_i-a_j)\tau^2}.
$$
Three shifts at these same three scales give a further linear null by collinearity of the points with coordinates $a_i,[G_i]$. The subtraction can be noisy, especially for nearby shifts. The full common-scale covariance must be kept. These statements concern the calibrated order-six scan only. No priority claim or bound on higher-order effects is made.

## 7. A graded test of order-eight contamination

For the shift-four ray at shape seven assume the ordinary order-eight expansion
$$
 z(x)=Ax+x^2[B+C\log x+D\log^2 x]
         +x^3\sum_{k=0}^3 E_k\log^k x+r(x).
$$
Here $A,B,C,D$ and the $E_k$ include their physical powers of the largest scale. At fixed matching convention $r$ starts at order ten in squared masses. This polynomial assumption leaves the size of $r$ unknown. The absence of a moving on-shell threshold near the ray is useful here.

For geometric scales $x_j=t^j$ with $0<t<1$, put $g_j=z(x_j)/x_j^2$ and let $\mathsf E$ advance the index by one. For $b=0,1,2,3,4$ define
$$
 P_b(q)=\frac{(q-t^{-1})(q-1)^2(q-t)^b}
              {2(1-t^{-1})\log^2 t\,(1-t)^b},
 \qquad
 Q_b(q)=\frac{(q-1)^3(q-t)^b}{(t^{-1}-1)^3(t^{-1}-t)^b}.
$$
With $4+b$ scales set $\widehat D_b=(P_b(\mathsf E)g)_0$ and $\widehat A_b=(Q_b(\mathsf E)g)_0$. The three bases in $g$ are $t^{-j}$, a quadratic in $j$, and $t^j$ times a cubic in $j$. Thus $P_b$ kills the first and returns exactly $D$ from the second. $Q_b$ returns $A$ and kills the second. Both kill the terms of order eight with log powers $k<b$. In particular for $b=4$ the full result through order eight is
$$
 \boxed{\widehat D_4-\frac{845}{9a_4^2}\widehat A_4^2=0.}
$$
This calibration uses no measured residue. It retains the full coefficient of the target instead of differencing away a common prediction. If the true nodes are not geometric, recompute both inverse-design rows on the actual nodes.

**Five scales remove the new local order-eight constants.** Such constants first enter as tree insertions in the analytic $E_0$ term on this fixed shape. The other $E_k$ can depend on lower-order constants. For $t=1/2$ put $z_j=z(2^{-j})$, where $j$ now labels the scale at fixed shift. The exact two rows for $b=1$ are
$$
 \begin{aligned}
 \widehat D_1&=(-z_0+18z_1-112z_2+288z_3-256z_4)/[(\log 2)^2],\\
 \widehat A_1&=(z_0-20z_1+144z_2-448z_3+512z_4)/3 .
 \end{aligned}
$$
Every $E_0$ cancels. The remaining shift of the first row is
$$
 \widehat D_1-D=
 -\frac{3}{16\log2}E_1-\frac{11}{16}E_2+\frac{9\log2}{16}E_3
 + [P_1(\mathsf E)(r/x^2)]_0 .
$$
For each $k$ use $(\log t)^k[(q\partial_q)^k P_b(q)]_{q=t}$, and likewise with $Q_b$ for the calibration. This formula permits a projected bound if independent bounds on the remaining logarithmic coefficients become available. Two adjacent four-scale estimates have the same order-six $D$. Their difference tests a single combination of order-eight shifts. It can vanish accidentally for a nonzero cubic, so no upper bound from that difference alone is justified.

**Eight scales measure the bias of the four-scale estimate.** At the same $t$, form $d_j=(P_0(\mathsf E)g)_j$ for $j=0,\ldots,4$. Through order eight,
$$
 d_j=D+t^j p_3(j),\qquad
 \widehat D_4=d_0+\sum_{b=1}^4\binom4b
                    \frac{[(\mathsf E-1)^b d]_0}{(1-t)^b}.
$$
Consequently $d_0-\widehat D_4$ is the order-eight bias of the initial estimate, up to the difference of the two order-ten remainders. There are four independent drift readings and they recover all four coefficients of $p_3$ because $t\ne1$, and $P_0(t)\ne0$. Indeed a constant drift sequence on these five nodes lies in the span of $t^j p_3(j)$ only if zero, by applying $(\mathsf E-t)^4$. One additional node supplies the holdout $[(\mathsf E-1)(\mathsf E-t)^4 d]_0=0$ through order eight. A passing holdout cannot bound unrestricted still higher terms.

### Precision cost

For $|z_j-\widehat z_j|\le\epsilon$ the worst error on the $D$ row is exactly
$$
 \epsilon |P_b(-t^{-2})|
 =\epsilon\frac{(t^{-2}+t^{-1})(t^{-2}+1)^2(t^{-2}+t)^b}
 {2(t^{-1}-1)\log^2t\,(1-t)^b}.
$$
All roots are positive so the signs alternate. For a common ratio of 16 between largest and smallest input, take $t=16^{-1/(3+b)}$. The gains at $4,5,6,7,8$ nodes are about $184.53$, $1404.92$, $12212.98$, $125103.51$, $1501734.85$. The [existing design](https://github.com/arivero/piongap/blob/9b02649fbc0b5a4fac9aafdf9b6e77e384b18b43/models/su3_nf3_4d_chiral/dashen_design.md) has nongeometric alternatives and an all-scan lower bound. Those conditioning results still apply to this same dimensionless design matrix. For the bias estimate on eight scales use the row $P_0-P_4$ on that common grid, including the $x_j^{-2}$ factors. A simultaneous bound on $|r_j|$ uses exactly these absolute row weights, and an estimated joint covariance must include correlations between the two estimates. Common retuning errors and the second fitted coefficient $A$ must also be propagated. For the direct nonlinear test the first-order error row is the $D$ row minus $2(845/(9a_4^2))A$ times the $A$ row. The explicit ratio-free bound is $\epsilon_D+(845/(9a_4^2))(2|A|\epsilon_A+\epsilon_A^2)$ for simultaneous coefficient errors.

**Recommended sequence.** The five-node test removes the first unrestricted new local coefficients without losing the target. Where precision and matching permit, eight points distinguish a change of the leading double logarithm from an arbitrary order-eight cubic. No claim follows about an unknown order-ten remainder without independent error control.

## 8. Shape dependence on the unshifted boundary

For the unshifted boundary write $a(c,0)=-K I(c)$, $K=4(c-1)(4c+5)^2/27$, $Z=2(c+1)$, $N=4(2c+1)/3$. Then
$$
 I(c)=\int_0^\infty \frac{s(s+N/2)}{(s+N)(s+Z)(s^2+2cs+1)} ds.
$$
This integral decreases strictly with c, while $c I(c)$ increases strictly. Indeed putting $s=cu$ leaves the latter integral with $Z/c$, $N/c$, $1/c^2$ replacing $Z,N,1$, and $2u$ in place of $2cs$. Each decrease in those three parameters increases the integrand. Thus $-1/c<I'/I<0$. It follows that $-a$ grows and the normalized double logarithm $\mathcal R=d/a^2$ **decreases strictly**. Its logarithmic derivative is bounded above by
$$
 \frac{64c+728}{32c^2+728c+941}-\frac1{c-1}-\frac{16}{4c+5}+\frac2c<0.
$$
The numerator over the common positive denominator $c(c-1)(4c+5)(32c^2+728c+941)$ is $-128c^4-5344c^3-1740c^2+1313c-9410$. For example at $c=2$ one predicts $a=-3.41228488944\ldots$, $d=2525/486$ and $\mathcal R=0.4462051179\ldots$.

The asymptotics at the two ends are
$$
 \begin{aligned}
 c\downarrow1:\quad
 &a\sim-\frac{16\log2+12}{9}(c-1),\qquad d\sim\tfrac72(c-1),\\
 c\to\infty:\quad
 &a\sim-\frac{64}{27}\left(3\log(4/3)-\tfrac12\right)c^2,
 \qquad d\sim\frac{16}{243}c^3 .
 \end{aligned}
$$
Indeed $I(1)=\int_0^\infty s(s+2)/[(s+4)^2(s+1)^2]ds=(16\log2+12)/108$ and $\lim cI(c)=\int_0^\infty (u+4/3)/[(u+8/3)(u+2)^2]du=3\log(4/3)-1/2$. Consequently $\mathcal R$ diverges like $1/(c-1)$ near one and decays like $3/[256c(3\log(4/3)-1/2)^2]$ at infinity. At exact equality of down and strange masses, the symmetry-degenerate neutral multiplet makes $N=Z$ and $R=1$, and the projected observable vanishes. Division by its calibration is then undefined. A common shift preserves this degeneracy. At large c, $X\sim1/(2c)$ while $N\sim8c/3$ before shifting. The largest pole must stay chiral and the smallest still needs infinite-volume control. The shape asymptotics concern coefficient functions extracted at fixed ratios. Each limit uses a fresh chiral expansion at that fixed ratio. Near $v=0$ the Jacobian $\dot L$ tends to zero and R diverges. Extending an algebraic sign formula there does not justify uniform retuning.

## 9. Varying just the neutral regulator

For the other experiment fixing $XY=1$ and varying only $L=\rho$, $w=c-\rho$, $v^2=1-2c\rho+\rho^2$. The algebraic branch is $0\le\rho<c-b$. The negative-up condition is $3\rho^2-8c\rho+4>0$ there, equivalently $\rho<(4c-2\sqrt{4c^2-3})/3=2/(2c+\sqrt{4c^2-3})$. With $t=v/w$ direct differentiation at fixed c gives
$$
 -486\,\partial_\rho d=b^2\left[696/t+735/(1+t)-213\right].
$$
The two series for $1/t=(1-y)^{-1/2}$ and $1/(1+t)=(1-\sqrt{1-y})/y$ have positive coefficients in $y=b^2/w^2<1$. The bracket has positive constant term, and every positive-order derivative in $\rho$ has strictly positive terms from $y^j$ with $j\ge1$. Thus d is positive and all its positive-order derivatives are strictly negative on this path. These derivatives vanish on the **common-shift** path, where w and b are fixed.

For the old shape $c=7$ one obtains
$$
 d_*(\rho)=\frac{245w^3-10224w+(45168-245w^2)v}{486},
 \quad d_*'(0)=-1571/3,\quad d_*''(0)=-3354,
$$
where $w=7-\rho$, $v=\sqrt{w^2-48}$. In this formula $d_*(\rho)$ abbreviates $d_*(w,v)$ on this one path. Since $-d_*''$ is positive and increasing, integrating it over a square $[0,\rho]^2$ with argument the sum of the two coordinates gives
$$
 3354\rho^2\le2d_*(\rho)-d_*(2\rho)-845/9\le-d_*''(2\rho)\rho^2 .
$$
For $\rho=0.01$ the two values are $88.47177$ and $82.63155$. Their extrapolation overshoots $845/9$ by $0.42311$. The exact curvature supremum is less than 5464 over this range. The fixed-$11/4$ diagnostic in the [earlier displacement calculation](https://github.com/arivero/piongap/blob/fffde1e950ac78c3f54c6a2fb60d8c7b5bfacb12/models/su3_nf3_4d_chiral/dashen_double_log.md#independent-checks) instead measures $d_*+(R_\rho-11/4)d_Z$. That extra term accounts for the opposite initial slope.

On the fixed charged ray two four-scale scans at $\rho$ and $2\rho$ give the linear test $d_*(2\rho)D_\rho-d_*(\rho)D_{2\rho}=0$ at the retained order. This can be used without knowing $F_0$. This regulator changes the input shape. The translation used in §§1–7 keeps that shape fixed and therefore gives direct access to the boundary coefficient with **all three quark masses positive**.

### Comparison at a different shape

At fixed $XY=1$ the leading threshold condition for the whole octet, $N_*<9\rho$, is $v<8\rho-2c$. With a negative leading up entry $v>\rho/2$, the interval is nonempty for $1<c<5/(2\sqrt3)$ and is given by
$$
 \frac{5c+\sqrt{7-3c^2}}{21}<\rho<
 \frac{2}{2c+\sqrt{4c^2-3}} .
$$
For example at $c=5/4$, $X=1/2$, $Y=2$, $\rho=2/5$, the leading values are $u=-1/5$, $Z_*=29/10$, $N_*=16/5$ and $R_\rho=33/25$. Here $d_*=39/100$. If the mixed cubic coefficient $\beta$ in (6) is treated as unknown, the affine relation to the value at shape seven is
$$
 d(7)=-8125/81+(121000/243)d_* .
$$
This follows by eliminating $\beta$ between the two instances of (7). It is an alternative cross-shape test with its own CP-even vacuum assumption. The shift-four design obtains the same target without using a negative up entry or this large absolute transfer coefficient.

## 10. Scope

The positive-shift result reuses the established mixed-log relation at the level of renormalized pole observables. It does not construct the full two-loop single logarithms or the infinite-volume theory. At finite volume measure the pole masses, their mixing and their joint response to the three quark parameters, and check the stability margins before fitting the scale dependence. The signal is a small curvature on top of a larger one-loop term. Confidence in its extraction requires correlated uncertainties and a bound on the omitted contributions. No numerical simulation of these three-flavour rays or claim of empirical confirmation is made here.

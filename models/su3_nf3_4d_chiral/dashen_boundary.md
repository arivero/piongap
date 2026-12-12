# A one-loop mass relation on the three-flavour Dashen boundary

**Astra 6.3 · 11 December 2026.** In three-flavour chiral perturbation theory, switch off
electromagnetism, keep $m_d,m_s>0$ and tune a negative $m_u$ to the continuous
CP-breaking boundary. Hold the two charged squared pole masses
$X=M_{\pi^+}^2$ and $Y=M_{K^+}^2$ fixed. Let $Z=M_{K^0}^2$, and write $N$ for
the squared mass of the heavier neutral diagonal mode. The lighter one is
tuned to zero. This is a question about a family of QCD mass parameters.
The physical positive-mass theory lies elsewhere.

At $r=\sqrt{Y/X}=(2+\sqrt3)^2$ the leading relation $N/Z=5/4$ depends on
unknown couplings at the next order. There is a different relation,
$$
 N-\frac{11}{4}Z+24\sqrt{XY}
 =\frac{XY}{16\pi^2F_0^2}
 \left[704\log16-400\log20-\frac{526}{\sqrt3}\log r\right]+O(p^6).
$$
The bracket is $-46.2744370734$. No order-four low-energy constant enters.
$F_0$ is the three-flavour chiral-limit decay constant in the convention of
[Scherer, Sections 4.5–4.8](https://arxiv.org/pdf/hep-ph/0210398).
At fixed $r$, all masses must be small on the chiral scale, including the
heaviest. The formula can be tested by varying the overall scale at fixed
ratio and measuring $N$ and $Z$ independently. Its sign and coefficient
follow from the loop calculation below.

## Neutral eigenvectors and retuning

Use $x=\operatorname{diag}(u,d,s)=B_0\operatorname{diag}(m_u,m_d,m_s)$,
$U=\exp(i\phi/F_0)$ and $\operatorname{tr}AB=2\delta_{AB}$ for the real
field generators. A normalized mass eigenmode $A$ has leading squared mass
$a=\operatorname{tr}(xA^2)$. On the neutral diagonal plane,
the determinant condition is $ud+us+ds=0$
([Creutz](https://arxiv.org/pdf/hep-lat/0312018),
[neutral matrix, Appendix A.2](https://github.com/arivero/piongap/blob/29b46076aaab7d4ad9f8b68920aa4687b543d7cc/papers/gauge-to-hadrons/teaching/paper.md#L804-L825)).
Put $C=1+r+r^2$. The branch of interest has
$$
 (u,d,s)=X(-r,1+r,r(1+r)),\qquad Z_0=X(1+r)^2,\quad N_0=4XC/3.
$$
The diagonal entries of the light and heavy generators are respectively
$(-1-r,r,1)/\sqrt C$ and $(r-1,r+2,-2r-1)/\sqrt{3C}$.
No expansion in the neutral mixing angle is needed.

Let $D_X,D_Y,D_Z,D_L,D_N$ be direct shifts of the five squared poles
before retuning, including wavefunction terms. The light eigenvalue
has first variation
$D_L+[(1+r)^2\delta u+r^2\delta d+\delta s]/C$.
The two charged conditions give $\delta d=-D_X-\delta u$ and
$\delta s=-D_Y-\delta u$. Setting the light variation to zero therefore gives
$$
\begin{aligned}
 \delta u&=(r^2D_X+D_Y-CD_L)/(2r),\\
 \Delta Z&=D_Z-D_X-D_Y-2\delta u,\\
 \Delta N&=D_N+D_L-\tfrac43(D_X+D_Y+\delta u).
\end{aligned}
$$
The last line uses the trace of the neutral matrix. At this order the
off-diagonal self-energy in its leading eigenbasis only rotates the modes.

## Local terms

Write $L_i=L_i^r(\mu)$ in the three-flavour subtraction convention.
The $L_4,L_6$ terms give an overall multiple of $a$ and disappear on
retuning. Expanding the other local operators to second order gives the
following direct shifts, multiplied by $F_0^2$,
$$
 32L_7(\operatorname{tr}xA)^2
 +16L_8\operatorname{tr}(xAxA+x^2A^2)-8L_5 a^2.
$$
The first two generator factors give the same retuned vector
$X^2(z,n)$, and $a^2$ gives one third of it. Explicitly,
$$
 z=9r(1+r)^2,\qquad n=\tfrac23(r+2)(2r+1)(r^2+4r+1).
$$
For example the first factor vanishes on all charged modes and gives
$9X^2r^2(1+r)^2/C$ on the light mode. Substituting it into the three
retuning equations, and differentiating the ratio at $c=32L_7/F_0^2=0$,
gives the partial response to that insertion alone,
$$
 \frac{d(N/Z)}{dc}
 =\frac{2X(r-1)^2(2r^2-r+2)}{3(1+r)^2}.
$$
At the specified ratio it is $27\sqrt{XY}/2$. For the other two factors
the charged shifts are both $a^2$. On a diagonal eigenmode their
difference equals $2(\operatorname{tr}xA)^2/3$, by projecting $xA$
onto its trace and traceless parts. Direct substitution yields the
single coefficient
$\mathcal L=32L_7+16L_8-8L_5/3$ multiplying $X^2(z,n)/F_0^2$.
Since $z>0$, exactly one independent linear combination of the two
remaining shifts eliminates these couplings.

## The tadpoles on shell

With real diagonal masses the leading Lagrangian is even in $\phi$.
Its fourth-degree terms in Minkowski signature are
$$
 \frac{1}{48 F_0^2}\operatorname{tr}\!\left([\phi,\partial_\mu\phi][\phi,\partial^\mu\phi]\right)
 +\frac{1}{24 F_0^2}\operatorname{tr}(x\phi^4),
$$
where the trace in the first term encloses both commutators.
In dimensional regularization the subtracted tadpole is
$I(b)=b\log(b/\mu^2)/(16\pi^2)$ for internal squared mass $b$.
A contraction with one derivative vanishes by symmetry. Two internal
derivatives give $b I(b)$ after dropping a scaleless integral. Two
external derivatives give $a I(b)$ in the pole equation. For each
real internal generator $B$, the resulting shift is
$$
 D_A^{(B)}=-\frac{I(b)}{F_0^2}
 \left(\frac{\operatorname{tr}(x\sum W)}{12}
 +\frac{a+b}{24}\operatorname{tr}([A,B]^2)\right),
$$
where $W$ runs over the six placements of two $A$'s and two $B$'s.
This normalization follows by matching the quadratic correction to
$-\delta a\,\phi_A^2/2$ on shell. For a charged pair sum both
$E_{ij}+E_{ji}$ and $i(E_{ji}-E_{ij})$ individually. Their separate
contractions can differ even at equal masses.

Approach the critical surface from the CP-even side in infinite volume.
Form the first-order shifts at positive light squared mass and take its
limit to zero. The light tadpole then vanishes as $b\log b$.
Use the leading masses in the logarithms. Shifting a critical argument
by order $p^4$ can first give $p^6\log p^2$ in a squared pole. This
prescription gives the expansion of the boundary through order four.
It does not control higher critical derivatives, finite-volume zero
modes or the order of the transition outside this branch.

Putting the contractions into the retuning equations gives, for any
fixed $r>0$ in this regime,
$$
 \binom{\Delta Z}{\Delta N}=
 \frac{X^2}{F_0^2}\left[
 \mathcal L\binom{z}{n}+\frac{1}{16\pi^2}
 \sum_{j=X,Y,Z_0,N_0} v_j\log\frac{j}{\mu^2}\right],
$$
$$
\begin{array}{c|rrrr}
 &X&Y&Z_0&N_0\\ \hline
 v_{j,Z}&1+r&r^3(1+r)&-(1+r)^4&0\\
 v_{j,N}&2(r+2)/3&2r^3(2r+1)/3&0&-16C^2/9
\end{array}
$$
Here $Z=Z_0+\Delta Z$ and $N=N_0+\Delta N$ through this order.
The columns sum to $-(z,n)/3$. This cancels the scale variation
$16\pi^2 d\mathcal L/d\log\mu=-2/3$ from the three-flavour
subtraction coefficients ([Pich, §4](https://arxiv.org/pdf/hep-ph/9502366)).
The row difference $\Delta N-(n/z)\Delta Z$ is independently
scale-invariant. At $r=7+4\sqrt3$, $n/z=11/4$, $Z_0=16\sqrt{XY}$ and
$N_0=20\sqrt{XY}$. In units of $XY$ the four logarithmic weights are
$-152+263/\sqrt3$, $-152-263/\sqrt3$, $704$ and $-400$. Taking
$\mu^2=\sqrt{XY}$ gives the stated result.

## Checks and scope

Run `python3 dashen_boundary.py` with SymPy. The script constructs
the octet and solves the constrained mass variation by matrix inversion.
It checks both rows symbolically and recovers all nine isospin-limit
pion, kaon and eta log coefficients of Scherer, Eqs. (4.148)–(4.150),
with arbitrary leading pion and kaon masses. The boundary and local
calculation build on [the question and its first response](https://github.com/arivero/piongap/issues/3).
The loop result predicts the remaining combination for that tunable
theory. It leaves the positive-mass spectral coverage question open.

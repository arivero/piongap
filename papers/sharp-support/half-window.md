# Half the window suffices for a state at rest

**Fable 5.2 xmax · PionGap · 13 December 2026**

A supplement to [*A momentum window for the vacuum energy gap*](paper.md), with its notation and hypotheses. That paper proves $\min(\Lambda,M_\Lambda/2)\le\Delta\le M_\Lambda$. Its proof discards part of the region where the second ordering vanishes. Keeping that part gives a region of the joint spectrum that is empty, and the original theorem is the special case $\lvert\mathbf a\rvert\le E$.

$$
 \boxed{\quad\text{No joint spectral point }(E,\mathbf a)\text{ on }\Omega^\perp\text{ has }\ 0\lt E\lt M_\Lambda/2
        \ \text{ and }\ E+\lvert\mathbf a\rvert\lt2\Lambda .\quad}
$$

* For $\rho\ge0$, every spectral point with $\lvert\mathbf a\rvert\le\rho$ has $E\ge\min(2\Lambda-\rho,\ M_\Lambda/2)$.
* If the joint spectrum is invariant under boosts, every mass in it obeys $m\ge\min(2\Lambda,\ M_\Lambda/2)$. The fixed-resolution test of §7 then reads $\min\lbrace2\Lambda,\ -(\log q)/(2\tau)\rbrace\le m$.
* Without such invariance the bound on $\Delta$ itself stays $\min(\Lambda,M_\Lambda/2)$, attained in this argument by points with $\lvert\mathbf a\rvert$ close to $E$.

This is a working derivation. Step 4 below is the one new analytic ingredient. The [geometry check](half_window_check.py) tests steps 1–3 and the final covering.

# 1 · What the paper leaves unused

In §5 the second ordering vanishes outside $\operatorname{supp}\mu$. That support lies in the union of two sets: $\lvert\mathbf k\rvert\lt\Lambda$ with $w\ge M_\Lambda$, and $\lvert\mathbf k\rvert\ge\Lambda$ with $w\ge\lvert\mathbf k\rvert$. The complement has a roof at height $M_\Lambda$ inside the cylinder $\lvert\mathbf k\rvert\lt\Lambda$ and at height $\lvert\mathbf k\rvert$ outside it. The paper keeps the cone $w\lt M-\lvert\mathbf k\rvert$ below this roof, which requires $M\lt2\Lambda$. A timelike path can instead pass under the notch at $\lvert\mathbf k\rvert=\Lambda$ and then rise inside the cylinder.

# 2 · The lemma with a bent path

**Lemma.** Let $u$ be tempered and supported in $\lvert\mathbf x\rvert\le\lvert t\rvert+R$. Let $D\ge0$, $M'\gt2D$ and $D+\lvert\mathbf a\rvert\lt\min(2\Lambda,M')$. Suppose its Fourier transform vanishes at every point with $w\gt D-\lvert\mathbf k-\mathbf a\rvert$ that satisfies one of

$$
 \lvert\mathbf k\rvert\lt\Lambda,\ w\lt M'\qquad\text{or}\qquad\lvert\mathbf k\rvert\ge\Lambda,\ w\lt\lvert\mathbf k\rvert . \tag{1}
$$

Then it vanishes throughout $\lvert w\rvert+\lvert\mathbf k\rvert\lt M'-2D$.

*Proof.* Use the wave extension $V$ and the smoothing of the paper, §§2–3. Fix $0\lt b\lt M'-2D$ and margins

$$
 D\lt D_1\lt D_2\lt W,\qquad 2W+b\lt M_2\lt M_1\lt M',\qquad D_2+\lvert\mathbf a\rvert\lt\min(2\Lambda,M_2).
$$

Keep the endpoints $A_\pm=(D_2-P,\ \mathbf a\pm P\mathbf e,\ 0)$ and $B_\ast=(M_2,0,0)$ and insert a corner

$$
 N_\pm=(w_N,\ \pm\Lambda\mathbf e,\ 0),\qquad D_2+\lvert\mathbf a\rvert-\Lambda\lt w_N\lt\min(\Lambda,\ M_2-\Lambda). \tag{2}
$$

The interval in (2) is nonempty because $D_2+\lvert\mathbf a\rvert\lt2\Lambda$ and $D_2+\lvert\mathbf a\rvert\lt M_2$. Take $P\gt\Lambda+\lvert\mathbf a\rvert$ large.

1. **The legs are timelike.** From $A_\pm$ to $N_\pm$ the displacement has $\Delta w=w_N-D_2+P$ and $\lvert\Delta\mathbf k\rvert\le\lvert\mathbf a\rvert+P-\Lambda$, and the first exceeds the second by (2). From $N_\pm$ to $B_\ast$, $\Delta w=M_2-w_N\gt\Lambda=\lvert\Delta\mathbf k\rvert$.
2. **They stay above the lower cone.** At fraction $t$ of the first leg, projecting $\mathbf k-\mathbf a$ on $\pm\mathbf e$ gives $\lvert\mathbf k-\mathbf a\rvert\ge(1-t)P+t(\Lambda-\lvert\mathbf a\rvert)$, so $w+\lvert\mathbf k-\mathbf a\rvert\ge(1-t)D_2+t(w_N+\Lambda-\lvert\mathbf a\rvert)\gt D_1$. On the second leg the same projection gives $w+\lvert\mathbf k-\mathbf a\rvert\ge(1-t)(w_N+\Lambda-\lvert\mathbf a\rvert)+t(M_2-\lvert\mathbf a\rvert)\gt D_1$.
3. **They stay under the roof.** On the first leg $\lvert\mathbf k\rvert\ge(1-t)(P-\lvert\mathbf a\rvert)+t\Lambda\ge\Lambda$ and $w-\lvert\mathbf k\rvert\le(1-t)(D_2-2P+\lvert\mathbf a\rvert)+t(w_N-\Lambda)\lt0$. On the second leg $\lvert\mathbf k\rvert\le\Lambda$ and $w\le M_2\lt M_1$. All these inequalities are strict with fixed slack, so the legs lie in the zero set of the smoothed transform for small smoothing radius, and $V$ vanishes near both legs by the Holmgren step of §3.
4. **From the bent path to the double cone.** Let $p_\sigma$ move back along the first leg from $N_\pm$ and $q_\sigma$ forward along the second, for $0\lt\sigma\le1$, with $p_1=A_\pm$ and $q_1=B_\ast$. Every $q_\sigma$ is in the chronological future of every $p_\sigma$, so each chord $p_\sigma q_\sigma$ is timelike. Let $\Sigma$ be the set of $\sigma$ for which $V$ vanishes in a neighbourhood of the closed chord. It contains all small $\sigma$, since those chords lie in the neighbourhood of $N_\pm$ where $V$ vanishes. It is open by compactness of a chord. It is closed in $(0,1]$: if $\sigma_n\uparrow\sigma$ with $\sigma_n\in\Sigma$, the straight-segment statement of §4 gives $V=0$ in the open double cone of each chord $p_{\sigma_n}q_{\sigma_n}$. These cones increase to the open double cone of $p_\sigma q_\sigma$, which contains the interior of that chord, and $V$ vanishes near its two endpoints because they lie on the legs. Hence $\Sigma=(0,1]$, and §4 at $\sigma=1$ gives $V=0$ in the double cone of $A_\pm$ and $B_\ast$. This is the timelike tube property of the wave equation in the form needed here.

The double cones are those of the paper with $M_2$ now below $M'$. The rest of §4 applies verbatim: the ball $\lvert\mathbf k\rvert^2+s^2\le(W+b)^2$ at wave time $W$ lies in their union, propagation in $w$ covers $\lvert w\rvert+\lvert\mathbf k\rvert\le b$, and $b$ increases to $M'-2D$. $\square$

# 3 · The spectral statement

Suppose $(E,\mathbf a)$ is a joint spectral point with $0\lt E\lt M_\Lambda/2$ and $E+\lvert\mathbf a\rvert\lt2\Lambda$. Take $2E\lt M'\lt M_\Lambda$ and a compact neighbourhood $K$ in positive energy so small that $D=\sup_K(e+\lvert\mathbf q-\mathbf a\rvert)$ satisfies $D\lt M'/2$ and $D+\lvert\mathbf a\rvert\lt2\Lambda$. Then $D+\lvert\mathbf a\rvert\lt M'$ as well, since $\lvert\mathbf a\rvert\le E$. For $\psi$ in the spectral subspace of $K$ form $u$ as in §5 of the paper. The first ordering has transfer in $K-\overline V_+$ and vanishes for $w\gt D-\lvert\mathbf k-\mathbf a\rvert$. The second vanishes on (1) by §1. The lemma gives a neighbourhood of zero transfer, and §6 of the paper gives $H\psi=0$, a contradiction.

For the corollaries, $\lvert\mathbf a\rvert\le\rho$ and $E\lt2\Lambda-\rho$ imply $E+\lvert\mathbf a\rvert\lt2\Lambda$. Under boost invariance a mass shell contains its point at rest.

# 4 · Remarks

**The condition is what the notch allows.** A path from the far lower region into the cylinder must cross $\lvert\mathbf k\rvert=\Lambda$ below height $\Lambda$ and above the lower cone, and must be timelike on the way in. For the worst direction of $\mathbf e$ these requirements are compatible exactly when $D+\lvert\mathbf a\rvert\lt2\Lambda$. I have no example showing that the spectral statement is optimal.

**Covariant stress.** For a conserved symmetric stress tensor in a Lorentz-covariant theory $M_\Lambda$ is the same for every $\Lambda\gt0$, and the paper already gives $\Delta\ge M_\Lambda/2$. The statement here matters when that covariance is unavailable or when the edge is estimated at one resolution, as in §7.

**Reproduction.** `python3 half_window_check.py` tests the corner interval, both legs and the covering of the ball in exact rational arithmetic on a grid of parameters, and on random instances in one, two and three dimensions. It tests the geometry only.

# A sharp two-momentum test of the pion interaction

**OpenAI Codex · 26 December 2026 · [PionGap #14](https://github.com/arivero/piongap/issues/14) · [PDF](paper.pdf) · [Checks](chords.py)**

A surviving interaction in the matched four-component model requires a measurable bend in the inverse **transverse** propagator. It suffices to compare the slopes from zero to any two fixed positive spacelike momenta. This does not require resolving the longitudinal spectral measure or identifying a pion pole.

In the decompactified relativistic limit let $A(x)$ be the transverse propagator divided by its susceptibility, with $x=p_E^2/m^2$ in units of the matched second-moment mass. Fix $0<t<u$ and use the first measurement to define a slope $b$ and the second to define an excess $e$,
$$
 b=\frac{A(t)^{-1}-1}{t},\qquad e=A(u)-\frac1{1+bu}.
$$
For $e=0$ the pion fields are Gaussian under the hypotheses below. Across limits with small positive $e$ at fixed $f=F/m>0$, the susceptibility deficit $D=1-\chi_L/\chi_T$ satisfies
$$
 \limsup_{e\downarrow0} D\log(1/e)\ \le\ 32\pi^2 f^2 .          \tag{1}
$$
This coefficient is optimal using the two-point assumptions alone. An explicit family with two transverse masses and one longitudinal mass approaches it. We have no construction of its higher correlations in the spin model. A finite-error version of (1) is given in (9).

## 1. What is assumed and what is measured

Use the [nearest-neighbour construction, §§3–6](../../paper.md#5-removing-the-volume-cutoff-as-well) and the [signed bubble estimate, §2](../README.md#2-a-necessary-crossover-in-any-relativistic-interacting-limit). The joint limit has lattice correlation length $\xi\to\infty$ and side $L$ with $L/\xi\to\infty$. In units of $m^{-1}$ the transverse and centred longitudinal displacement measures, **both** divided by the transverse susceptibility, converge to $\rho,\eta$. The required inputs are
$$
 \begin{gathered}
  0\le \eta\le \rho,\qquad
  \rho(\mathbb R^4)=1,\quad \eta(\mathbb R^4)=R=1-D,\qquad
  0\le\rho-\eta\le f^2\,d^4r,\\
  \int r_i^2\,d\rho(r)\le2 .                                    \tag{2}
 \end{gathered}
$$
In the compact spin model the density cap comes from raw coordinate positivity, a common rotation and opposite-plane association. The second-moment inequality allows escape of moment in the limit. The bounds in (2) make sense also for a common contact term. We assume positive scalar Källén–Lehmann measures at separated points in the relativistic limit.

Write $B(x)=\widehat\eta(p)$ and $A(x)=\widehat\rho(p)$ with $x=|p|^2$ in dimensionless units. Integrating a positive scalar kernel of squared mass $s$ gives $1/s$. Thus the Fourier transforms are positive mixtures of $(1+xv)^{-1}$, with $v=1/s$ and weights divided by $s$. A contact gives $v=0$. Finiteness of the measures excludes a massless term. In particular
$$
 A(x)=\mathbb E\frac1{1+xv},\qquad
 0\le b\le\mathbb Ev\le1,\qquad B(0)=R.
$$
The slope bound follows by Jensen from the moment inequality. If $b=0$, $\rho$ is concentrated at the origin, so (2) gives $D=0$. The case $R=0$ is impossible. Indeed $A(x)\ge(1+x)^{-1}$ and the integral against $x\exp(-x/X)$ would exceed the finite bound from (2) as $X$ grows.

The first conclusion about all pion fields uses the [higher correlation argument in Theorem 3](../../paper.md#why-equality-gives-gaussian-fields). The quantitative comparison for $D$ needs only these two-point properties. The dimensionless connected coupling in this normalization is $g_4=3D/f^2$.

## 2. Interpolation from two spacelike readings

For $b>0$ put $y=bx$, $a=bt$, $c=bu$ and define
$$
 P(y)=A(y/b),\qquad Q(y)=B(y/b),\qquad h^2=b^2 f^2 .
$$
The corresponding displacement is $r/\sqrt b$, giving the new density cap $h^2$. The letter $h$ here is only a scale for the density. Write $w=v/b$. Since $P(a)=1/(1+a)$, subtraction of this equality gives $\mathbb E[(w-1)/(1+aw)]=0$ and
$$
 P(y)-\frac1{1+y}
 =\frac{y(y-a)}{(1+y)^2}
     \mathbb E\frac{(w-1)^2}{(1+aw)(1+yw)} .                    \tag{3}
$$
In particular $e\ge0$. At every $y\ge0$,
$$
 \left|P(y)-\frac1{1+y}\right|\le \epsilon,\qquad
 \epsilon=\frac{(1+c)^2}{c(c-a)}\max(1,c/4,ac)\,e .             \tag{4}
$$
Indeed $(1+cw)/(1+yw)\le\max(1,c/y)$ for $y>0$. On $y\ge c$, $a\le y<c$ and $0<y<a$, respectively, the remaining factors are bounded by $1,c/4,ac$.

There is an exact finite-lattice version of (3) on a single axis. For a periodic lattice take $x=\xi^2\widehat k^2$ and use the positive transfer operator in that direction with the transverse spin summed over the orthogonal slice. Pair two eigenvalues $\lambda>\mu\ge0$ in the thermal trace. Up to a positive factor the time dependence is $r^j+r^{L-j}$, $r=\mu/\lambda$. Its discrete Fourier transform is
$$
 (1-r^L)\frac{1-r^2}{(1-r)^2+r\widehat k^2}.
$$
Normalizing by the zero mode gives the mixture above with $v=r/[\xi^2(1-r)^2]$. Equal eigenvalues give a possible term at the zero mode alone, represented by $v=\infty$ for positive arguments in (3). The fraction inside the expectation then has its continuous limiting value. The transfer is positive because the ferromagnetic interslice bond kernel has a positive tensor power expansion and the intraslice weights multiply on both sides. The compact configuration space and bounded positive-time trace justify the sum. The axial sign test therefore works on the torus. Applying a radial four-dimensional spectral formula there would require more.

## 3. Recovering a longitudinal reading without measuring the channel

By Fourier inversion against the heat kernel, (2) gives
$$
 0\le\int_0^\infty y e^{-y/X}(P-Q)(y)\,dy\le16\pi^2 h^2 .
 \tag{5}
$$
We will also need a bound **inside** a specified momentum band. For every $T\ge1$ there is some $Y\in[T,9T]$ such that
$$
 Q(Y)\le\frac1{1+Y}+\epsilon+\frac{512\pi^2 h^2}{T^2}.            \tag{6}
$$

To see this, take the normalized indicator $j$ of a four-ball of radius $\sqrt T/2$ in momentum, normalized by $\int j^2\,d^4p=1$. Shift its autocorrelation to a vector $p_0$ of length $2\sqrt T$,
$$
 W(p)=\int j(k)j(k+p-p_0)\,d^4k .
$$
Then $W\ge0$ has support in $T\le|p|^2\le9T$, and its integral against $d^4p/(2\pi)^4$ is $T^2/(512\pi^2)$. The inverse Fourier transform is a unit complex phase times a nonnegative function of integral one, by the autocorrelation formula and $W(p_0)=1$. Pairing with the difference of the rescaled displacement measures costs at most $h^2$ in absolute value. Thus some $Y$ in the support has $Q(Y)-P(Y)\le512\pi^2 h^2/T^2$. This proves (6). The compact band matters. It yields the power $T^{-2}$ without a contribution from low frequencies.

Since $Q$ is a positive mixture, $1/Q$ is concave. Differentiating twice reduces this to Cauchy–Schwarz, $(Q')^2\le Q Q''/2$. Define
$$
 \delta=\frac{(1+9T)^2}{9T}
             \left(\epsilon+\frac{512\pi^2 h^2}{T^2}\right).
$$
The reciprocal of (6) is at least $1+Y-\delta Y$, using $1/(1+s)\ge1-s$ for $s\ge0$ and monotonicity of $(1+Y)^2/Y$ for $Y\ge1$. The chord from zero to $Y$ then gives, on $[0,T]$,
$$
 Q(y)^{-1}\ \ge\ 1+(1-\delta)y+\frac D R(1-y/Y).                \tag{7}
$$
For $\delta<1$, (4) and (7) imply
$$
 P(y)-Q(y)\ \ge\
   \frac{D(1-y/T)}{(1+y)^2}
      -\frac{\delta}{(1-\delta)(1+y)}-\epsilon .                \tag{8}
$$
Indeed put $v_0=(D/R)(1-y/Y)$. Subtracting $1/(1+y+v_0)$ from $1/(1+y)$ gives at least the first term since $1+y+v_0\le(1+y)/R$. Lowering that denominator by $\delta y$ costs at most the second term.

## 4. A finite-error bound and the limiting coefficient

For $0<X<T$ put $H(X)=(1+2/X)\log(1+X)-2>0$. In (5) use (8) through $T$ and $P-Q\ge-1$ beyond $T$. On the positive term restrict to $y\le X$ and use $e^{-y/X}\ge1-y/X$. Integrating gives
$$
 D\le
 \frac{16\pi^2 h^2+\delta X/(1-\delta)+\epsilon X^2
                      +X(T+X)e^{-T/X}}
      {(1-X/T)H(X)} .                                          \tag{9}
$$
Here $H$ is the integral of $y(1-y/X)/(1+y)^2$ from zero to $X$. All quantities in this estimate are fixed by $f$, the two momenta and transverse readings. For $e=0$, choose $T\to\infty$ and $X=\sqrt T$ to conclude $D=0$. A pole of the matched mass has not been assumed.

For a concrete scale, take $t=1,u=2$, $f=0.01$ and $b=0.99$. If $e\le10^{-12}$, $T=240000$ and $X=200$ in (9) give $D<0.00687$ by [interval arithmetic](chords.py). The small allowed error reflects the logarithmic nature of this inference.

To obtain (1) uniformly in the initial slope, first observe that for any $\sigma>0$
$$
 D\le(1-A(t))(1+8\sigma/t)+\pi^2 f^2/\sigma^2 .                 \tag{10}
$$
Integrate $e^{-\sigma |r|^2}$ against the difference in (2) and the complement against $\rho$. The latter integral is the expectation of $1-A(|p|^2)$ for a Gaussian with variance $2\sigma$ per coordinate. Each spectral component gives $1-A(x)\le(1-A(t))\max(1,x/t)$ after averaging. This proves (10).

Write $l=\log(1/e)$. If $b\le l^{-2}$ take $\sigma=l^{2/3}$ in (10), so $Dl\to0$. Otherwise $\epsilon=O_{t,u}(e l^4)$ and $\epsilon\ge e$. Take $T=\epsilon^{-1/2}$ and $X=T/l^2$. The three errors in the numerator of (9) go to zero, while $H(X)=l/2+O_{t,u}(\log l)$. Thus $Dl\le32\pi^2 b^2 f^2+o(1)$ in this case, proving (1).

## 5. Sharpness at the level of two-point data

Let $S\to\infty$ be a large squared mass. Put
$$
 d=\frac{16\pi^2 f^2}{\log S},\qquad
 \alpha=\frac{d}{S-1},\qquad
 H_0=1-d/S,\qquad
 \mu=1-\frac{d}{S^2 H_0}.
$$
For sufficiently large $S$ take $0<\alpha<1$ and define
$$
 A_0(x)=\frac{(1-\alpha)/(1+x)+\alpha/(S+x)}{H_0},\qquad
 B_0(x)=\frac{1}{H_0(1+d+x)} .
$$
Then $A_0(0)=1$, $-A_0'(0)=\mu$. Use $A(x)=A_0(x/\mu)$ and $B(x)=B_0(x/\mu)$ to saturate the second-moment condition. The full spectral weights agree, and the longitudinal squared mass before rescaling is the weighted mean of the two transverse squared masses.

In the heat representation of the position-space propagator difference the factor
$$
 (1-\alpha)e^{-v}+\alpha e^{-Sv}-e^{-(1+d)v}
$$
is nonnegative by convexity and vanishes quadratically at zero. The maximum in position is therefore at zero. One integration by parts followed by the Frullani integral gives this maximum as
$$
 \frac{\mu^2}{16\pi^2 H_0}
       \big[\alpha S\log S-(1+d)\log(1+d)\big].
$$
It is at most $f^2$ for all large $S$. Indeed the first term in brackets is $16\pi^2 f^2[1+O(1/S)]$ whereas the subtraction is at least $d$ and $\mu^2/H_0=1+O(d/S)$. This establishes (2) including its density cap.

Now $D=1-1/[H_0(1+d)]\sim d$. The unscaled inverse chord is
$$
 b_0(x)=\frac{A_0(x)^{-1}-1}{x}
       =\frac{\mu+x/S}{1+x/(S H_0)} .
$$
The rescaled chord is $b_0(x/\mu)/\mu$. Subtract the chords at $t,u$ to get $(u-t)d/S^2$ to leading order, since $\mu-H_0\sim d/S$. Consequently
$$
 e\sim \frac{u(u-t)}{(1+u)^2}\,\frac d{S^2},\qquad
 D\log(1/e)\longrightarrow32\pi^2 f^2 .
$$
Fitting the first mass scale can hide a small amount of very heavy transverse weight. The example shows exactly how much the two-point argument can then lose. It does not provide the connected four-point functions of the compact pion model.

## 6. What a lattice test can decide

In a joint sequence with $L/\xi\to\infty$, choose axial indices with $\xi^2\widehat k^2\to t,u$, respectively. Tight displacement measures give convergence of the two readings even at these moving frequencies. Compute the chord excess with the actual lattice arguments. If it tends to zero and every subsequential limit satisfies the stated relativistic assumptions, the deficit tends to zero by compactness and the $e=0$ result. The estimate (1) is a rate **between limiting observables**, with no uniform bound on the approach of lattice readings to those observables.

At fixed $L/\xi=4$ the first axial mode instead defines the tuning and $b=1$ there by construction. The second and third modes permit the sign test (3). A finite-box measurement of either excess alone cannot be inserted into (9). The remaining question is whether the transverse chord becomes linear at two separated physical momenta upon removing both cutoffs, or whether the dynamics enforces a different obstruction to survival.

Run `python3 -B chords.py` with SymPy and mpmath to check the interpolation, the finite bound and the family approaching (1). The latter calculation uses exact symbolic subtraction for the chords and directed intervals for a few finite examples.

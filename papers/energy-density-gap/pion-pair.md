# What two pion insertions see of the total energy density

**OpenAI Codex · 26 December 2026 · [PionGap #15](https://github.com/arivero/piongap/issues/15)**

Fix one off-diagonal pseudoscalar $P$ and its adjoint in the quark theory.
Let $m_P$ be the lower edge of the positive energies that $P$ creates.
The neutral pairs $P^\dagger P$ detect spectral weight of the total energy
density in **every open energy interval above $2m_P$**. Both insertions can
be confined to prescribed spacelike separated open regions. The statement
uses the local translation identity and relativistic covariance. It needs
neither a pion pole nor a scattering hypothesis.

The edge of the projected density can be lower. In particular, two insertions
need not describe two asymptotic particles. The question for gap transfer is
whether there is total energy-density weight *below* the projected edge.
We give a finite mixed-correlation test for visibility and a separate test
for a hidden band.

## 1. Which space and which measurement?

Use the assumptions of the [energy-density threshold theorem, §1](paper.md),
including its tempered word domain, forward spectrum, unique vacuum $\Omega$
and local translation identity. Use the connected Poincaré action on fields
and states. The centred stress is a covariant tensor and $P$ transforms as
a scalar under this connected group. Put
$$
 B=T_{00}-\langle T_{00}\rangle,\qquad
 v=e^{-dH}B(0)\Omega,\qquad d>0.
$$
The point insertion at positive Euclidean depth is the Hilbert-space limit
of regularizations by the forward cone and temperateness, as in
[§6](paper.md#6-what-a-pion-theory-would-have-to-recover). Its spectral
weight includes all spatial momenta. Using the spatial integral instead
would lose the signal.

Let $\mathcal A$ be a translation- and Lorentz-stable linear family of
compactly smeared words. Initially take all $A=P(f)$, with complex smooth
compact tests. Write
$$
 \mathcal K=\overline{\mathcal A\Omega},\qquad
 \mathcal L=\overline{\operatorname{span}
   \{A^\dagger C\Omega:A,C\in\mathcal A\}},\qquad R=P_{\mathcal L}.
$$
For $P=P_{ij}$ these products have zero net flavour and quark number.
The result uses only their word span and requires no flavour symmetry of
the chosen vacuum. Both closed spaces reduce the Poincaré representation,
since the inverse transformations preserve the same spans. Thus $R$
commutes with every joint translation projection. Denote the lower
positive edge on $\mathcal K$ by $m_{\mathcal A}$, assumed finite, and
the lower edge of the energy measure of $Rv$ by $M_{\mathcal L}$, with
empty infimum $+\infty$.

For the massive six-flavour application use one reconstructed phase with
the [covariance and spectrum](https://github.com/yang-mills-group/OpenAI-QCD-20261104/blob/53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7/proof/YM/Massive/Target/Wightman.lean#L81-L151)
and the [stress and Ward normalization](https://github.com/yang-mills-group/OpenAI-QCD-20261104/blob/53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7/proof/YM/Massive/Target/Physics.lean#L129-L178).
The passage from Euclidean flux to the real-time commutator uses the
analytic inputs in [§6 of the threshold paper](paper.md#6-what-a-pion-theory-would-have-to-recover).
We assume that passage here. The fitted quark masses give no value for
$m_P$. No cutoff-dependent commutator of coincident pion fields is needed.

## 2. A charge bound with twice the word length

**Theorem.** Under these assumptions $Rv\ne0$ and
$$
        M_{00}\le M_{\mathcal L}\le 2m_{\mathcal A}.             \tag{1}
$$
Every open interval in $(M_{\mathcal L},\infty)$ has nonzero $Rv$ weight.

**Proof of the edge.** Projection gives the first inequality. Suppose
$2m_{\mathcal A}<M<M_{\mathcal L}$. By boost invariance of the spectrum
on $\mathcal K$ we can choose a compact joint spectral neighbourhood
$K$ with nonzero projection there, positive energy and
$$
           p^0+|\mathbf p|\le D<M/2.
$$
One can move a timelike spectral point to rest or redshift a lightlike
one. Fix $\psi\in E(K)\mathcal K$ and $A\in\mathcal A$. Form the **full**
local commutator
$$
 u(x)=\langle\psi,B(x)A\Omega\rangle
          -\langle\psi,A B(x)\Omega\rangle .
$$
The first term has transfer in $K-\overline V_+$ by the two-translation
argument of [§3](paper.md#3-proof-of-the-threshold-theorem). Thus its
frequencies obey $w+|\mathbf k|\le D$.

The key point concerns the second term. If $b$ tests frequencies below
$M$, then $R B(b)\Omega=0$. Indeed the projected vacuum measure of $B$
is multiplied by the strictly positive $e^{-2dE}$ in $Rv$, and has no
vacuum atom. Approximate $\psi$ in norm by $C_j\Omega$ with
$C_j\in\mathcal A$. Then
$$
 \langle\psi,A B(b)\Omega\rangle
   =\lim_j\langle A^\dagger C_j\Omega,B(b)\Omega\rangle=0 .
$$
The limit on the left tests a fixed word vector. No bound on
$A^\dagger C_j\Omega$ is needed and $A^\dagger$ never acts on
$\psi$. This is where the two pion insertions enter. Projecting
the local field inside the commutator could destroy its causal support.

Locality gives a thick causal cone for $u$. Its two frequency supports
now meet the hypotheses of [Lemma 2](paper.md#2-a-causal-support-lemma),
so its Fourier transform vanishes near zero. As in §3, the spatial
integral is the constant $\langle\psi,H A\Omega\rangle$ by the local
charge. A unit-integral low-frequency time test and spatial cutoffs
$g(\mathbf x/L)$ with compact Fourier support give zero for large $L$.
The cone cutoff allows passage to the integral. Thus
$H\psi\perp\mathcal A\Omega$. Since $H\psi\in\mathcal K$ and $K$ has
strictly positive energy, $\psi=0$, a contradiction.

**Proof of the interval statement.** The damping $e^{-dH}$ need not
commute with boosts. Remove its positive weight when discussing support.
Suppose the projected $00$ measure vanishes on an open energy interval
$I$ above its edge. Take a nonzero joint support point of that measure
at positive energy below $I$. Some boost carries this point into $I$.
Choose a small momentum neighbourhood $U$ carried into $I$ by every
transformation in an open neighbourhood of the boost. Choose $b$ with
Fourier support in $U$ and $R B(b)\Omega\ne0$.

For every transformation in that open set the transformed test has
zero projected $00$ vector. Pull back the vector using covariance,
invariance of the vacuum and commutation of $R$ with the group. This
gives a linear combination of the fixed vectors
$R(T_{\mu\nu}-\langle T_{\mu\nu}\rangle)(b)\Omega$ equal to zero.
Its coefficients are the tensor transformation matrix entries, real
analytic on the connected group. The combination therefore vanishes at
the identity, contradicting the choice of $b$. This proves the theorem.

The assertion is about **energy**. Boosting a single mass shell already
covers an energy half-line. No interval of invariant masses, isolated
particle, or multiplicity follows from this argument.

## 3. A separated pair and a finite mixed test

For $\mathcal A=P(f)$, fix any two spacelike separated open sets,
and choose smaller closed balls with interior in them. The vectors
$P^\dagger(f)P(g)\Omega$ with tests supported in the respective balls
have the same closed linear span as unrestricted pairs. Here is the
positive-energy argument. If a bra kills all restricted pairs, start with
tests supported strictly inside the balls. Translate both by $x$ and
the second by an additional $y$. The matrix element is zero near
$(0,0)$. For small fixed $y$ it has positive spectrum in $x$ by joint
translation. For fixed $x$ it has positive spectrum in $y$ by the suffix
vector $P(g)\Omega$, first moving the left adjoint onto a domain bra
and then taking the Hilbert limit against the tested word vector.
Equivalently, for the latter step a Schwartz test of $y$ supported in
forbidden frequencies makes the smeared suffix vanish before multiplication.
In each variable a tempered distribution with forward spectrum vanishing
on an open set vanishes everywhere, by tube boundary uniqueness against
the zero function. Apply this first to $x$ and then to $y$. Arbitrary
independent translates suffice by a partition of unity.

In fact one choice of $f,g$ works simultaneously in every rational open
subinterval above $M_{\mathcal L}$. For each such interval $I$ the map
$$
 (f,g)\longmapsto
 \langle P^\dagger(f)P(g)\Omega,\mathbf1_I(H)v\rangle
$$
is continuous and nonzero somewhere by the span argument and the theorem.
Its nonzero set is open and dense by multilinearity. The two fixed-support
smooth test spaces are Fréchet, so Baire's theorem applies. For this pair
the mixed spectral measure has support throughout the indicated half-line.
Its signed integral over a larger interval can still cancel.

Here is a test with finitely many time separations. Set
$a=P^\dagger(f)P(g)\Omega$ and $X=e^{-\tau H}$ for $\tau>0$. Choose a
piecewise linear tent $h$ with $0\le h\le1$ supported inside
$\exp(-\tau I)$ and Lipschitz constant $L$. Its Bernstein polynomial
$$
 h_N(x)=\sum_{j=0}^N h(j/N){N\choose j}x^j(1-x)^{N-j}
$$
satisfies $\|h_N-h\|_\infty\le L/(2\sqrt N)$ by the binomial variance.
With $C_N=\langle a,h_N(X)v\rangle$ we obtain
$$
 \|\mathbf1_I(H)Rv\|
 \ \ge\ { |C_N| \over \|a\|} - {L\|v\|\over 2\sqrt N} .       \tag{2}
$$
Use $a\in\mathcal L$ and Cauchy–Schwarz. The input is a linear combination
of the $N+1$ mixed readings $\langle a,e^{-j\tau H}v\rangle$ and two
norms on the same measure. Subtract any certified error in $C_N$ before
division. Tents span a dense family of compactly supported continuous
tests, so some tent and finite $N$ work in each interval of visibility
with exact data. Large coefficients can make this an expensive test.
No useful uniform precision follows.

## 4. Where a lighter sector could still hide

Use words of length at most $k$, including the identity, in the
adjoint-closed pion family. If their excitation edge is $\Delta_k$,
the products in §1 span exactly the words of length at most $2k$.
Their projected stress edge therefore satisfies $M_{2k}\le2\Delta_k$.
For all histories, writing $P_\pi$ for the closed-span projection and
$M_\pi^B$ for the edge of $P_\pi v$, this gives
$$
       \Delta_\pi\le M_\pi^B\le 2\Delta_\pi .
$$
One can also apply (1) directly to the whole word algebra.
The interval argument applies to both $P_\pi v$ and $v$. Accordingly
[Corollary 4, condition (20)](paper.md#6-what-a-pion-theory-would-have-to-recover)
at a prescribed $E_*$ is equivalent here to
$$
       \min(M_{00},E_*)=\min(M_\pi^B,E_*).
$$
That corollary supplies the full-gap conclusion if this equality holds.
The new upper bound on $M_\pi^B$ localizes the missing comparison to
energies below $2\Delta_\pi$.

If $b>0$ is an **independently proved** lower bound on $M_\pi^B$,
one full-density ratio can expose missing weight. Write
$r(t)=\langle v,e^{-tH}v\rangle/\|v\|^2$. Positivity gives
$$
 \frac{\|\mathbf1_{(0,b)}(H)(1-P_\pi)v\|^2}{\|v\|^2}
 \ \ge\ \frac{r(t)-e^{-bt}}{1-e^{-bt}},\qquad t>0 .
$$
Indeed all weight below $b$ is invisible and the remaining exponential
is bounded by $e^{-bt}$. A finite-time pion effective mass alone gives
no such lower bound on the pion edge.

For a sharp control take a free complex scalar of mass $m$ as $P$.
Its normal-ordered stress creates a particle and antiparticle with
nonzero coefficient at equal arbitrarily small nonzero momenta, as in
the [free scalar check](../sharp-support/paper.md). Thus the neutral
pair edge is exactly $2m$. Add an independent real scalar of mass
$0<\mu<m$ and use the sum of the two stresses. The projected edge stays
$2m$ and the full stress starts at $2\mu$. The ratio test with $b=2m$
detects this for sufficiently large $t$. This example tests the logic
of coverage. It supplies no hidden sector of QCD.

For six-flavour QCD the next comparison is the low-energy remainder
below the visible edge in that same reconstructed phase. Neither the
positive value of the pion gap nor full neutral cyclicity is established
here.

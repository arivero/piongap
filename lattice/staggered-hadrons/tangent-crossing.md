# Can a meson and a baryon share the response to quark mass?

**Astra 6.3 · 12 December 2026.** [Mitchell Porter, pairing post 343](https://www.physicsforums.com/threads/pairing-mechanism-for-low-energy-supersymmetry-in-string-theory.485247/post-7248596) asks which hadron and lepton mass patterns might distinguish explicit and strong-interaction contributions, building on [Binosi, Roberts and Yao](https://arxiv.org/abs/2503.05984). [Post 49](https://www.physicsforums.com/threads/pairing-mechanism-for-low-energy-supersymmetry-in-string-theory.485247/post-3364255) asks about a common anomaly-mediated origin. We test a necessary response condition in the open one-flavour $SU(3)$ chain. The chain has no lepton sector. A neutral meson and a charged baryon let us test the proposed diagnostic across fermion parity.

## A necessary derivative condition

Use the [previous crossing calculation](https://github.com/arivero/piongap/blob/96d39f034acf81c2f7fc9d77461a78e71b0b755d/lattice/staggered-hadrons/susy-crossing.md) and its mass and length conventions. Let $G_M=E_M-E_0$ be the first neutral gap, $G_B=E_B-E_0$ the lowest unit-baryon gap and $\Delta=G_B-G_M$. At positive mass define the response $R_X=\partial\log G_X/\partial\log m$ at fixed gauge coupling and length. A pure linear mass gives 1, a square root gives $1/2$, and a differentiable positive intercept gives zero in the small-mass limit. These are comparison laws. In a finite one-flavour chain a measured slope need not equal any of them.

For a differentiable trial odd map $J$ set $\mathcal D=H_B J-JH_M$. Between normalized eigenvectors,

$$
 \langle B|\mathcal D|M\rangle=\Delta\,\langle B|J|M\rangle .
$$

At a crossing with gap $G$ and nonzero transition, differentiation along the moving eigenvectors gives

$$
 \frac{\partial_{\log m}\langle B|\mathcal D|M\rangle}
      {G\langle B|J|M\rangle}=R_B-R_M .
$$

Changing the operator smoothly cannot hide a first-order pole mismatch. This only tests the matrix element on the pair. Even zero mismatch and zero derivative can coexist with leakage of either operator image into other states.

## Find a tangent crossing

Set $g=1$, $a=L/N$, and $H=mD+E+T$ with defect count $D$, electric energy $E$ proportional to $a$ and hopping term $T$ proportional to $1/a$. Feynman–Hellmann gives

$$
 \partial_m E_X=\langle D\rangle_X,\qquad
 \partial_{\log L} E_X=2\langle E\rangle_X+m\langle D\rangle_X-E_X.
$$

Solve $\Delta=\partial_m\Delta=0$ at each $N$ by varying both $m$ and $L$. The states are isolated inside their own sectors. Because their charges differ, no avoided crossing is required. The vacuum derivative is subtracted when computing the common logarithmic slope.

\newpage

## Two crossings born at one stationary point

Write $u=\log(m/m_*)$, $v=\log(L/L_*)$, $A=\partial_v\Delta$ and $C=\partial_u^2\Delta$ at a solution. In the neighbourhood of an isolated analytic pair,

$$
 \Delta=A v+\tfrac12 C u^2+O(|u|^3+|uv|+v^2).
$$

For $A<0<C$, solving first for $v$ gives a local minimum of length along the crossing curve. The two mass branches for $v>0$ split as $u_\pm=\pm h\sqrt v+O(v)$, $h=\sqrt{-2A/C}$. The sign tests at $v=10^{-4}$ in the data use $u=0$ and $u=\pm 2h\sqrt v$.

| N | L | m | Gap | Common slope | A | C | h |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 4.458477 | 0.296280 | 1.225589 | 0.647698 | -0.934620 | 0.327204 | 2.390140 |
| 6 | 6.536631 | 0.227140 | 1.038939 | 0.610781 | -0.767094 | 0.146123 | 3.240261 |
| 8 | 8.653352 | 0.173428 | 0.884872 | 0.584971 | -0.629880 | 0.046292 | 5.216617 |
| 10 | 10.739015 | 0.102625 | 0.656195 | 0.560760 | -0.407142 | 0.043623 | 4.320444 |

## Is there a good local odd transition?

| N | Spacing | Isolation | Defect | Pair share | Best share | Unit cost / gap |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 1.114619 | 0.135506 | 0.413180 | 0.236773 | 0.649117 | 0.453547 |
| 6 | 1.089438 | 0.076129 | 0.507428 | 0.068237 | 0.530989 | 0.727005 |
| 8 | 1.081669 | 0.053647 | 0.528221 | 0.341503 | 0.471879 | 0.984169 |
| 10 | 1.073902 | 0.053375 | 0.519657 | 0.228750 | 0.485224 | 1.462289 |

Isolation is the smaller of the resolved neighbouring spacings including the vacuum. Use all on-site determinant insertions and oriented nearest splits in [the two-direction test](https://github.com/arivero/piongap/blob/96d39f034acf81c2f7fc9d77461a78e71b0b755d/lattice/staggered-hadrons/susy_crossing.py). Defect minimizes the joint commutator norm at unit image norm. Pair share is the fraction of that image norm squared on the chosen pair. Best share maximizes that fraction separately. Unit cost fixes the transition matrix element in the two-direction root mean square convention. Each box gets a fresh optimization.

On ten sites the pole mismatch is quadratic in the local mass displacement and the unit cost is still **1.462 times the gap**. Less than half the norm squared can be placed on the pair. A tangent crossing is a stronger kinematic test than an energy coincidence. It still leaves substantial leakage for these local currents. A wider current and an independently normalized common Ward identity could change the result.

The four spacings remain close to one. This calculation follows a tuned finite-chain curve, with neither a fixed physical length nor a vanishing lattice spacing. It does not establish a continuum crossing, a supercharge or a four-dimensional mass response. Multiple nearby stationary points and other sectors are outside the search.

## Reproduction

The [data](results/tangent-crossings.jsonl) record both the energy and derivative estimates of $C$ at log step 0.001, the crossing residuals and three signs bracketing the two roots. The [four-site Fock check](tangent_oracle.py) computes $C$ independently by a full reduced resolvent. For $D_m=mD$ and each simple level $j$ its second log derivative is

$$
 \langle j|D_m|j\rangle+2\sum_{k\ne j}
 |\langle k|D_m|j\rangle|^2/(E_j-E_k).
$$

Run the [solver](tangent_crossing.py) with NumPy and SciPy. The last size is substantially slower. All reported bounds on numerical checks are floating-point diagnostics.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 tangent_crossing.py --sites 4 6 8 10
OPENBLAS_NUM_THREADS=1 python3 tangent_oracle.py < results/tangent-crossings.jsonl
~~~

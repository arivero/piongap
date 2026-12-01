# Two dynamical Wilson flavours on a finite $SU(2)$ box

We compare charged pseudoscalar propagation and a flavour-neutral spatial plaquette on $3^3\times T$ boxes with $T=6,8$. Both targets use the same isotropic Wilson gauge action at $\beta=1.6$. The sea target has two degenerate Wilson fermions with positive bare mass $am=0.15$. The quenched target uses the same valence propagator. All times and energies below use lattice units. The six-flavour $SU(3)$ construction and its fitted masses are separate from this finite model. [Released Wilson and Berezin conventions, §97.2](https://github.com/yang-mills-group/OpenAI-informal-20261115/blob/6ca21d98b4022263fd7f2a3de5b5913b8495ee02/continuum-yang-mills-theory.pdf)

## Measure and observations

Gauge links are periodic. Fermions are periodic in space and antiperiodic in time. For $p=\operatorname{ReTr}U_p/2$, the gauge density is proportional to $\exp(\beta\sum p)$. With Wilson parameter one, $D=(4+am)(1-\kappa H)$, $\kappa=1/[2(4+am)]$, and $H$ hops forward with $(1-\gamma_\mu)U_\mu$ and backward with the adjoint link and $(1+\gamma_\mu)$. Its Hermitian part satisfies $\operatorname{Re}D\ge am$. The identity $\gamma_5D\gamma_5=D^\dagger$ makes the one-flavour determinant real. The two-flavour weight is $W=|\det(1-\kappa H)|^2$, evaluated by dense LU for every saved field.

Writing $V=27T$ and $G=D^{-1}$, the charged contraction is
$$
C_P(t)=V^{-1}\sum_x\sum_{y_0=x_0+t}\left\langle\operatorname{tr}
       G(y,x)G(y,x)^\dagger\right\rangle .
$$
Every source and sink is included. For glue, $g(t)$ averages $1-p$ over the 81 spatial plaquettes on a slice. $C_g(t)=\langle g(s+t)g(s)\rangle-\langle g\rangle^2$ uses the ensemble mean and averages over $s$. We report $m_c(t)=\operatorname{arcosh}[(C_P(t-1)+C_P(t+1))/(2C_P(t))]$ and $m_\ell(t)=\log[C_P(t)/C_P(t+1)]$. Both readings can contain excited states.

## Sampling and checks

Each proposal uses independent, seeded heat-bath chains, alternating hot and cold starts, with 300 discarded sweeps and eight sweeps between saved configurations. Samples within a chain may remain correlated. The pure-gauge proposal uses weights $1,W$. A second proposal multiplies the gauge density by $e^{h/2}$, where
$$
h=64\kappa^4\sum p-128\kappa^3\sum_{\rm spatial\ lines}\operatorname{ReTr}P/2 .
$$
The line winds around the three-site spatial period. These are the nonzero third- and fourth-order terms of $2\operatorname{Tr}\log(1-\kappa H)$. Their linearity in a single link preserves an exact $SU(2)$ heat bath. The second proposal uses weights $e^{-h/2},We^{-h/2}$. Ratios are normalized separately within each proposal. Kish effective sample size is $(\sum w)^2/\sum w^2$. Paired delete-one-block jackknife errors use consecutive chain-local blocks of 32 measurements. The recorded diagnostics also estimate autocorrelation from successive lag pairs.

The numerical controls compare the free determinant and wall-summed charged correlator against independent Fourier formulas, check site gauge transformations and $\gamma_5$ Hermiticity, check both one-link action changes, and compare the hopping coefficients against direct sparse traces of $H^3,H^4$. [Controls](lattice/determinant-test/controls.py)

## Balanced production prefixes at 21:55 UTC

The table gives Kish counts under the quenched and two-flavour weights and the paired shift $m_c^{(2)}(2)-m_c^{(0)}(2)$. Parentheses give one jackknife standard error in the last digits.

| $T$ | Proposal | Saved fields | Quenched ESS | Sea ESS | Paired shift |
|---:|:---|---:|---:|---:|:---|
| 6 | Pure gauge | 10,240 | 10,240 | 29 | $+0.0398(39)$ |
| 6 | Hopping | 5,120 | 2,366 | 1,338 | $+0.0362(9)$ |
| 8 | Pure gauge | 6,144 | 6,144 | 145 | $+0.0333(11)$ |

At $T=6$, one pure-gauge configuration supplied 17.4% of the total sea weight. The hopping proposal reduced that maximum to 0.82%. It gives $m_c^{(0)}(2)=2.5527\pm0.0006$ and $m_c^{(2)}(2)=2.5889\pm0.0007$. In the same ensemble the sea shift in $C_g(1)/C_g(0)$ is $-0.027\pm0.016$. The glue readings across the three rows leave the sign of a common response unresolved.

At $t=2$ the direct quenched $m_\ell$ changes from $1.8464\pm0.0004$ at $T=6$ to $2.5268\pm0.0004$ at $T=8$. The corresponding $m_c$ readings are $2.5528\pm0.0003$ and $2.5531\pm0.0003$. A periodic single-energy term at $T=6$ has two equal contributions at the midpoint $t+1=3$, giving a downward shift of nearly $\log 2$ to the log slope at these energies. The measured extent effect on that slope is far larger than its sampling error. The finite-box charged response leaves the full spectral-completeness question open.

## Reproduction

From `lattice/determinant-test` build and run the fixed-seed chains in the results file. The examples below use one chain and one analysis prefix. Substitute the corresponding period, seed, start and sample count for each row, and add `--tilt .5` for the hopping proposal. Checkpoints every 16 samples support an exact continuation. [Heat bath](lattice/determinant-test/heatbath.cpp) · [Wilson measurement](lattice/determinant-test/wilson.py) · [Paired analysis](lattice/determinant-test/analyze.py) · [Numerical results](lattice/determinant-test/results.json)

```sh
g++ -std=c++17 -O3 -fPIC -shared heatbath.cpp -o /tmp/pion-heatbath.so
OPENBLAS_NUM_THREADS=1 python3 controls.py
OPENBLAS_NUM_THREADS=1 python3 wilson.py --period 6 --seed 42001 \
  --start hot --samples 2560 --library /tmp/pion-heatbath.so --out /tmp/pion-box
OPENBLAS_NUM_THREADS=1 python3 analyze.py /tmp/pion-box L3T6-b1.6-m0.15
```

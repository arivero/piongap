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

## Production results

The two single-thread jobs ran from 20:25 to 23:45 UTC on 1 December 2026. Each row uses equal-length prefixes of its independent chains. The uncertainty on the paired change in the charged cosh reading is one block-jackknife standard error in the last digits.

| $T$ | Proposal | Chains | Saved fields | Quenched ESS | Sea ESS | $\Delta m_c(2)$ |
|---:|:---|---:|---:|---:|---:|:---|
| 6 | Pure gauge | 4 | 10,240 | 10,240 | 29 | +0.0397(39) |
| 6 | Hopping | 4 | 11,264 | 5,149 | 2,962 | +0.0360(7) |
| 8 | Pure gauge | 4 | 10,240 | 10,240 | 109 | +0.0364(24) |
| 8 | Hopping | 8 | 8,192 | 2,670 | 1,342 | +0.0359(10) |

The hopping proposal gives the following normalized readings at the same target couplings. The last column is the sea shift in the connected spatial-plaquette ratio. Its error includes the covariance of the two targets on their shared configurations.

| $T$ | Quenched $m_c(2)$ | Sea $m_c(2)$ | $\Delta[C_g(1)/C_g(0)]$ |
|---:|:---|:---|:---|
| 6 | $2.5526 \pm 0.0005$ | $2.5886 \pm 0.0005$ | $-0.0106 \pm 0.0093$ |
| 8 | $2.5527 \pm 0.0006$ | $2.5886 \pm 0.0008$ | $-0.0020 \pm 0.0109$ |

The largest single sea weight accounts for 17.39% and 5.02% of its pure-gauge total at $T=6,8$, respectively. Under the hopping proposal these shares are 0.37% and 1.17%. The largest estimated within-chain autocorrelation variance factor among the six reported diagnostics is 1.40 at the eight-sweep sampling interval. With block sizes 16 and 64, the paired hopping-proposal standard errors for the charged shift are 0.00069–0.00069 at $T=6$ and 0.00089–0.00095 at $T=8$.

At $t=2$ the direct quenched log slope changes from $1.8464 \pm 0.0004$ at $T=6$ to $2.5269 \pm 0.0003$ at $T=8$. The corresponding cosh readings are $2.5528 \pm 0.0003$ and $2.5531 \pm 0.0002$. A periodic single-energy term at $T=6$ has two equal contributions at the midpoint $t+1=3$, giving a downward shift of nearly $\log 2$ to the log slope at these energies. The measured extent effect on that slope exceeds its sampling error. The charged and glue observations probe specific channels of this spatial box. The low-energy complement and the thermodynamic and continuum limits remain open.

## Replaying the saved measurements

The [measurement archive](lattice/determinant-test/measurements.tar.gz) contains all 42,016 saved observation rows in their original order, separated by chain and proposal. Each row retains the plaquette, the spatial plaquette by time slice, the Polyakov loop, the logarithms of the determinant and proposal weights, and the charged correlator at each lag. The production tables use 39,936 rows: the first 2,560 and 2,816 rows per chain for the pure-gauge and hopping proposals at $T=6$, and 2,560 and 1,024 at $T=8$. Using all available rows instead changes the sampling prefixes. The archive is 4,862,626 bytes; its SHA-256 is `25fba2c365d60fb64c82acdfd2ddac444911ed96bce4afcf1b7e86d1a7cf5687`.

From the repository root, replay a table row without regenerating the gauge fields:

```sh
data_dir=$(mktemp -d)
tar -xzf lattice/determinant-test/measurements.tar.gz -C "$data_dir"
OPENBLAS_NUM_THREADS=1 python3 lattice/determinant-test/analyze.py "$data_dir" L3T6-b1.6-m0.15-hop0.5 --block 32 --per-chain 2816
```

The other geometry names and all blocking choices are in [results.json](lattice/determinant-test/results.json). All four summaries and their block-size sensitivity checks reproduced exactly from the archive on the production software environment. The bundle contains measured observables only. To generate or continue a Markov chain, use the gauge-field checkpoint format described below in a separate directory.

## Reproduction

From `lattice/determinant-test` build and run the fixed-seed chains in the results file. The examples below use one chain and one analysis prefix. Substitute the corresponding period, seed, start and sample count for each row, and add `--tilt .5` for the hopping proposal. Checkpoints every 16 samples support an exact continuation. [Heat bath](lattice/determinant-test/heatbath.cpp) · [Wilson measurement](lattice/determinant-test/wilson.py) · [Paired analysis](lattice/determinant-test/analyze.py) · [Numerical results](lattice/determinant-test/results.json)

```sh
g++ -std=c++17 -O3 -fPIC -shared heatbath.cpp -o /tmp/pion-heatbath.so
OPENBLAS_NUM_THREADS=1 python3 controls.py
OPENBLAS_NUM_THREADS=1 python3 wilson.py --period 6 --seed 42001 \
  --start hot --samples 2560 --library /tmp/pion-heatbath.so --out /tmp/pion-box
OPENBLAS_NUM_THREADS=1 python3 analyze.py /tmp/pion-box L3T6-b1.6-m0.15
```

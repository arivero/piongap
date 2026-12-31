# A standalone pion action

We use $U=\sigma\,1+i\boldsymbol\tau\cdot\boldsymbol\pi\in SU(2)$, with the Haar measure at every site and weight
$$
   \exp\left[\beta\sum_{\langle xy\rangle}(\sigma_x\sigma_y+
          \boldsymbol\pi_x\cdot\boldsymbol\pi_y)+h\sum_x\sigma_x\right].
$$
There are no quarks, colour links or independent radial fields. The target is the continuum distribution of **renormalized** pion coordinates at fixed physical scales. We separately test the gap in the vacuum sector.

**Pions without quarks at short distances.** The nearest-neighbour action has an explicit free continuum trajectory of divergent stiffness. At finite stiffness we prove compactness and a criterion for the survival of a separated four-pion correlation on both fixed and growing physical boxes. The two-point comparison in Section 6 rules out a fixed ordering of the cumulative spectral weights for any non-Gaussian relativistic limit in $D\ge4$ with the stated matching. [Manuscript](paper.md) · [PDF](paper.pdf) · [Continuum rotor](rotor.py) · [Spectral examples](spectral.py)

**The full transfer gap from one pion correlator.** For a finite connected spatial graph and infinite time the transverse pion sum sees the full gap. At fixed temporal coupling a volume-uniform gap is equivalent to a bounded transverse susceptibility. An exponential time weight tests a physical gap under refinement. [Manuscript](gap.md) · [PDF](gap.pdf) · [Independent rotor and two-site calculations](transfer.py)

**After the cutoff is removed**, the lowest level of an approximant can lose its overlap with a fixed physical field. [Theorem 3](gap.md#8-the-gap-of-the-limiting-field-from-one-local-pion) works directly with the surviving correlations. With the common normalization and local moment bounds there, a single nonnegative local pion test still sees the whole vacuum gap. At zero external field the even excited spectrum is bounded below by twice the pion threshold. These conclusions concern the reconstructed spin-field space.

## Matched comparison

[A spacelike test for a surviving four-pion interaction](bubble/README.md) · [PDF](bubble/paper.pdf) · [Measurements](bubble/analyse.py). A non-Gaussian relativistic limit must have a longitudinal propagator above the free curve of the matched mass at all sufficiently high Euclidean momenta. On three new finite tori, a local anisotropy measures the signed response averaged over all lattice momenta. Its ratio to the zero-mode response would have to collapse for the interaction to survive.

The [refinement study](bubble/refinement/README.md), [chord test](bubble/chords/README.md), [band extension](bubble/bands/extension/README.md) and [directional comparison](bubble/curvature/README.md) separate changes with resolution, volume and momentum direction.

On periodic $L^D$ boxes tune the second-moment transverse mass to $m_{2,T}L=2$ and the uniform source to $hM L^D=4$, where $M=\langle\sigma\rangle$. These hold a two-point definition of the axial stiffness fixed. The interaction test uses
$$
        g_4=-\chi_{4,T}/(\chi_T^2\xi_T^D)
           =3( m_{2,T} L)^D (1-\chi_L/\chi_T)/(h M L^D).
$$
Here $\chi_L$ is the longitudinal susceptibility and $\xi_T=1/m_{2,T}$. This is a finite-volume renormalization condition. It does not interpret a second moment as a particle pole.

The [held-out comparison](https://github.com/arivero/piongap/blob/b4177f05d0dd645240fb02804975aa532c4afb13/lattice/pion-spin/prediction.json) uses the $24^4$ measurement as the input for a doubling step. The $48^4$ measurement gave $4.4571\pm0.1275$, compared with $4.4665\pm0.0440$ for the leading logarithm and $4.8466\pm0.0518$ for an unchanged coupling. These are differences of 0.07 and 2.83 combined standard errors. The quoted errors are statistical. Agreement on a finite step does not decide the limiting coupling.

The initial $48^4$ run was interrupted before completion. All four chains were replayed with the same executable and seeds, and each saved prefix matched the replay byte for byte. Only complete chains enter the [archived measurements](spin-results.json).

![Fixed physical torus at two correlation lengths.](flow.png)

For a separate physical-volume check use $z=m_2\ell=4,6$ and $Y=h M L^D=4(z/2)^D$. This keeps $F_2^2/m_2^{D-2}$ fixed. The second sampler includes the external field directly, then integrates over the global orientation in the estimator. In four dimensions the inverse-coupling slope between coarsest and finest is $0.02731\pm0.00291$ at $z=4$ and $0.02077\pm0.00168$ at $z=6$. The latter differs appreciably from the leading logarithm. The measured changes are finite-cutoff results.

![Direct-field four-pion measurements and an independent spectral check.](volumes.png)

## Reproduce the analysis

The [cluster summary](spin-results.json) and [positive-field summary](volume-results.json) contain the fit, block errors, ordered and disordered starts, fits omitting one chain index, effective weight count and autocorrelation diagnostics. The [cluster arrays](spin-data.npz) have one row per measurement with the centred bond sum, total spin length, mean first Fourier intensity and its projection onto the total spin. The [positive-field arrays](volume-data.npz) add those intensity pairs at the second and third frequencies and the unrotated longitudinal sum. The metadata give the bond offsets and spin-norm diagnostics. Arrays use single precision after centring. Fits use double precision.

Use Python with NumPy, SciPy, SymPy, mpmath and Matplotlib. The default commands read the archived data and check the recorded results. The plots and PDF are also built by `make lattice/pion-spin/paper.pdf` from the repository root.

~~~sh
cd lattice/pion-spin
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 measure.py
python3 volume_fit.py
python3 audit.py
python3 volume_audit.py
python3 flow.py --figure flow.png
python3 volume_plot.py --figure volumes.png
python3 rotor.py
python3 spectral.py
python3 block.py
python3 crosscheck.py
~~~

## Generator

[The update](spins.cpp) uses a local heat bath for initialization, Wolff single clusters and overrelaxation. The count between measurements is fixed, independent of the cluster sizes. [The run plan](run.py) specifies all couplings, seeds and ordered and disordered starts. Supply a fresh directory for a new build. The largest cases are costly and involve millions of spins per chain.

~~~sh
cd lattice/pion-spin
work=$(mktemp -d)
g++ -std=c++17 -Wall -Wextra -O3 -march=native spins.cpp -o "$work/spins"
OPENBLAS_NUM_THREADS=1 python3 checks.py --program "$work/spins"
python3 run.py "$work/chains" --program "$work/spins" --workers 4
OPENBLAS_NUM_THREADS=1 python3 measure.py --pack "$work/chains" \
    --data "$work/spin-data.npz" --output "$work/spin-results.json"
~~~

The [finite checks](checks.py) include a one-dimensional rotor comparison, the angular integrals through degree four and the sign of a specified Dirac four-point function. [The analysis](measure.py) integrates over the global orientation to introduce the external field, combines overlapping histograms where needed and includes both tuning equations in the uncertainty propagation.

For the [independent finite-field update](source.cpp) use the same working directory and temporary path as in the preceding run. These simulations use local heat baths and a randomized number of overrelaxation sweeps. On the $36^4$ torus we included a second independent set of chains to bracket the matching conditions. The [longer repetitions](crosscheck.json) of three small control cases were generated after inspecting the sign of the initial method differences. They are reported separately and do not enter the held-out comparison.

~~~sh
g++ -std=c++17 -Wall -Wextra -O3 -march=native source.cpp -o "$work/source"
python3 volumes.py "$work/external" --program "$work/source" --workers 4
python3 volume_fit.py --pack "$work/external" \
    --data "$work/volume-data.npz" --output "$work/volume-results.json"
python3 volume_audit.py --program "$work/source" --data "$work/volume-data.npz" \
    --raw "$work/external"
python3 crosscheck.py --cluster "$work/spins" --source "$work/source" \
    --output "$work/crosscheck.json"
~~~

The seeds and run plans are explicit. A new compiler, CPU or random-number library can change a generated chain. The supplied arrays permit independent checking of the analysis without simulating the largest cases.

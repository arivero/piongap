# A standalone pion action

We use $U=\sigma\,1+i\boldsymbol\tau\cdot\boldsymbol\pi\in SU(2)$, with the Haar measure at every site and weight
$$
   \exp\left[\beta\sum_{\langle xy\rangle}(\sigma_x\sigma_y+
          \boldsymbol\pi_x\cdot\boldsymbol\pi_y)+h\sum_x\sigma_x\right].
$$
There are no quarks, colour links or independent radial fields. The target is the continuum distribution of **renormalized** pion coordinates at fixed physical scales. We separately test the gap in the vacuum sector.

**The full transfer gap from one pion correlator.** For a finite connected spatial graph and infinite time the transverse pion sum sees the full gap. At fixed temporal coupling a volume-uniform gap is equivalent to a bounded transverse susceptibility. An exponential time weight tests a physical gap under refinement. [Manuscript](gap.md) · [PDF](gap.pdf) · [Independent rotor and two-site calculations](transfer.py)

**After the cutoff is removed**, the lowest level of an approximant can lose its overlap with a fixed physical field. [Theorem 3](gap.md#8-the-gap-of-the-limiting-field-from-one-local-pion) works directly with the surviving correlations. With the common normalization and local moment bounds there, a single nonnegative local pion test still sees the whole vacuum gap. At zero external field the even excited spectrum is bounded below by twice the pion threshold. These conclusions concern the reconstructed spin-field space.

## Matched comparison

On periodic $L^D$ boxes tune the second-moment transverse mass to $m_{2,T}L=2$ and the uniform source to $hM L^D=4$, where $M=\langle\sigma\rangle$. These hold a two-point definition of the axial stiffness fixed. The interaction test uses
$$
        g_4=-\chi_{4,T}/(\chi_T^2\xi_T^D)
           =3( m_{2,T} L)^D (1-\chi_L/\chi_T)/(h M L^D).
$$
Here $\chi_L$ is the longitudinal susceptibility and $\xi_T=1/m_{2,T}$. This is a finite-volume renormalization condition. It does not interpret a second moment as a particle pole.

The [held-out comparison](prediction.json) records the prediction communicated before reading the $48^4$ measurements. It uses the $24^4$ measurement as the input for a doubling step. The leading scalar running and constant-coupling extrapolations differ. Agreement with a finite step does not decide the limiting coupling.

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

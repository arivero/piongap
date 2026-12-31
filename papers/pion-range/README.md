# A compact-spin construction with positive longer bonds

[Read the paper](paper.md) · [PDF](paper.pdf) · [Measured three-column arrays](mass-samples.npz) · [Compare the nearest-neighbour study](../../lattice/pion-spin/)

The [four-dimensional cube comparison](two-cubes.md) counts the scalar components that contribute to the volume-subtracted free energy. [PDF](two-cubes.pdf) · [Calculation](two_cubes.py)

The [interacting square comparison](two-squares.md) bounds the two-dimensional large-volume remainder from one fixed box. [PDF](two-squares.pdf) · [Calculation](two_squares.py)

There is one unit spin per site. The bond kernel $J=(1+b(\mathcal L+a^2m_a^2))^{-1}$ is a massive walk kernel with range of order $a\sqrt b$ in physical units. The scalar Gaussian integral used to evaluate the spin partition function also fixes the conversion of its propagator back to the original pion observable.

The [subsequent scalar reconstruction](../longitudinal-pion/paper.md) answers the density question left at the end of Section 7 for the weakly interacting plane limit with nonzero source. In that case three transverse pion fields suffice to generate all vacuum states. In the Gaussian limits the longitudinal scalar is independent.

- **Sections 2–4** construct Gaussian limits. At $b=B/a$ and $m_a^2=0$, fluctuations of the constrained spins generate a limiting gap $\sqrt{c_D}/B$ in $D>2$. Corollary 2.1 gives the converse when the second-moment mass and stiffness are fixed.
- **Sections 5–7** construct a non-Gaussian limit in two dimensions, prove exponential clustering at weak coupling and compare the interacting and free cases at matched physical readings.
- **Appendix A** shortens the required range, including $b=a^{-\alpha}$ with $2/3<\alpha<2$ in $D=4$. **Appendix B** derives the leading finite-cutoff corrections and compares them with numerical integration. **Appendix C** covers any fixed sphere dimension.

![The physical susceptibility and mass at unit volume for the four-dimensional induced-mass trajectory](mass.png)

## Reproduction

Run from the repository root with Python, NumPy, SciPy, SymPy, Matplotlib, Pandoc and XeLaTeX.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 papers/pion-range/checks.py
python3 papers/pion-range/mass.py
make papers/pion-range/paper.pdf
~~~

The three columns in each archived array are the log weight and the two Fourier intensities divided by their free proposal expectations. The script prints readings with and without a Gaussian control variate. To regenerate all random draws in a new file, run

~~~sh
python3 papers/pion-range/mass.py --generate --samples /tmp/pion-mass-replay.npz
~~~

The integration uses independent Gaussian samples, with the exact change of density from the compact spins. The error bars in the paper refer to the finite-volume simulation. The proof of the limiting physical gap uses a separate covariance bound.

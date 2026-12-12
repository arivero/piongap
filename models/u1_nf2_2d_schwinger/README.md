# Two equal-charge flavours in the Schwinger model

Take $q_u=q_d=1$ in $1+1$ dimensions, real diagonal masses and $\theta=0$. Local electric neutrality fixes total net fermion number to zero and permits nonzero relative flavour number. In the massless continuum the anomaly gives the normalized boson $(\phi_u+\phi_d)/\sqrt2$ squared mass $2e^2/\pi$. Its orthogonal combination is massless. With positive equal light masses the light isotriplet provides the pion channel and the singlet remains a distinct channel. Two-dimensional infrared dynamics matters when taking the mass and volume limits. [Hetrick, Hosotani and Iso](https://arxiv.org/abs/hep-th/9502113) · [Chiral and isospin breaking in the two-flavour Schwinger model](https://doi.org/10.1103/PhysRevD.111.074503)

For $P_\pm=(\bar u i\gamma_5 u\pm\bar d i\gamma_5 d)/\sqrt2$, flavour exchange makes the connected cross correlator $C_{+-}$ odd in $m_u-m_d$. It vanishes identically at equal masses. Splitting the diagonal masses allows neutral singlet–triplet mixing. The relative flavour charge continues to distinguish the off-diagonal mesons. With equal charges the mass matrix can first be put in a mass eigenbasis by flavour rotations, keeping track of the anomalous axial phase in $\theta$.

## Which pion states are complete?

With both Dirac masses zero and reflecting ends, one compact scalar covers the band below $\sqrt{M^2+(\pi/L)^2}$ for $M=\sqrt{2/\pi}\,e$. Include all integer winding numbers to compare all three pion components. The density dictionary is a sine or charged vertex multiplied by a singlet cosine. After projection onto the band each cosine has vacuum matrix element one. Unfiltered products have an extra correlation factor.

The span of **all** triplet products at different times is exactly the flavour theory times the even-occupation singlet sector. Its first extra state beyond the scalar theory costs twice the first singlet energy. The odd singlet requires another source. The large-volume flavour theory is gapless. No positive lower bound on the global gap was needed to identify the band. [Interval proof](../../papers/schwinger-pions/paper.md) · [PDF](../../papers/schwinger-pions/paper.pdf) · [Gauging the difference current](../u1xu1_nf2_2d_schwinger/)

## An exact open two-site comparison

Put both flavours on the even site of a staggered pair, use hopping $t$, and set the exterior electric flux to zero. Work in the sector with one occupied lattice mode per flavour. Let $|0\rangle,|u\rangle,|d\rangle,|ud\rangle$ label which flavours have hopped to the odd site. There is one unit of flux per transferred fermion, so the electric energy is $K n_{\rm odd}^2$. The alternating mass term costs $2m_f$ for a transfer of flavour $f$. Choosing phases so the single hops are $+t$ gives
$$
 H=\begin{pmatrix}
 0&t&t&0\\
 t&K+2m_u&0&t\\
 t&0&K+2m_d&t\\
 0&t&t&4K+2m_u+2m_d
 \end{pmatrix}.
$$
In the one-transfer even/odd flavour combinations the mixing element is exactly $m_u-m_d$. At equal masses the odd vector is an eigenvector of energy $K+2m_u$ and has zero overlap with either zero- or two-transfer state. Mass splitting couples it to the even combination, which in turn couples to both those states. This finite transfer block exhibits the symmetry mechanism. A continuum pion pole and its residue require the pseudoscalar correlator in a sequence of larger boxes. [Reproduce the two-site calculation](two_site.py)

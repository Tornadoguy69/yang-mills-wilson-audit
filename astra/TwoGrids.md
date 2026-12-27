# Exact frequency split with two randomly shifted physical grids

Use the actual translated signed shear and assumptions of [CellAverages](CellAverages.md). This variant removes the aliased frequencies exactly. It yields a strict fixed-step contraction on the complementary signal, and a quantitative bound on the spatial frequencies where that argument stops. No spatial-momentum cone is assumed on a finite thermal lattice.

## A pair of grids

Use the same centered cell averages. Retain two unit grids of these statistics with independent uniform offsets on the $D^3$ fine positions of a unit cube. Record both offsets and integrate against their exact product law together with the Wilson fields. The same offsets are used throughout the periodic volume, including the time direction. The pushforward remains a joint law on a fixed physical grid with two such numbers per cell per integer time and the offset labels. Coarse links may also be retained, as before. Integrating the labels is part of evaluating this law.

Choose a radial smooth cutoff $\chi=\cos\theta$ where $0\le\theta\le\pi/2$, $\theta=0$ on $|p|\le c$ and $\theta=\pi/2$ for $|p|\ge C$, $0<c<C<\pi$. For the desired fine anchor at zero, let $x$ be its signed offset from the center of its containing cell. Apply the subcell reconstruction with coefficients of $e^{ip_0\cdot x}\chi(p_0)/M_D(p_0)$ as in CellAverages. In a fine translation mode $p=p_0+2\pi n$ the multiplier at zero is $R_D(p)e^{-2\pi i n\cdot x}$. Therefore averaging the **linear** mark over offsets gives
$$W_D(p)=\chi(p_0)\,1_{\{n=0\bmod D\}}=\chi(p)$$
using a principal fine representative and extending the cutoff by zero. Boundary choices do not matter as $\chi$ vanishes near the boundary of the coarse frequency cube.

Evaluate the left signed mark from grid one and the right from grid two. Independence of offsets given the field gives exactly the reading of the averaged mark at both ends. Individual cross terms need not be positive. Averaging the same-grid squared reading would **not** remove aliases. No set of $D^3$ grids is stored. The independent label law includes the needed correlations of cell data from the same Wilson configuration.

Use $V_D(p)=\sin\theta(p)$ as the complementary multiplier on the fine translate family. In the full finite-ring measure the spatial Gram form gives
$$F_{\rm reg}(u)=F_W(u)+F_V(u),\qquad F_W,F_V\ge0.$$
The complementary channel need not be measurable from the two coarse grids. Each term is a genuine signed spectral reading since the two real even filters preserve Hermiticity, and each has its own nonnegative sum of matrix entry squares. The equation also holds for the unfiltered separated diagonal. All three normalizations use the same period.

For passing to the ordered limits, the two-grid reconstruction coefficients have uniformly summable tails, including all subcell offsets. For fixed retained indices and offsets use the compact test argument of PhysicalCells, now also on the offset cube. The offset sums are Riemann sums of continuous profile translations and smooth coefficient functions on this compact set. The uniform coefficient tails bound the remainder by Gram Cauchy. In the ordered representation the continuous offset integral kills every nonzero alias. Equivalently use the continuum inverse Fourier kernels of $\chi$ and $\sin\theta-1$, both Schwartz. Their fine-mesh sampled weights with the factor $a^3$ periodize to the finite multipliers by Fourier series since the functions are supported inside the fine frequency zone. Their absolute sums are uniformly bounded. This gives another limit proof, and the identity term is added back for $V$. The [full-circle](FullCircle.md) operator comparison applies to either filtered mark by the Schatten triangle inequality with these weights. Exact additivity is asserted before any non-translation-invariant Hilbert-space projection.

## A uniform bound on the complementary channel

Let $G_W,G_V$ be the two ordered signals, $t=u+4$. Their spectral integrands are multiplied by $\chi^2$ and $1-\chi^2$ respectively. The latter has support at energies at least $\sqrt{m_*^2+c^2}$. Its signal is strictly positive since every contributing shell has positive weight at momenta beyond $C$. Hence
$$\frac{G_V(t+b)}{G_V(t)}\le e^{-b\sqrt{m_*^2+c^2}}\le e^{-bc}<1.$$
For every fixed $q_V\in(e^{-bc},1)$ and every eligible fixed $u$, this gives a positive denominator and a ratio at most $q_V$ for that channel at sufficiently late extracted periods and then sufficiently fine meshes. This uniform constant governs only the complement.

Spatial scaling can be iterated in the response. Set $\chi_j(p)=\chi(2^j p)$ for nonincreasing radial $\chi$ and $j\ge0$. The nonnegative bands $\chi_j^2-\chi_{j+1}^2$ and final remainder $\chi_J^2$ telescope to $\chi_0^2$. Evaluate each low reading by replacing the numerator of the two-grid reconstruction by $\chi_j$. All these tests use the **same** two saved grids. Subtract successive readings, or use the fine-law square root multipliers. For every fixed band the ordered ratio is at most $\exp(-bc\,2^{-j-1})$. This is not a new assumption of independent actions across scales.

## How much signal can reach the smallest bands?

Let $T=t-b\ge4b$. In the actual ordered filtered probability of PhysicalCells, for $0<\delta\le1$,
$$\Pr_t(|p|\le\delta/T)\le(3e^2/7)\delta^3.$$
To prove this, work separately for each positive angular term on each shell and change from energy to radial momentum $r$. The integrand becomes
$$r^{\alpha+1} f(r)\,dr,\quad
f(r)=e^{-T E(r)}(1-e^{-bE(r)})^2/E(r),\quad E(r)=\sqrt{m^2+r^2},\quad \alpha\in\{1,3,5\}.$$
For $r_1\le\delta/T$ and $1/T\le r_2\le2/T$, $E_2-E_1\le2/T$. If $bE_2\le1$, the ratio of the factors after the exponential is at most $(1-e^{-1})^{-2} E_1/E_2\le3$ by concavity. Otherwise $E_1\ge E_2/2$ and monotonicity of the numerator bounds that ratio by two. Thus $f(r_1)\le3e^2 f(r_2)$, including the continuous zero case. Integrate the powers on the two intervals to get a ratio at most $3e^2\delta^{\alpha+2}/(2^{\alpha+2}-1)$. Sum before normalizing.

If $C2^{-J}\le\delta/T$, the final low signal is at most $(3e^2/7)\delta^3 G(t)$. For any fixed $J$ the same upper estimate holds for the finite readings with arbitrary slack after the ordered thresholds whenever the displayed scale condition holds. In particular the tower converges at each fixed separation with a relative error estimate for its entire omitted tail. This suppresses the origin at scale $1/t$. It does not control a fixed physical ball uniformly as $t$ increases.

At any fixed $c$ the opposite behavior holds at late time. The energy infimum of $G_W$ is $m_*$ since the cutoff equals one around zero spatial momentum. The missing $G_V/G$ is exponentially small by the same tilt estimate as CellAverages. Therefore the strict bound on $G_V$ gives no fixed strict ratio for $G_W$. The remaining unresolved inequality is a uniform loss on that low band at fixed $b$. No assumption that $\chi_j$ filters themselves preserve locality or that band energies have a positive common lower edge has been used.

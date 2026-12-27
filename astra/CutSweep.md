# Revealing the original two time cuts in spatial order

## Unfinished checkpoint · 27 December 2026 UTC

* **Proved at finite mesh.** Projection onto one spatial half is bounded by the reflected two-point function with the same periodic normalization. For each seam, the martingale increments of the two-cut forecast are orthogonal and their squared norms sum to the registered reading. This is an identity for the conditional forecast, not equality of that forecast and the shear insertion.
* **Conditional derivations.** The one-sided bound and the moving-window upper bound below use the slab dictionary, ordered separated limits and rotation and spectral inputs of [SlabInnovation](SlabInnovation.md), including the shell estimate at ed425af. These are not consequences of the finite identities alone. The order is mesh, then period, then late separation.
* **Checked.** Separate analytic reviews passed the one-sided reflection argument and the moving-window upper estimate at 571fdd6, including seam-crossing windows and maximization before either limit. Require $F>0$ for the normalized statements, eventually true under the registered hypotheses. See [profile and spectral qualifications](ProfileScope.md). No verification of the missing localization lower bound is asserted.
* **Open.** The remaining 21/25 need not be in one window. A positive lower bound on mass in a window of width proportional to the square root of separation is missing. In particular no SU(2)-specific step excluding a massless comparison has been proved. There is no uniform contraction or mass-gap conclusion.

Use [SlabInnovation](SlabInnovation.md), including its ordered spectral assumptions, alignment and actual signed insertion $f$. Write $A$ for both time cuts, $h=P_A f$, $F=\|h\|^2$, $T=t-b$. This construction never adds observations outside those cuts to the predictors. Its martingale law has an exact total mass, and a one-sided bound follows from the Wilson action. The opposite tail is unresolved.

## A one-sided estimate from the Wilson law

Take $R\ge t/2$ fixed, with aligned lattice planes (rounding outwards if necessary), and $P$ sufficiently large. Let $C\subset A$ be any link data wholly within the **single** spatial half in direction 3 from $-R-P/2$ to $-R$, including tangential links on its two faces. No normal link may cross out. Then in the order mesh first, extracted periods second,
$$
 \limsup\frac{\|P_C h\|^2}{F}\le
 \frac4{25}\left(\frac{t}{2R}\right)^{29/4}.
$$
The same holds on the other side by reflection. The bound is for arbitrary square-integrable prediction from these data, including nonlinear collective functions of links.

Indeed $P_C h=P_C f$. Take $D$ to be the tangential links on both separating spatial planes, including temporal links. The original signed source is entirely in the other half. By Wilson plaquette locality, $P_C f=P_C P_D f$. Reflection $\Theta$ about the nearer spatial plane exchanges the two interiors preserving the weight and fixing the face data. Thus on each actual finite ring
$$\|P_C h\|^2\le\|P_D f\|^2=\langle f,\Theta f\rangle.$$
All quantities have the same partition normalization. Normal links are assigned to the half containing their interior. This uses antipodal spatial planes only in the upper bound. There is no change in thermal circumference.

The registered $12$ insertion is even under this reflection (the signed symmetry and radial profile of [#64](https://github.com/TORNADOG69/yang-mills-wilson-audit/pull/64)). Let $B(s)$ now denote the ordered unfiltered signal at **center distance** $s$ with its common normalization. Since the two equal spatial reflections in the signed product have time offset zero, and the two crossed ones have offsets $\pm b$, the ordered numerator bound is
$$2[B(x)-B(\sqrt{x^2+b^2})],\qquad x=2R.$$
Here rotations of the $03$ plane leave the continuum shear unchanged. Only separated tests at fixed physical arguments are taken. Rounding follows by the compact-translate argument of [PhysicalCells](PhysicalCells.md).

For $\gamma=29/4$ the [shear shell estimate (6)](https://github.com/TORNADOG69/yang-mills-wilson-audit/blob/ed425af/Wilson-Filtered-Shear-Loss-2026-12-18.md) gives decreasing $s^\gamma B''(s)$. Positivity of the Laplace weight gives
$$
 2[B(x)-B(\sqrt{x^2+b^2})]
 \le b^2[-B'(x)]/x
 =\frac{b^2}{x}\int_x^\infty B''(v)\,dv
 \le\frac{b^2 B''(x)}{\gamma-1}.
$$
On the other hand $G(t)=B(t-b)+B(t+b)-2B(t)\ge b^2 B''(t)$ by the triangular average and convexity of $B''$. This proves the bound, with arbitrary slack for sufficiently late periods and fine meshes at each fixed reading. On the surviving low signal replace the normalized forecast by $h_W/\|h_W\|$. By contractivity of projection, the change to the **square root** of this fraction is bounded by the distance between the two normalized forecasts, exponentially small in ordered late time by TwoGrids. This does not assert spatial support of the low mark.

The bound does not apply to the union of the two opposite observation regions or to the variance gained at a distant reveal given earlier observations. The comparison $B''(x)\le (t/x)^\gamma B''(t)$ needs $x\ge t$.

## What the two exteriors can predict additively

Let $\mathcal L$ be the space of functions of the original two cuts restricted to links contained in $[-P/2,-R]$. Reflect by $\Theta_0$ about the source plane at zero. This restriction is deliberate. The shifted half used earlier wraps past the opposite central mirror at $-P/2$ and must be shortened for this argument. Wilson conditional independence at the central antipodal spatial planes gives $\langle z,\Theta_0 z\rangle\ge0$ for $z\in\mathcal L$ by the squared conditional mean formula. The forecast $h$ is even under $\Theta_0$ by the signed symmetry of the registered source and invariance of the time cuts.

For projection onto the closed additive span of $\mathcal L$ and $\Theta_0\mathcal L$, symmetrize every trial function. Its even part has form $z+\Theta_0 z$ before closure. Its squared norm is at least $2\|z\|^2$, and the pairing with $h$ is $2\langle h,z\rangle$. Hence the squared fraction captured additively is at most twice the left fraction, at most $(8/25)(t/(2R))^{29/4}$ in the ordered upper limits. At $R=t/2$ this leaves at least $17/25$ orthogonal to all sums of separate nonlinear predictors. Joint products are **not** included. Neither this remainder nor the one-sided one bounds a later conditional increment from below.

## An exact distribution of the forecast norm

Group links of the two cuts by the direction-3 coordinate of their starting site, using positive link orientations. There are $N=P/a$ layers. Pick a seam $s$ and reveal the layers cyclically in positive order starting there, exactly once. Write $D_{s,j}$ for the difference of conditional expectations just after and just before revealing layer $j$. These nested projection differences are mutually orthogonal at common $s$. The initial mean is zero by symmetry. For each seam,
$$
 p_s(j)=\|D_{s,j} f\|^2/F=\|D_{s,j}h\|^2/F,\qquad
 \sum_j p_s(j)=1 .
$$
Both equalities hold at finite mesh, with no contact norm. The registered mark enters linearly before squaring. The conditional expectations are equivariant under local gauge changes because the observed coordinates are complete links. This remains true for links meeting an endpoint of a revealed interval.

Choose $s$ uniformly among the consecutive layers $S$ between $-P/3$ and $-P/4$ in physical coordinates. Write $p$ for the average of $p_s$. For fixed $R\ge t/2$ and sufficiently large $P$, at each such seam the total mass **from that seam up to** (excluding) the plane at $-R$ is at most the spatial reflection bound divided by $F$. Indeed this prefix telescopes to a single squared prediction norm on a subset $C$ as above. Thus at $R=t/2$ at least $21/25$ of the squared signal remains to be revealed in the ordered limits, with the endpoint rounded outwards. This is a lower bound on the whole remaining sweep.

## Concentration in any moving window

Let $J$ be any cyclic window of $n$ consecutive layers, $L=na$ rounded to a physical width with $L/\sqrt{T}\to\lambda>0$. The window need not be centered and may be selected separately at each cutoff and period. We obtain
$$
 \limsup_{t}\limsup_{P}\limsup_{a}\ \max_J p(J)
 \ \le\ \sqrt{2/\pi}\,\lambda\sqrt{m_*}.
$$
Here the mesh limsup is along the accepted extraction at fixed period, and the other limits are as in SlabInnovation. The result also holds for the low forecast using its own normalizing norm. For any subset of layers the squared norm of its sum of orthogonal differences on the unit forecast changes by at most twice the distance of the two unit forecasts.

For a proof extend the Hilbert space to the direct sum over all seams with counting norm. Use the unitary $(\mathcal U v)_s=U_L v_{s-n}$, where $U_L$ shifts link dependence forward. With $\hat h=h/\sqrt F$, take
$$
 H_s=1_{s\in S}\hat h/\sqrt{|S|},\qquad
 V_s=1_{s\in S}\sum_{j\in J}D_{s,j}\hat h/\sqrt{|S|p(J)}
$$
when $p(J)>0$. They are unit vectors with overlap $\sqrt{p(J)}$. Translation carries the differences at seam $s-n$ to those at $s$, shifting the revealed indices by $n$. Therefore $\langle V,\mathcal U^k V\rangle=0$ for $1\le |k|$ and $(|k|+1)n\le N$, since the two windows are disjoint. This works even if a window straddles the chosen seam. Meanwhile
$$
 \langle H,\mathcal U^k H\rangle=
 \frac{|S\cap(S+kn)|}{|S|}\langle\hat h,U_{kL}\hat h\rangle .
$$
The seam factor tends to one for each fixed $k$ in the ordered period limit. Apply the continuous-test Cauchy bound and transverse Gaussian calculation of SlabInnovation. The zero coefficients are uniform over $J$, so one can use a maximizing window throughout. No divisibility of $P$ by $L$ is needed.

**What remains.** A positive lower bound on the successive upper limits of the maximum window mass would imply a fixed positive marked edge, hence the uniform physical ratio as in SlabInnovation. There is no need to locate the best window in advance or to estimate a prediction in an extra joint boundary law. The one-sided $21/25$ estimate gives no such bound. That mass may in principle be distributed over a number of windows growing without bound. Conditioning on earlier layers changes the conditional response of later ones. In particular, applying the reverse-direction prefix bound to the final differences of this sweep would be invalid.

# The fixed-width obstruction for the actual spatial innovation

Under the [registered and spectral assumptions](ProfileScope.md), no detector of unit second moment supported in a **fixed physical patch at a fixed spatial location** has a normalized response to the innovation bounded below at arbitrarily late readings. This holds even for a positive spectral edge. It also holds on growing centered patches of width $o(\sqrt{T})$ in just one of the two odd directions. It does not preclude a positive continuum response at a single fixed reading.

## The bound

Keep [SpatialInnovation](SpatialInnovation.md) and $T=t-b>0$. In the actual law let
$$
 v=\Delta/\sqrt F=(I-P_C)h/\sqrt F,\qquad h=P_A f,\quad F=\|h\|_2^2.
$$
The same estimates hold for $h/\sqrt F$ and $P_A v$. Both cuts are spatially complete and their projections commute with spatial translations and axial reflections. The signed registered mark is odd under reflections of coordinates 1 and 2 separately through its spatial center by #64. Time filtering does not change either sign. In particular all three vectors are odd.

Let $W$ range over actual raw path functions of norm at most one with support contained in $|x_i|\le w_i(t)/2$ for each constrained axis $i$ in a nonempty subset $I$ of $\{1,2\}$. Require the whole support of each observed link there. Arbitrary dependence on the other axes, the two cut slices or other times is allowed. The bound therefore includes all gauge-invariant tests restricted to these parts of the near cuts. Put $\Gamma_I=\sup_W|\langle W,v\rangle|$ and $\ell_i=\limsup_t w_i(t)/\sqrt T<\infty$ in fixed physical units. Then
$$
 \boxed{\displaystyle
 \limsup_t\limsup_P\limsup_a \Gamma_I^2
 \ \le\ \prod_{i\in I} B(3m_*\ell_i^2),\qquad
 B(x)=
 \begin{cases}
 \sqrt{x(1-x/4)},&0\le x\le2,\\
 1,&x>2 .
 \end{cases}}
$$
Here $m_*$ is the lower energy edge of the ordered marked law. Use the accepted meshes at each suitable fixed period, then the extracted periods, then the late readings. The event and test spaces may vary in all limits. The bound needs no limit of a cut sigma field.

A fixed patch anywhere in a bounded spatial chart fits by enlargement about the origin. For a center at $d_i(t)$ replace the width by $w_i(t)+2|d_i(t)|$. This does not control patches with unboundedly fast center drift. An unrestricted prefix, a detector requiring an entire exterior, or a narrow window only in direction 3 is outside this conclusion.

## The sign is a Wilson inequality

Project $W$ onto the simultaneous odd eigenspaces of the centered reflections in $I$. This preserves the pairing and does not increase its norm. Only the reflected union of the support is needed, inside the same centered slabs. For one such axis let $U$ translate by $L>w_i(t)$, rounded outward to an even number of lattice sites. For every fixed nonzero integer $n$ and sufficiently large period the support of $W$ and that of $U^nW$ lie strictly in opposite halves separated by the plane at $nL/2$ and its antipode. Use the actual rounded displacement in this statement.

Reflection through that plane is translation by $nL$ after the centered reflection. Thus it sends $W$ to $-U^n W$. Condition on all tangential links on the two spatial separators. The two interiors are conditionally independent and mirror distributed by the Wilson law. The shared fields are fixed by reflection. Therefore
$$
 \langle W,U^nW\rangle=-\|\mathbb E[W\mid\text{separators}]\|_2^2\le0 .
$$
For negative shifts one can use symmetry. This works for every square-integrable raw function by conditional Cauchy. It uses the original periodic normalization and no assumptions about clustering.

## Positive Fourier coefficients and a joint estimate

For $\alpha\ge0$ let $r_\alpha(z)=1+\alpha(2-z-\bar z)$ on the circle. Its inverse has nonnegative absolutely summable Fourier coefficients of sum one. For $\alpha>0$ these are
$$
 c_n=(1+4\alpha)^{-1/2}
 \left(\frac{1+2\alpha-\sqrt{1+4\alpha}}{2\alpha}\right)^{|n|}.
$$
Use the constant function at $\alpha=0$. It follows that the quadratic form of $r_\alpha(U)^{-1}$ on the odd supported subspace is bounded by $c_0$ times the squared norm in the ordered upper limit. More explicitly, truncate at $|n|\le k$ and add the omitted coefficient sum times the squared norm. The bound then applies uniformly before taking limits once $P$ is large enough, and the tail vanishes as $k$ increases.

For two constraints take commuting translations $U_1,U_2$ with spacings $L_1,L_2$. Applying $r_{\alpha_2}(U_2)^{-1/2}$ preserves oddness and localization along axis 1, by polynomial approximation in the transverse translations. Apply the first inequality to this new vector and then the second to $W$. Thus for $R=\prod_{i\in I}r_{\alpha_i}(U_i)$,
$$
 |\langle W,v\rangle|^2\le\langle W,R^{-1}W\rangle\langle v,Rv\rangle,\qquad
 \limsup_P\limsup_a\sup_W\langle W,R^{-1}W\rangle\le\prod_i(1+4\alpha_i)^{-1/2}.
$$
This step does not assign any sign to a diagonal translate. Since the projections commute with $R$, the second factor is at most $\langle h,Rh\rangle/F$. Its ordered limit, by the finite translation Gram with the actual radial profile, is
$$
 \mathbb E_t\prod_i[1+2\alpha_i(1-\cos(L_i p_i))]
 \le \mathbb E_t\prod_i(1+\alpha_i L_i^2p_i^2).
$$
Only a finite number of real translations enter this factor at each fixed reading. No continuum momentum relation is imposed before the ordered limits.

## The two momentum constants

With the joint spectral hypotheses of [ProfileScope](ProfileScope.md), the unaveraged shell density in [ed425af](https://github.com/TORNADOG69/yang-mills-wilson-audit/blob/ed425afd21287f04ebc7c3319fcaf6d231f34734/Wilson-Filtered-Shear-Loss-2026-12-18.md) is a positive mixture, up to mass-only factors, of
$$
 p_1^{2d_1}p_2^{2d_2} e^{-TE} U(E)\,d^3p/E,\qquad
 d_i\in\{0,1\},\quad E=\sqrt{m^2+|p|^2},\qquad U=(1-e^{-bE})^2 .
$$
Indeed the massive spin-two entry is $\tfrac12 P_{11}P_{22}+\tfrac16 P_{12}^2$ with $P_{ij}=\delta_{ij}+p_i p_j/m^2$, the scalar term uses $P_{12}^2$ and the null term uses $p_1^2p_2^2$. The four-dimensional radial smear is constant along each mass shell. This calculation would need revision for a general profile.

Integrate the derivative of $p_i p_1^{2d_1}p_2^{2d_2}e^{-TE}U(E) H$ in $p_i$ on one shell, then sum and normalize. There is exponential damping at infinity and the zero of $U$ removes the massless origin boundary. For $H=1,E,p_j^2$ with $i\ne j$ this gives
$$
 T\mathbb E_t[p_i^2 H]
 =\mathbb E_t[(1+2d_i)EH+E p_i\partial_i H+p_i^2 H U'/U].
$$
Here $d_i$ is inside the mixture and $0\le EU'/U\le2$. All moments used exist at late readings by an earlier finite positive Laplace tilt. The tilted energy tends in moments to $m_*$, since outside any fixed edge neighborhood one can bound the numerator by the earlier tilt times an exponentially smaller factor than a subinterval of positive mass near the edge. By [PhysicalCells](PhysicalCells.md), $\mathbb E_t|p|^{2k}=O(T^{-k})$ for fixed positive integer $k$. Hence
$$
 T\mathbb E_t p_i^2\le 3\mathbb E_t E+2\mathbb E_t|p_i|\le3m_*+o(1),\qquad
 T\mathbb E_t[E p_j^2]\le3\mathbb E_t E^2+3\mathbb E_t p_j^2 ,
$$
$$
 T^2\mathbb E_t[p_i^2p_j^2]\le
 3T\mathbb E_t[E p_j^2]+2T\mathbb E_t[|p_i|p_j^2]\le9m_*^2+o(1).
$$
Cauchy with the second and fourth moments bounds the last remainder by $O(T^{-1/2})$.

Take $L_i=w_i+1$ in fixed units. The ordered late upper bound factors as $\prod_i(1+\alpha_i x_i)/\sqrt{1+4\alpha_i}$ with $x_i=3m_*\ell_i^2$. Minimize separately at $\alpha=1/x-1/2$ for $0<x<2$, zero for $x\ge2$, and send $\alpha$ to infinity last at $x=0$. This proves the stated bound. At fixed widths choose $\alpha_i=T$ in the same numerical units before the inner limits for an ordered bound $\Gamma_I^2=O(T^{-|I|/2})$. With both widths fixed and $m_*=0$, choosing $\alpha_i=M T$ and then sending $M$ to infinity yields $T\Gamma_I^2\to0$ in the same order.

In particular a response at least $\delta>0$ on a late subsequence with positive finite root-width coefficients would force $m_*\ge\delta^4/(3\ell_i^2)$ on one axis, or $m_*\ge\delta^2/(3\ell_1\ell_2)$ on two. The conclusion concerns this marked edge under the stated assumptions. No such lower response has been established.

## Coarse tests and spatial support

For a randomized test in a coupling with the original Wilson law, pair $v$ with its expectation conditional on the raw path. This preserves the response and contracts the norm. Apply the bound only when the resulting function is actually supported in the indicated slabs. A uniform $L^2$ approximation error $\eta$ costs at most $\eta$ in response. Gauge averaging of a raw local function acts only on its incident vertices and leaves the pairing unchanged.

In particular use the [11:55 handoff](https://github.com/TORNADOG69/yang-mills-wilson-audit/blob/20ecabe/handoff/STATUS-DOT.md) at its stated scope. At fixed stage the source-free observation cone enlarges support by a bounded physical halo. For the period-uniform regular part one can first truncate at fixed coarse radius including mask halo and section, apply the obstruction, then send radius to infinity using the uniform exponential error. This applies to unit tests or a fixed bounded normalization, with no division by a shrinking norm. The full conditional cap for $a_m^{-4}D_m/R_m.\mathrm{eval}$ may depend on the period. The forced contribution has no such localization here.

A word in complete-cut projections and their orthogonal complements applied to a raw local test may itself require exterior data. For the **linear pairing only**, move that word by adjunction onto $v$. It still commutes with translations and reflections and contracts the norm after $R^{1/2}$. The upper bound therefore survives, including a uniformly bounded sum of absolute coefficients with its corresponding factor. Direct projection onto $C$ pairs to zero. This argument does not cover arbitrary nonlinear postprocessing of nonlocal projections. Nor does it bound the physical ratio by identifying a raw source of divergent contact norm with a unit test.

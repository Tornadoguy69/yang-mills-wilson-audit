# Weighted finite jump at a specified spatial cut link

We test the $J$ in [Dot's 05:33 handoff](https://github.com/TORNADOG69/yang-mills-wilson-audit/blob/3a86a1d/handoff/STATUS-DOT.md) using the spatial sweep estimates. Use [SpecifiedLink](SpecifiedLink.md), including #36, and [FullCircle](FullCircle.md). Here $h$ is a **one-cut** conditional forecast of a fixed signed source or finite contrast of such sources in the same positive time half. In particular the projection of a balanced contrast onto its first cut is allowed. Denote the positive original balanced reference reading by $F_0$. Keep fixed physical buffers on both ends, with the observed cut at the start of the arm. We use only the following properties of Dot's positive tilt as hypotheses. This is a spatial estimate conditional on the tilt dictionary.

Put $d(x,y)=1-x\cdot y$ in unit quaternions. Take $\lambda=.999$, $t=.001$, $\theta=(1-t/4)/2$. The probability kernel $Q$ is a convolution symmetric in Haar, with
$$
 \int e^{-\beta d(n,y)}Q(x,dy)\le e^{-\lambda\beta d(n,x)}
 \quad (|n|=1).
$$
Set $Q_v(x,dy)=e^{v\beta d(x,y)}Q(x,dy)$. Require bounded row masses for $v=t$ and some $v>t$ as in the handoff. We prove
$$
 \sup_e J_e/F_0\to0,\qquad
 J_e=\mathbb E\left[e^{2\theta\beta S(x)}
 \int Q_t(x,dy)|h(y)-h(x)|^2\right].
$$
Here $x$ is one link $e$ in the observed spatial slice, only that link is replaced, $S$ sums its four spatial deficits and $T$ its two temporal deficits. The limit is mesh first, at each fixed reading and sufficiently late fixed period. This claim does not concern a projected mark with additional noncovariant guards.

## Checking the kernel assumptions against the reported convolution

The two bounds follow directly from the reported identity $Q k_\beta=k_{\lambda\beta}$ for normalized $k_b(x,y)=e^{-b d(x,y)}/z(b)$ with $z(b)$ its Haar integral before normalization. Indeed the unnormalized identity has the factor $z(\beta)/z(\lambda\beta)\le1$. Multiply the resulting inequality by $e^{\alpha\beta d(n,x)}$ and integrate in $n$ against Haar. Since $d(n,x)\ge d(y,x)/2-d(n,y)$ by the squared chord triangle inequality,
$$
 z((1+\alpha)\beta)\int Q_{\alpha/2}(x,dy)\le z((\lambda-\alpha)\beta)
$$
for $0<\alpha<\lambda$. The ratio is bounded by the #36 single-link estimate. One can take $\alpha=4t$. This checks the inputs for the specified convolution assuming its existence and symmetry from Dot. We do not use any further temporal-posterior claim.

## Small rotations and the initial endpoint

On $S(x)\le A/\beta$ and angular distance at most $B/\sqrt\beta$, for fixed $A,B$, join $x$ to $y$ by the shorter round geodesic. Cauchy along it and Haar invariance give a bound
$$C e^{2\theta A+6B\sqrt\beta}(B^2/\beta)\mathbb E|\nabla_e h|^2=o(F_0).$$
Indeed for each relative rotation, translating $x$ along that rotation preserves Haar. The Wilson log density changes by at most six times $\beta$ times the traveled angle. Integrate the relative rotation with the bounded row mass, and use the specified-link gradient bound.

On the complementary event split the square into twice each endpoint square. For $h(x)^2$, use the marked four-face estimate in SpecifiedLink with spatial coefficient slightly larger than $2\theta$ but strictly below one. On the long jumps use the row mass at $v>t$ and $d(x,y)\ge2\,\mathrm{angle}(x,y)^2/\pi^2$. This contribution divided by $F_0$ has upper limit tending to zero as $A,B\to\infty$.

## The other endpoint

Swap $x,y$ by Haar symmetry. Its contribution before the factor two is $\mathbb E[h(y)^2 w_e(y)]$ in the original Wilson law at $y$, with
$$
 w_e(y)=\int_{\mathrm{complement}} Q_t(y,dx)
 e^{\beta[S(y)+T(y)-(1-2\theta)S(x)-T(x)]}.
$$
The event still uses $S(x)$, not $S(y)$. For any set of translated links of a single checkerboard color, simultaneous swaps are legal because their incident plaquettes are disjoint. Undoing the swaps in the product and integrating the rotations gives
$$\mathbb E\prod_{e\in I} w_e\le C_{A,B}^{|I|},\qquad C_{A,B}\to0.$$
Indeed bound each complementary integral at the initial endpoint by
$C(e^{-\delta A}+e^{-2(v-t)B^2/\pi^2})e^{(2\theta+\delta)\beta S(x)}$,
with $0<\delta<1-2\theta$, and apply #36 to the distinct faces.

For an envelope, use a Euclidean $1/\beta$ net on the unit sphere of polynomial cardinality. The tilt inequality implies
$$\int e^{\beta n\cdot(x-\lambda y)} Q(y,dx)\le e^{(1-\lambda)\beta}.$$
Taking the maximum inside by summing over the net costs at most a polynomial times $e^2$ for $|x-\lambda y|$. Now $T(y)-T(x)\le 2|x-y|$ and $|x-\lambda y|\ge |x-y|-(1-\lambda)$. Using $|x-y|\le2$ gives
$$
 w_e(y)\le\mathrm{poly}(1+\beta)\exp(\beta[S(y)+2+2(1-\lambda)+2t]).
$$
For $S(y)\le6$ this is at most $N^{2.98}$ eventually since $8.004\gamma<2.98$. Apply the spatial averaging lemma of SpecifiedLink to $1_{S\le6}w_e$, using a fixed stride in the cube to ensure the coloring. Its marked contribution is at most $C_{A,B}\mathbb E h^2+o(F_0)$ in the upper-limit sense.

## Large spatial deficits

A further local estimate is needed since the preceding cap need not hold at $S>6$. For each of the four spatial faces of angles $\alpha_i$ at the link, take its elementary cube on the positive time side. The central temporal face has angle $c$, common to all four. The other four faces in each cube, three temporal and one opposite spatial, have angles $x_{ij}$. These sixteen faces are distinct on a sufficiently fine torus. The cube holonomy identity with transports and the triangle inequality give $\alpha_i\le c+\sum_j x_{ij}$. The same statement holds separately on the negative side.

Write $d(u)=1-\cos u$ for angles. For $\alpha_i>c$, reduce the four other angles to sum $r=\alpha_i-c\le\pi$. Pair averaging cannot increase their deficit sum since pair sums are at most $\pi$. Iterating gives $\sum_j d(x_{ij})\ge4d(r/4)$. With $z=\sin(r/4)$,
$$
 d(\alpha_i)-d(c)-4\sum_j d(x_{ij})
 \le 2\sin(r/2)-16d(r/4)
 \le4z-8z^2-2z^3\le.49 .
$$
For $z\le.18$ use $4z-8z^2\le.4608$ and above that use $1/2-2(.18)^3$. For $\alpha_i\le c$ the initial difference is nonpositive. Summing yields $S\le4E_\pm+1.96$, where each $E_\pm$ counts its common temporal face once and all sixteen other faces. Hence $S>6$ implies $E_++E_-\ge2.02$ and
$$ S+2.008\le.999(S+E_++E_-) $$
since $S\le8$.

Let $M$ be the positive spatial multiplication operator with $M^2=\exp(\beta(S+2.008)1_{S>6})$. In the original transfer normalization,
$$
 \|M K_{2a}\|_{S_{N/2}}^{N/2}
 =\mathrm{Tr}[(M K_{4a} M)^{N/4}]\le Z_P C^{N/4}.
$$
Indeed the trace inserts the squared multiplier every four slices. The preceding bound charges only spatial faces on those slices and their neighbors, and the immediately adjacent temporal slabs. These sets are disjoint across repetitions, including the seam, so #36 applies with 38 distinct faces per repetition and coefficient $.999$. No operator inequality between noncommuting factors is used.

By conditional Jensen from the two-cut forecast, $\mathbb E M^2 h^2$ is at most the squared Hilbert-Schmidt norm of the balanced signed kernel multiplied by $M$ at its observed end, divided by $Z_P$. In each signed term use the first $2a$ of free buffer for $M K_{2a}$, the width-two $X$ slot with exponent $P/2$ and all remaining heat widths with their usual exponents. The reciprocal exponents sum to $1/2$. Thus FullCircle gives $\mathbb E M^2 h^2=O_P(1)$. This constant only needs to be finite in the mesh limit. The contribution from $S>6$ divided by $F_0$ is therefore $O_P(\mathrm{poly}(1+\beta)e^{-.004\beta}/F_0)$, which vanishes. Taking the mesh limit before enlarging $A,B$ proves the jump estimate.

The far-end swap, the marked spatial tilt on the near endpoint and the original cut gradient have different weights. None has been inferred merely from unmarked convergence. The result requires the specified $Q$ properties and parameters. It gives no lower bound on the conditional mass in a spatial window and no uniform temporal ratio.

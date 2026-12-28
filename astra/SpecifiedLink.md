# From dense sweep estimates to a specified spatial link

This addresses the weights in [Dot's 05:33 UTC handoff](https://github.com/TORNADOG69/yang-mills-wilson-audit/blob/3a86a1d/handoff/STATUS-DOT.md). Use the accepted hypotheses of [PrivateChains](PrivateChains.md), [ProfileScope](ProfileScope.md) and the [#36 joint deficit estimate](https://github.com/TORNADOG69/yang-mills-wilson-audit/pull/36).

Use a registered signed source $f$ or a fixed finite contrast of its separated time shifts in the positive half. Write $h=P_A f$ for either one complete spatial time cut or the original two. In particular a projection of a balanced contrast onto one of its cuts is included by the tower property. Let $F_0$ be the original nonzero balanced reference reading at the fixed separation. Require $\mathbb E h^2=O_P(F_0)$ and the same fixed-period boundedness for the spatially differenced profiles below. For the stated sources this follows by projection and the balanced Gram formula applied to each term. The notation $O_P$ permits dependence on the fixed period and reading. All limits below are first in mesh at each sufficiently late fixed period, where $F_0$ has a strictly positive limit.

The coupling satisfies $\beta/\log N\to\gamma=11/(3\pi^2)$ for $N=P/a$. Indeed use Selected.running at the terminal index, scale $\log(1/a)$ and [the slope definition](https://github.com/yang-mills-group/YM/blob/319ecd5274241200b27bb5b143a59133fd670ea6/submissions/openai-20261028/submission/YM/Gauge/Colors.lean). For the normalized fundamental metric the three imaginary quaternion units are orthonormal and each squared adjoint has trace $-8$, giving Casimir eight. In particular $4\gamma<3/2$.

## Spatial averaging without losing a power of the lattice size

Let $h_\alpha$ be the forecast built with the physical forward differences of the bump in the coordinates selected by $\alpha\in\{0,1\}^3$, including $a^{-|\alpha|}$. These profiles converge in the smooth test topology, with support still strictly inside the buffers. The compact family argument of PhysicalCells applies also to the balanced squares of these profiles. PrivateChains gives $\|h_\alpha\|_\infty\le N^5$ eventually. The forecasts of translated profiles are exactly the translates of the forecasts, since the observed complete cuts are translation invariant.

For any Hilbert-valued function $v_z$ on a mesh cube of $n$ sites per side and $\ell=na$, and $\epsilon>0$,
$$
 |v_0|^2\le (1+\epsilon)\operatorname{avg}_z |v_z|^2
 +C_\epsilon\sum_{\alpha\ne0}\ell^{2|\alpha|}
 \operatorname{avg}_z |\partial_a^\alpha v_z|^2 .
$$
Use forward differences with any needed extra sites. In one dimension evaluation at zero is the mean minus the average of the telescoped differences to each point. Thus the correction is $\ell$ times a weighted average of the physical differences with weights bounded by one. Tensor the three identities, separate the mean term by Young and use Cauchy on the other seven. Use $n=\lfloor\ell_0/a\rfloor$ at any small fixed $\ell_0>0$. The cube has $m=n^3\asymp_P N^3$ sites.

Apply this pointwise to the gradient at one specified link $e$ of the translated forecast. By translation invariance in expectation the averages become normalized sums over a translated family of $m$ links acting on $h_\alpha$. By [DenseGradient](DenseGradient.md),
$$
 \sup_e\mathbb E|\nabla_e h|^2/F_0
 \le O_P(N^{-3/2}\log^{9/2} N).
$$
No translation of a pinned gauge or extra localized conditioning event is allowed here. For the original layer sweep, the same proof with **two** transverse directions holds on any new layer, since the prefix is invariant under those translations. The corresponding estimate for the gradient of its increment on a specified fresh link is $O_P(N^{-1}\log^{9/2} N)$ relative to $F_0$. In fact, sum the supremum over transverse positions of the expected squared gradient over all layers, for fresh links in their respective layers. The same bound holds for the sum, since the differenced increments separately telescope in squared norm. It is a bound on variation, not on the sum of the squared increments themselves.

## Averaging nonnegative weights

Suppose translates $w_e$ on the full Wilson field have a common cap $B_N=O(N^{3-\delta})$ for some $\delta>0$, and on each of finitely many classes of translates of comparable positive density
$$ \mathbb E\prod_{e\in I} w_e\le C^{|I|} $$
for every subset. The same argument works for a bounded graph coloring by using a subgrid of fixed stride with its own difference operators, or by summing the positive-density classes. On $m'$ sites of a class, the secant bound on $\exp(tw/B_N)$ and expansion of the product give
$$\mathbb E\exp(t\sum w_e/B_N)\le\exp((e^t-1) C m'/B_N).$$
Choose $t>0$ small. For any fixed $\xi>0$ the probability that the average exceeds $C+\xi$ is at most $\exp(-c_\xi m'/B_N)$. Thus even after multiplication by $B_N\|h_\alpha\|_\infty^2$ its contribution vanishes. Apply the cube inequality to the translated source, multiply by $w_e$ and translate back in expectation. It follows that
$$
 \limsup_a \frac{\mathbb E[w_e h^2]-C\mathbb E h^2}{F_0}\le0
$$
uniformly in the specified link. Indeed after the mesh limit let $\ell_0$ decrease to zero to remove the derivative terms, then $\epsilon,\xi$ decrease to zero. The bounds for the differenced profiles before the cube factors are independent of $\ell_0$. This last statement needs no derivative estimate on the weights.

For a fixed pattern of at most four distinct Wilson plaquettes with deficits $d_i=1-\operatorname{ReTr}U_i/2$ and $0\le s_i<1$, take
$$ w=\exp(\beta\sum_i s_i d_i),\qquad C=\prod_i(1-s_i)^{-3/2} .$$
The cap $e^{8\beta}=N^{8\gamma+o(1)}$ suffices since $8\gamma<3$. Use a sufficiently large fixed spatial stride to ensure distinct translated face sets inside a small physical cube, and apply #36. This works for temporal as well as spatial plaquettes. Because $h$ is cut measurable, replacing $w$ by $P_Aw$ gives exactly the same expectation. This conclusion does not use any temporal tilt kernel.

## Deleting one observed link, including a projected mark

Let $\mathcal G$ retain the whole observed cut or cuts except one link $e$. One may include additional information measurable off $e$. Given all other Wilson links the law of $e$ is a von Mises-Fisher law on the unit three-sphere with exponent $\beta a\cdot U$, $|a|\le6$. Given $\mathcal G$ the law is a mixture with the four spatial staples fixed. Thus for any two component vectors $a,b$, $|a-b|\le4$ from the two remaining temporal staples.

Each component has a uniform Poincaré constant in the round metric. In polar angle $r$ about its mode the radial density is proportional to $e^{\beta|a|\cos r}\sin^2 r$ on $[0,\pi]$. It is unimodal since the log derivative is negative beyond $\pi/2$ and strictly decreasing up to there. For a radial function subtract its value at the radial density maximizer $r_*$ and use Cauchy along the interval from $r_*$, then integrate using monotonicity on both sides. This gives constant $\pi^2$. Apply it to the spherical mean and use the unit two-sphere Poincaré inequality on the angular fluctuations, whose gradient energy is bounded by the full one.

Any two components have common mass at least $c(1+\beta)^{-3}e^{-2\beta}$. In the unit ball there exists $v$ with both $|a|-a\cdot v$ and $|b|-b\cdot v$ at most two. By convex minimax the optimum of the maximum is
$$\max_{0\le t\le1}t|a|+(1-t)|b|-|ta+(1-t)b|\le\max_t 2t(1-t)|a-b|\le2.$$
Extend $v$ to the sphere by an orthogonal component. On a cap of radius $1/(1+\beta)$ both normalized densities dominate $e^{-2\beta-6}$ times Haar. Comparing two component means through the normalized common density bounds their squared difference by twice the sum of their variances divided by common mass. Total variance and the gradient estimate therefore give
$$
 D_{\cal G}^2=\mathbb E|h-P_{\cal G} h|^2
 \le O((1+\beta)^3 e^{2\beta})\mathbb E|\nabla_e h|^2
 \le F_0 N^{-3/2+2\gamma+o(1)}.
$$
Conditioning on further data only reduces the integrated variance. With the full exterior the factor from comparing mixture components is unnecessary.

For one tilted face $w=e^{s\beta d}$ and $\psi=P_{\mathcal G}(h^2)$,
$$
 \mathbb E[w\psi]\le(1+\epsilon)\mathbb E[w h^2]
 +(2+1/\epsilon)e^{2s\beta} D_{\cal G}^2 .
$$
Indeed split $\psi$ into the squared conditional mean and conditional variance and compare the mean to $h$. Since $4\gamma<3/2$, the last term divided by $F_0$ vanishes at each fixed $\epsilon>0$. Thus the same upper comparison with $C=(1-s)^{-3/2}$ holds for this projected mark. This uses all the stated retained links. It makes no claim about projections hiding additional spatial staples. The unweighted spherical angular gradient in Dot's NET mixture bound is also controlled since changing the imaginary direction at fixed radius $r$ multiplies tangent lengths by $r\le1$. The factor $\log(2+\beta)$ is harmless for fixed NET threshold. The argument for the exponentially weighted finite jump is separate.

All results are on the original probability, with no change to the time period. Vanishing mesh errors at each sufficiently late fixed period pass through the subsequent period and late-reading limits. They do not give a positive lower bound on detection in a physical spatial window.

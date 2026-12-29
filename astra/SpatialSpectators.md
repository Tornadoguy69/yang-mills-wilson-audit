# Removing spatial spectator fields and bounding the loss of local tests

Let $\mu$ be the actual cut marginal, $R=P_A\Delta/\sqrt F$, and $(l,r)$ the two sides. For a fixed near-only region replace $\mu$ by its restriction and $R$ by the conditional mean there. The bounded product norm is
$$
 b(\mu,R)=\sup_{|u|,|v|\le1}\left|\int R\,u(l)v(r)\,d\mu\right|.
$$
Allow joint gauge averages as in [SpatialProduct](SpatialProduct.md). The factors before averaging are measurable. We describe when discarded variables are harmless for this norm. No factorization of the Wilson density into a pure Wilson effective action is used.

## Weighted vector cost

Take separable real Hilbert unit-ball fields $x(l),y(r)$ with $c=\langle x,y\rangle$ of the same strict sign as $R$ on its nonzero set. Define
$$
 J=\inf_{x,y}\int |R|/|c|\,d\mu
$$
with zero integrand where $R=0$ and infinite infimum for an empty class. This is a factorization cost for the signed density after arbitrary strictly positive pointwise rescaling. For instance if $\mu=D^2\,dl\,dr$ and $DRw=\langle X,Y\rangle$ for positive $w$, normalizing the fields bounds $J$ by $\int D\|X\|\|Y\|/w$ in product Haar. $w=1$ recovers the signed-only bound of SpatialProduct. With $w=1/D$, the nuclear norm of $R$ in the two marginal probability spaces is also an upper bound by Cauchy, when finite. One need not truncate the positive factor $D$ before rescaling. Shared Gaussian signs and weighted Cauchy give
$$b(\mu,R)\ge(2/\pi)\|R\|_{L^1(\mu)}^2/J.$$
For finite $J$ and nonzero $R$ use an approximating sequence for the infimum. This is only a rounding step.

### Exact invariance

Augment both sides by data $a,b'$ generated conditionally on $l,r$ by local maps $a=A(l,\xi)$, $b'=B(r,\xi)$ of a shared seed independent of $(l,r)$. The response ratio is assumed unchanged, namely $R(l,r)$. The two added fields may be correlated. Both $J$ and the bounded product norm are unchanged. Indeed lifting a test ignoring the additions gives one inequality. Conversely fix a seed and restrict the two test fields along their local maps. For almost every seed the sign condition still holds almost everywhere for the base law by Fubini. Integrate the lower bound for the cost or the upper bound for the absolute pairing over seeds. This proof also works with shared observed seam variables available on both sides.

This removes arbitrary independent positive spectator amplitudes, even with nonflat Schmidt spectrum. On the Wilson cut, choose forests rooted on seam vertices separately on the two sides, fixing only private vertices and keeping **all** transformed nonforest data. The private gauge coordinates are such spectators. Successive solution along each tree disintegrates product Haar into transformed links and independent Haar rotations at the private vertices. The marginal density and $R$ ignore those rotations by gauge invariance. A connected component without a seam can keep one root. No independence of the transformed chord holonomies or relative center sectors follows.

### What fails beyond local generation

For independent fair bits $l,r$, $R=(-1)^{lr}$ has $J=\sqrt2$. The sum of the four sign-aligned inner products is at most $\|y_0+y_1\|+\|y_0-y_1\|\le2\sqrt2$. Jensen gives the lower bound, achieved by orthogonal $y_0,y_1$ and normalized sum and difference on the other side. Now add conditionally fair bits $a,b'$ with $(-1)^{a+b'}=R$ with probability $99/100$. Their four conditional probabilities are strictly positive. A direct sum of the preceding fields and the two bit signs realizes
$$c=\frac{R+(-1)^{a+b'}/2}{\sqrt2+1/2}.$$
Use squared component weights $\sqrt2/(\sqrt2+1/2)$ and $(1/2)/(\sqrt2+1/2)$. This gives $J\le(\sqrt2+1/2)(.99\cdot2/3+.01\cdot2)<\sqrt2$. Positivity of the conditional law alone does not give invariance.

## Restriction to a fixed physical region

Now let $R$ again denote the full normalized near response and $R_0$ its conditional mean on the retained pair $l,r$. Write $Q$ for the conditional law of the omitted variables there. For any locally generated comparison channel $Q_0$ as above, the exact loss is bounded by
$$
 0\le b_{\rm full}-b_{\rm retained}
 \le \mathbb E|R-R_0|+
 2\mathbb E[|R_0|\,\mathrm{TV}(Q,Q_0)].
$$
Replace $R$ by $R_0$ and then replace $Q$ by $Q_0$ in each bounded product pairing. The first inequality uses lifting. The channel error can also be bounded by $2\sqrt{\mathbb E\mathrm{TV}(Q,Q_0)^2}$ since $\|R_0\|_2\le1$. This distinguishes variation of the signed response from unmarked correlations. Neither term is shown small compared with the full response on the physical window. The full response lower of SymmetricTaper can itself vanish. No positive fixed-region floor or continuum contraction follows.

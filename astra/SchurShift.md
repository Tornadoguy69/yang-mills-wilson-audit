# A logarithmic factor cost for the original-period far shift

This strengthens the sufficient factor budget in [Dot's 07:24 comparison](https://github.com/TORNADOG69/yang-mills-wilson-audit/blob/cccd540/handoff/STATUS-DOT.md) for **uniformly bounded scalar predictors near the antipode**. No claim that such an approximation of the actual signed source has been found.

Use physical lengths with the convention $T^s=T_{\rm step}^{s/a}$ by spectral calculus for the positive self-adjoint gauge-projected Wilson transfer. Set $Z=\operatorname{Tr}T^P$ in any consistent common normalization. Take $w=P/4$ aligned. A real bounded root $B$, $|B|\le M$, is supported on the single arc $[0,w]$ with endpoint $X$ at zero. Include the actual stencil, auxiliary pullback and any fixed buffer in the support requirement. Let $Y$ lie at $L=P/2+\ell$, $|\ell|\le L_0$ fixed. Assume $|d|$ bounded with actual lattice positions aligned. Write $g=\mathbb E[B\mid X,Y]$, $F=\|g\|_2^2$ and $F'$ the analogous squared norm with the second cut moved by $d$ on the same ring.

Let $W(x,y)=\langle f(x),q(y)\rangle$ be real and $|W|\le D$ on product Haar almost everywhere, $D>0$. Initially suppose
$$
 R\ge \max(1,\|f\|_\infty\|q\|_\infty/D)
$$
using pointwise Hilbert norms. On a fixed lattice the endpoint law has strictly positive density, so essential scalar boundedness in that law suffices. Use the same function of the displaced endpoint values. We show for $\log R=o(P)$, eventually
$$
 F-F'\le\|g-W\|_2^2+
 C(2MD+D^2)\frac{|d|(1+\log R)}{P}
$$
with a numerical constant. All lengths including $P$ use the same fixed physical units. The parameter inside the little-oh refers to growing physical periods after the mesh limit.

## Schur multiplication on a varying Schatten scale

For a kernel $V$ let $\mathcal M_W V$ denote pointwise multiplication by $W$. On $S^2$ the norm is at most $D$. On bounded operators its norm is at most $DR$ by the map $V\mapsto J_f^*(V\otimes I)J_q$ where $(J_f u)(x)=u(x) f(x)$, and similarly for $q$. These maps act on the full link Haar space. The multiplied operator need not preserve the physical subspace. The same bound holds on $S^1$ by trace duality with the transposed multiplier. Complexify real features. Interpolating between 1 and 2 or 2 and infinity yields
$$
 \|\mathcal M_W\|_{S^p\to S^p}\le D R^{|1-2/p|}.
$$
For example in the trace pairing with two finite rank unit norm matrices in $S^p,S^{p'}$, interpolate their nonzero singular values by raising them to powers $p/p(z)$ and $p'/p'(z)$ with affine reciprocal exponents, keeping fixed the singular vectors in the bilinear trace. The boundary norms are at most one. Three-lines and finite rank density give the estimate. For $W^2$ take tensor squares, replacing $D,R$ by $D^2,R^2$.

Let $A$ be the marked width-$w$ kernel. Path positivity gives $|A(x,y)|\le M T^w(x,y)$ pointwise. Expanding $\operatorname{Tr}[(A^* A)^2]$ by kernels gives $\|A\|_4\le M Z^{1/4}$. No spectral operator order on the signed insertion is used.

For $|\Re z|<P/8$ and $P$ sufficiently large at fixed $L_0$, consider
$$
 H(z)= Z^{-1}\operatorname{Tr}\left[
 \mathcal M_W(A T^{L-w+z}) T^{P-L-z}\right].
$$
At actual shifts this equals the expectation of $B W$ evaluated on the displaced endpoint pair. The path length in the trace stays $P$. Analyticity at fixed regulator follows already in Hilbert-Schmidt pairing. On compact substrips the free real powers have positive macroscopic padding. The one-step kernel is Hilbert-Schmidt and the spectral series and its derivatives converge there for sufficiently fine lattices. Zero modes contribute zero.

## Original-period bound

Set $1/p=(L+\Re z)/P$ and let $p'$ be conjugate. For positive real $r$ the Schatten $P/r$ norm of $T^{r+iy}$ is $Z^{r/P}$ on the relevant padded lengths. Thus
$$
 \|A T^{L-w+z}\|_p\le M Z^{1/p},\quad
 \|T^{P-L-z}\|_{p'}=Z^{1/p'},\quad
 |H(z)|\le MD R^{2|\ell+\Re z|/P}.
$$
The partition powers cancel before any limit. For the second moment of the predictor use the same proof with $A=T^w$, $M=1$ and the multiplier of $W^2$. On the circle of radius $r=P/[16(1+\log R)]$, eventually $|\ell|\le r$, $|d|\le r/2$. The two suprema are bounded by $MDe^{1/4}$ and $D^2 e^{1/2}$. The power series estimate for each difference between $0,d$ costs at most $2|d|/r$ times the corresponding supremum. Applying the shifted projection variational principle to the same predictor gives
$$
 F-F'\le\|g-W\|_2^2+\frac{32|d|(1+\log R)}{P}
 (2MDe^{1/4}+D^2e^{1/2}).
$$

For uniformly scalar-bounded $W$ it suffices that the marginal **second** norm product $a_2 b_2$ grow subexponentially in physical period, uniformly after taking the mesh limit. Truncate each vector radially at $K$ times its marginal second norm. This multiplies the scalar by a number in $[0,1]$ and costs at most $2D^2/K^2$ squared error by a union bound. Now $R=\max(1,K^2 a_2 b_2/D)$ suffices. Use triangle in the approximation error, hold $K$ fixed through the ordered limits, then increase it. Zero factors are trivial. This does not imply the same claim for predictors bounded only in second norm.

In [SpatialFactors](SpatialFactors.md) a list of size at most $\exp(o(P))$ everywhere therefore works for bounded $B$, provided the list predictor is accurate. In particular take the posterior list $p_j\ge e^{-l}$ with $l=o(P)$. The omitted squared residual is bounded by $4M^2 H(c\mid Y)/l$ by Markov on $-\log p_c$. Thus sublinear conditional entropy and small projection error given the code and $Y$ suffice. The dense fine labels fail this list test already at fixed period.

These conclusions concern a bounded surrogate on **one side** of $X$, with the stated alignment and original-period boundary conditions. They do not prove an approximation with this budget, cover arbitrary straddling insertions, or transfer an estimate to the literal shear without controlling the surrogate discrepancy.

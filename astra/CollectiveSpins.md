# Collective spin probes and a failure of Haar truncation

Fix a [DenseGradient](DenseGradient.md) reveal $X$ after $Y$, with $g$ the actual forecast increment. Select $m$ fresh links $S$ of one checkerboard color. The conditional law given all other Wilson links is the product of the $w_i$ there. A probe can have arbitrary coefficients depending on the other observed links, including shared short loops. The estimates here concern **linear spans**, not all measurable functions of the probes.

## Suppression for a prescribed active set

Suppose the allowed spin labels on each selected link are $1,\ldots,K$ (twice-spin, so no constant). In the bath norm the squared distance of $1$ from this one-link space is at least
$$
 \delta_K=\frac{[16(1+6\beta)]^{-2K}}{40(K+1)^2}.
$$
To prove this rotate the bath mode to identity, then conjugation-average the residual. The norm cannot increase. The result is a polynomial of degree at most $K$ in $y=\operatorname{ReTr}(U)/2$ with Haar mean one. For strength $x\in[0,6\beta]$ put $a_0=1/(1+x)$ and $I=[1-a_0,1-a_0/2]$. The bath dominates $1/40$ times uniform probability on $I$. Indeed the normalizing integral of $e^{-x(1-y)}(2/\pi)\sqrt{1-y^2}$ is at most $3a_0^{3/2}$ by the trivial bound for $x\le1$ and the integral of $(2/\pi)\sqrt{2(1-y)}e^{-x(1-y)}$ for $x>1$. On $I$ use $1-y^2\ge a_0/2$ and $e^{-x(1-y)}\ge e^{-1}$. The affine coordinate mapping $I$ to $[-1,1]$ has absolute value at most $8/a_0$ on the original full domain. Each degree-$j$ Legendre polynomial in that coordinate has absolute value at most $(16/a_0)^j$ by its integral formula. Expand in the orthonormal Legendre basis on $I$ and use Cauchy and $\sum_{j=0}^K (2j+1)=(K+1)^2$ to bound the full supremum by $(K+1)(16/a_0)^K$ times the uniform $L^2(I)$ norm. The supremum is at least one.

The tensor product projection of one has squared norm at most $\epsilon=(1-\delta_K)^m$. Thus every probe $v$ in this entire span has squared conditional mean at most $\epsilon$ times its conditional second moment given the full complement. Consequently $\|P_Yv\|^2\le\epsilon\|v\|^2$ and
$$
 |\langle g,v-P_Y v\rangle|^2
 =|\langle b_0,v\rangle|^2
 \le\frac{\epsilon}{1-\epsilon}\|b_0\|^2\|v-P_Yv\|^2.
$$
This controls the projection on the closed centered span with no network count. At $m\delta_K\ge20\log N$ its squared fraction relative to the balanced $F$ is at most $N^{-12+o(1)}$ under PrivateChains. No assertion is made when the displayed threshold is infeasible.

One can instead allow an arbitrary **single total Casimir eigenvalue** $\Lambda$ of $-\Delta_S$, with no fixed spin assignment. For any such probe integrate by parts $k$ times against the conditional product $W$. The norm $\|\Delta_S^kW/W\|_{L^2(W)}$ is at most $(2k D_k\sqrt m)^k$ by the same singleton cancellation as in DenseGradient using two lists. Thus the argument applies with $\epsilon=(2kD_k\sqrt m/\Lambda)^{2k}$ when this is less than one. For $k=\lceil64\log N\rceil$ and $\Lambda\ge4kD_k\sqrt m$ the bound beats the calibrated contact cost. This is Haar Casimir on one color, distinct from the observed weighted generator of DenseGradient.

## Why the linear bounds cannot just be added

Take $m$ plaquettes wholly in the observed layer with distinct private edges $i$ in $S$, one per plaquette. Write $u_i$ for the half-trace, $P_i$ for Haar integration on that link and $A_i=(1-u_i)P_i$, $B_i=I-A_i$. The operators on different indices commute since no other selected edge occurs in the plaquette. $P_i B_i=0$ by single-link Haar centering. These operators respect gauge invariance.

Expand $\prod(A_i+B_i)g$ and retain terms with at least $m/2$ factors $B_i$. The result has at least $m/2$ active selected links in each Haar component. In the omitted terms expand the other $B_i$ as $I-A_i$. The total error in actual Wilson $L^2$ is at most
$$ 3^m\|g\|_\infty (3/\beta)^{m/2} \qquad(\beta\ge3).$$
Indeed any omitted monomial carries at least $m/2$ distinct deficits and the remaining factor after Haar integration is bounded by $\|g\|_\infty$. For a set of $j$ deficits their product has norm at most $(3/\beta)^j$ by [#36](https://github.com/TORNADOG69/yang-mills-wilson-audit/pull/36) at source $\beta/2$ using $x^2 e^{-x/2}\le16e^{-2}$. For $m\gg\log N$ the error beats every inverse power. Centering the resulting approximation by $I-P_Y$ cannot increase that error. Smooth Haar expansions can be approximated by finite ones at each fixed cutoff since the finite density is bounded.

Thus a union of many high-activity supports can reproduce even the actual conditional increment to high precision in the physical norm. This does not contradict the bound for a common mandatory support or a single shell. The weights matter. No positive localization of the remaining signal has been deduced.

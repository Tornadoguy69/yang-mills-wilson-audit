# Spatial codes and the Hilbert factors for a bounded root

Use [Dot's 07:24 comparison](https://github.com/TORNADOG69/yang-mills-wilson-audit/blob/cccd540/handoff/STATUS-DOT.md) at its stated scope. Here $B$ is a bounded local root surrogate, $|B|\le M$, $X,Y$ are the near and far endpoints of that comparison, and $g=\mathbb E[B\mid X,Y]$. This notation is separate from [SpatialInnovation](SpatialInnovation.md). No identification with the calibrated shear or the projected innovation is made. All endpoint pairs and marginals are under the actual original-period law.

At fixed reading and shift, Dot uses $W=\langle f(X),q(Y)\rangle$ with $a_p=\|\|f\|\|_p$, $b_p=\|\|q\|\|_p$. The projection loss under the far shift is bounded above by
$$
 \|g-W\|_2^2+(2|d|/u)(2M a_2 b_2+a_4^2 b_4^2)
$$
for the aligned padded blocks with $u$ of order $P$. Thus arbitrarily small ordered approximation error with $a_4 b_4=o(\sqrt P)$ suffices for a uniformly bounded surrogate. The following results test this cost spatially.

## What a list can retain

For a finite invariant code $c(X)$ let $p_j=\Pr(c=j\mid Y)$, $b=\mathbb E[B\mid Y]$, and $r_j=\mathbb E[B\mid c=j,Y]-b$, taking the residual zero at zero probability. With a list $S(Y)$, take
$$
 W=b+1_{\{c\in S(Y)\}}r_c.
$$
The vectors $(1,e_c)$ and $(b,(1_{j\in S}r_j)_j)$ have $a_4=\sqrt2$ and $b_4^4\le M^4\mathbb E(1+4|S|)^2$. Direct conditioning gives the exact identity
$$
 \|g-W\|_2^2=\|g-b\|_2^2-\mathbb E\sum_{j\in S}p_j r_j^2 .
$$
This allows $Y$ as side information even if the alphabet is huge. A mean square list size $o(P^2)$ suffices for the factor budget. The list must capture the actual variance, which is a separate issue.

## Actual Wilson obstruction for dense labels under the list budget

Take the entire [six-step trace code](SixSteps.md) of a rectangular spatial patch of $X$, with bins of width $N^{-45}$, and $Y$ on the distinct far slice. One recorded elementary plaquette suffices for
$$
 \delta_N=\operatorname*{ess\,sup}_Y\max_j p_j(Y)
 \le C(1+\beta)^{3/2}N^{-45}.
$$
Condition on all links except one edge of the plaquette. This includes $Y$. The uniform cap estimate in [LocalTraces](LocalTraces.md) bounds the trace density given that complement. A label specifies one bin. For a positive-volume physical patch choose $m\asymp_P N^3$ plaquettes in disjoint constant-size cubes with spacing at least four sites. Their selected edges share no plaquette and no chosen elementary trace reads any other selected edge. Conditional on the complement, these edge laws factor. The right side can therefore be raised to power $m$.

The variance captured above the $Y$ baseline is at most $4M^2\delta_N\mathbb E|S|$, which vanishes already in the inner limit at each sufficiently late fixed period under the stated list budget.

More generally let $R=\langle f(X),q(Y)\rangle$ and $e=f/\|f\|$ with zero used at zero. Put
$$
 \delta=\operatorname*{ess\,sup}_Y
 \|\mathbb E[e(X)\otimes e(X)\mid Y]\|_{\rm op}.
$$
Then
$$
 \|R\|_1\le\sqrt\delta\,a_2 b_2,\qquad
 \|R\|_2^2\le\sqrt\delta\,a_4^2 b_4^2.
$$
Conditionally the second moment of $\langle e,q\rangle$ is at most $\delta\|q\|^2$ and the fourth at most $\delta\|q\|^4$. Apply Cauchy. If $f(X)$ lives in the orthogonal block indexed by $c(X)$ then $\delta\le\delta_N$ even with arbitrary weighting and unlimited dimension per block. All such residuals under Dot's budget have vanishing second norm in the inner limit. Shared directions across many labels are not ruled out.

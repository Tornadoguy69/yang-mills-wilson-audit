# Suppression after a dense prefix for paths with many private links

This strengthens the last section of [StraightProducts](StraightProducts.md) for the actual calibrated family. The earlier observation can be an arbitrary dense region on the two original time cuts. No estimate on a vacuum overlap, partition curvature or unnormalized bare two-point denominator is needed. The result still does not control a whole dense right tail.

## Size of the calibrated signed insertion

Use the definitions at revision 319ecd5274241200b27bb5b143a59133fd670ea6. This is a mathematical implication of the stated inputs, not verification of an instance of Accepted. Write $n$ for the schedule index, $a=a_n$, $N=P/a$ for the number of sites per side, and $s_n=\log(1/a_n)$.

1. [AcceptanceSpec](https://github.com/yang-mills-group/YM/blob/319ecd5274241200b27bb5b143a59133fd670ea6/submissions/openai-20261028/checks/AcceptanceSpec.lean) gives the family Makes assumption through its lattice field. [Construction](https://github.com/yang-mills-group/YM/blob/319ecd5274241200b27bb5b143a59133fd670ea6/submissions/openai-20261028/submission/YM/Source/Construction.lean) supplies the selected history and calibrated Based data. Family.beta uses the **terminal** index. By Selected.represents and Conv.band in [History](https://github.com/yang-mills-group/YM/blob/319ecd5274241200b27bb5b143a59133fd670ea6/submissions/openai-20261028/submission/YM/RG/History.lean), $\beta\le2\hat\beta_n=2(\mathrm{bar}+\mathrm{slopeConstant}\cdot s_n)$. The threshold inverse is at most $\sqrt{\hat\beta_n}$ since the monitor is at least one. The [price](https://github.com/yang-mills-group/YM/blob/319ecd5274241200b27bb5b143a59133fd670ea6/submissions/openai-20261028/submission/YM/Gauge/MatrixGroup.lean) and [bare weight](https://github.com/yang-mills-group/YM/blob/319ecd5274241200b27bb5b143a59133fd670ea6/submissions/openai-20261028/submission/YM/Wilson/Law.lean) give the six-staple convention of StraightProducts in fundamental SU(2).
2. Let $r=\mathrm{ref}(4)$ and $v=T.\mathrm{terminal}^{-1}q$ for the fixed registered label. In [Insertion](https://github.com/yang-mills-group/YM/blob/319ecd5274241200b27bb5b143a59133fd670ea6/submissions/openai-20261028/submission/YM/Source/Insertion.lean), apply Based.back, not front, to the coordinates of this one $v$. By reads and bare_coord they begin at $q$ at $r$ and end at $v$ at $n$. Thus
$$
 \|v\|_1\le\|q\|_1\prod_{m=r}^{n-1}\mathrm{columns}_{m+1}.
$$
The [coordinate size](https://github.com/yang-mills-group/YM/blob/319ecd5274241200b27bb5b143a59133fd670ea6/submissions/openai-20261028/submission/YM/Labels/Reference.lean) is the sum of absolute values. The log of the product is at most $\sum_{m=r}^{n-1}(s_{m+1}-s_m)/J_{m+1}^2=o(s_n)$ by Calendar.Fits.logCost and deep. Indeed all other summands inside that logarithm are positive by the stage conditions. The [scale increment](https://github.com/yang-mills-group/YM/blob/319ecd5274241200b27bb5b143a59133fd670ea6/submissions/openai-20261028/submission/YM/Lattice/Scale.lean) is the log of the block factor, which is at least three before taking the log. Split off a finite prefix and bound the remaining inverse squares by any positive tolerance.

3. The initial cylinder uses $a^{-4}$ and scales the finite list of coordinates by fixed powers of the threshold inverse. Their maximum cost is polynomial in $1+s_n$. The [local section](https://github.com/yang-mills-group/YM/blob/319ecd5274241200b27bb5b143a59133fd670ea6/submissions/openai-20261028/submission/YM/Source/Local.lean) is a fixed linear map into polynomials on a fixed compact stencil. Its sup bound in terms of coordinate size is independent of the torus. The registered bumps have bounded absolute mesh sums with the $a^4$ quadrature factor per insertion, by fixed compact support and bounded height. Thus for the actual later-minus-earlier path insertion, including all calibration factors,
$$
 \|f\|_\infty\le a^{-4}\exp(o(s_n)).
$$
This is a contact upper bound, not a bound on the normalized forecast divided by a vanishing bare scalar. We use it only against a much smaller damping factor.

## Conditional gain

Let $Y$ be any earlier observation on the two cuts supported by a specified subset of links. Observe additionally $M$ ordered path products $W_j$. Each path must have at least $L$ private links outside the earlier subset, each traversed once in that path and absent from every other path. All nonprivate parts may overlap and may run through the earlier region. Paths may turn. Time-cut spatial links only are used. Choose
$$L\ge60(1+4\beta)\log N.$$
Then uniformly over these choices,
$$
 \|P_{Y,W}h-P_Y h\|^2/F\le N^{-6+o(1)}
$$
in the inner mesh limit at every fixed reading and sufficiently late fixed extracted period. Constants in the asymptotics can depend on the period and reading. The cost is for the **whole joint block**, including products across the two cuts.

To prove it, color individual private links by orientation and transverse parity using positive representatives on the even torus. For each Fourier label list select the color maximizing the total label sum over private occurrences. At least $L\sum_j l_j/6$ is selected. Condition on the complement of just these selected links, which includes $Y$ and the support of $f$. Independence and the SU(2) bound of StraightProducts still apply with intervening fixed unitary factors, also for inverse traversals. With $q_0,\eta$ there, the density of $W$ given $Y$ differs from one by at most $\eta$, and the signed density with mark $f-P_Y f$ has absolute value at most
$$\eta\,\mathbb E[|f-P_Y f|\mid Y].$$
The signed constant vanishes by centering. Conditional expectations of all coefficients can be taken simultaneously using a countable matrix coefficient basis. Divide by the ordinary density and integrate the square to get
$$
 \|P_{Y,W} h-P_Y h\|^2\le
 \frac{\eta^2}{1-\eta}\,\mathbb E\operatorname{Var}(f\mid Y).
$$
Here $P_Dh=P_Df$ for all observations $D$ on the cuts. Now $q_0\le N^{-10}$ and $M\le6N^3/L$, so $\eta=O(N^{-7})$. The variance is at most $N^{8+o(1)}$ at fixed $P$. The mesh limit of the original same-period $F$ is strictly positive at sufficiently late extracted periods under [the registered assumptions](ProfileScope.md). This proves the claim in the stated order. Larger multiples than 60 give arbitrary fixed inverse powers. The width threshold in physical units is $O(a\log^2(P/a))$ at fixed period, tending to zero.

The same estimate is summable over $O(N^3)$ qualifying reveal blocks in a fixed order, even with other intervening observations. Each block needs its own private links absent from its past. The bound also applies to the whole sum of these squared gains on the surviving low channel in the ordered late limit. Indeed the chosen martingale differences are orthogonal, so the change in their summed fraction is at most twice the distance between the normalized full and low forecasts. No claim of smallness for the intervening observations is made.

## Individual reveals on long chains

Suppose now $Y$ consists of actual previously revealed links. In the graph of earlier and new links on the two cuts, consider mutually edge-disjoint new chains, each with at least $L$ links, with distinct internal vertices of degree two, disjoint from every other chain internally. Endpoints may be shared or coincide. There are no incidences with older links at internal vertices. One may include all other data in $Y$ before revealing these chains.

Revealing **all individual links** on the chains gives the same conditional prediction as revealing only their products. Indeed the unobserved internal vertex gauges fix $Y$ and act transitively on the factorizations of each ordered product. Fixing all but the final edge to identity by successive internal vertex gauges gives a representative depending only on that product. The law and the target are gauge invariant, so conditional projection is invariant under these actions by averaging. This gives equality of predictors, not independence of factors within a chain. Unattached trees and dangling trees with at most one attached root can be stripped exactly by the same leaf argument.

Consequently the sum of squared martingale gains from revealing all such chains, in any order **after** the retained graph, obeys the same relative bound. Equivalently one may delete them from a single prefix before computing its prediction at that cost in squared norm. This applies to separate prefixes with their own graphs. It does not bound gains obtained by adding short edges after a chain has already been observed.

In the dense layer sweep, removing dangling trees and long degree-two chains leaves an extensive graph containing many short loops and vertices of high degree. The estimate gives no bound on products assembled from that graph with no long private portions. It neither confines the $21/25$ remainder to a square-root window nor proves a positive physical loss.

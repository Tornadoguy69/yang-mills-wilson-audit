# Returning moving responses to the original shear on near data alone

Use [SpatialInnovation](SpatialInnovation.md) with $v=(I-P_C)h/\sqrt F$ and the spectral and registered convergence hypotheses of [ProfileScope](ProfileScope.md). Write $T=t-b$. This construction reads only near-cut links in a physical patch. It needs neither off-cut separators nor a partition shape hypothesis.

## Moving tests

Fix $L>0$. At each reading take a deterministic reveal order on any near patch in $\sqrt T Q$, $Q=[-L,L]^3$. Start with the trivial field, then reveal e.g. both near cuts cell by cell. Write $D_j$ for the projection differences. The number of cells can grow arbitrarily with the reading but is fixed before the mesh and period limits. Take deterministic $z_j\in Q$, for instance the rescaled centers of cells being revealed. Write $v_z=U_{\sqrt T z}v$ with lattice rounding.

Consider
$$
 B^2=\sum_j\|D_j v_{z_j}\|_1^2,\qquad
 A^2=\sum_j\|D_j v_{z_j}\|_2^2.
$$
All translations use the actual period, both original cuts, and the full signed insertion with its profile. The near-only tests may have arbitrary dependence on previous observations. The filtration stays fixed as the source moves.

We prove $A$ stays bounded in the ordered upper limits, uniformly in late readings. A positive ordered lower on $A$ transfers to unit-second-norm capture of $v$ on one enlarged near patch. A positive ordered lower on $B$ transfers to a test bounded by one. For order $T^{3/2}$ cells it would suffice to prove first norms at least $cT^{-3/4}$ for a positive fraction of them.

## An estimate independent of the number of cells

Take $W_j$ in the difference spaces with $\|W_j\|_2\le1$. By orthogonality $Rg=(\langle W_j,g\rangle)_j$ is a contraction to Euclidean space. On every finite list of shifts, the Gram of $Rv_z$ is dominated in positive semidefinite order by that of $U_{\sqrt T z}h/\sqrt F$. Indeed $R$ and $I-P_C$ contract, and $P_C$ commutes with translations. The latter Gram converges by the registered separated translation dictionary to that of $e_z(p)=e^{i\sqrt T z\cdot p}$ in the normalized shell law of [PhysicalCells](PhysicalCells.md), using the real part of the complex inner product.

Include the points $z_j$ and a finite net specified below. On any successive limiting subsequence of the bounded finite arrays $Rv_z$, the limit has the form $J e_z$ at all listed points, for one real-linear contraction $J$. Gram domination defines it on their span with null relations preserved. Extend by zero on its orthogonal complement. This works also on successive subsequences realizing a limsup. No limiting conditional projection or lattice momentum moments are needed.

## Selecting a common shift

In the limit arrays set $y_j=Je_{z_j}$, $M=\max_j\|y_j\|_2$ and $S=(\sum_j |(y_j)_j|^2)^{1/2}$. In fact the original list of shifts suffices. Put
$$
 E=\tfrac32 L^2(\mathbb E_t|\sqrt T p|^4)^{1/2}.
$$
For every integer $l\ge0$,
$$
 S\le 2\,2^{3l/2}M+
 \left(2+\frac{15/2}{1-2^{-1/2}}\right)2^{-l/2}E.
$$
To see this, any family $u_j$ in a common rank-$r$ subspace satisfies
$\sum_j|(u_j)_j|^2\le r\max_j\|u_j\|^2$
by projecting the coordinate vectors onto that subspace and taking the trace. Subdivide $Q$ into $8^k$ dyadic cubes at level $k$. Approximate $e_z$ on each by its affine Taylor polynomial at the cube center. The phase remainder $|e^{is}-1-is|\le s^2/2$ gives norm error at most $2^{-2k}E$. Applying $J$ produces approximants of rank at most $4\cdot8^k$ over the real field. At level $l$ their maximum norm is at most $M+2^{-2l}E$. Differences between successive levels $k,k+1$ have rank at most $36\cdot8^k$ and norm at most $(5/4)2^{-2k}E$. Sum their diagonal norm bounds from $k=l$ onwards. This proves the inequality, without a factor counting the cells.

By PhysicalCells, $E$ stays bounded at late readings. Thus $S$ is bounded, and for $S\ge\eta>0$ a sufficiently large fixed $l$ forces $M\ge \eta/(4\cdot 2^{3l/2})$. These estimates pass with arbitrarily small slack to the actual finite arrays at each fixed reading for sufficiently late periods and then sufficiently fine meshes. Otherwise extract successive violating subsequences in the finite arrays and apply the same estimate. At zero marked edge $E\to0$, so $l=0$ suffices for the vanishing implication.

## Actual near-only witnesses

For the second norms take $W_j=D_j v_{z_j}/\|D_j v_{z_j}\|_2$, or zero for a zero increment. Then the diagonal statistic is $A$. For first norms take $W_j=D_j\operatorname{sgn}(D_j v_{z_j})$. Now the diagonal is $B$ and the conditional range at each reveal has length at most two. All are gauge invariant by equivariance of restriction and invariance of the original Wilson measure. Both constructions use only earlier and current near observations as sample inputs.

At a common maximizing shift $z$, take coefficients proportional to $Rv_z$ with unit Euclidean norm. The corresponding sum of $W_j$ has second norm at most one and response $\|Rv_z\|_2$. In the first-norm construction conditional Hoeffding along the original reveal order gives moment generating function at most $e^{s^2/2}$. For any fixed lower margin $m>0$ on the response, clip symmetrically at $D$ with $2e^{-D^2/4}\le m/2$. Cauchy and the integrated tail as in GuardArray give response at least $m/(2D)$ after dividing by $D$. Finally translate the chosen test back by the inverse of the actual rounded shift. Its response now pairs with the original $v$ and its support lies in $2\sqrt T Q$ up to the bounding link and rounding allowance. This uses no sample data off the near pair.

At zero marked edge even $A$ must vanish in the ordered late upper limit. Indeed each common-shift vector norm is bounded by the supremal unit-second-norm near response on that enlarged patch, uniformly over shifts by translating back. [OddAperture](OddAperture.md) forces this supremum to vanish. Use the diagonal estimate at $l=0$.

The missing Wilson lower is on the moving increments themselves. In particular a positive earlier source overlap on its own gives no first-norm increment after the preceding observations. We have not shown a nonzero lower for either sum, or a uniform physical ratio.

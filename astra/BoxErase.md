# Deleting a connected spatial box

Work on the short ring with $K,N$ and geometry as in [GaussianErase](GaussianErase.md). Take a cut cube $[0,r]^3$ with $r\ge3$. Retain the exterior and boundary graph (all links contained in boundary faces), jointly denoted by $U$. Omit all other cut links in the cube, in all three directions. For sufficiently large $K$ and
$$r^4\log^2(2K)\le K,$$
there is a survivor-only decoder with affinity loss $O(r^6/K^2)$ against the actual joint law of the full cut and the remote cut. In particular the cube may grow in lattice units. This is an estimate of information carried by the deleted region about the remote cut given its surroundings, measured by square-root distance.

## Stencil and frame choice

We use the trial of [LocalScore](LocalScore.md) and one more bound on its plane kernel,
$$\|a_e\|_1=\|h D e\|_1\lesssim\log^2(2K).$$
As in GaussianErase, $h=s b_0+2(I-T)b_0$. The spatial difference of $s b_0$ has bounded mass. For the other term, translation of $\nabla H^j$ by $x$ changes it in absolute mass by at most $C|x|_1/(1+j)$ by telescoping with second differences. Since $T$ has mass deficit $O(1/\sqrt N)$ and first moment $O(\log(2N))$,
$$\|(I-T)\nabla H^j\|_1\lesssim\frac{\log(2N)}{1+j}+\frac1{\sqrt{N(1+j)}}.$$
Sum over $j<2K$.

Take a boundary graph tree of depth $O(r)$, for example a shortest-path tree from one corner. Attach all interior vertices to the left boundary along direction one. Denote these added forest links by $T_f$ and the remaining omitted links by $S$. Crucially $S$ includes the right axial exits. Change coordinates on the cube by this tree, with a root on the boundary. Conditional on the survivor values the forest links have independent Haar law, independent of the gauge-fixed $S$ variables and the remote cut. In fact product Haar is unchanged on the non-tree variables for fixed tree links, and changing the interior frames is an exact gauge symmetry leaving the exterior and the remote cut invariant. Boundary frames depend only on $U$ and can be used on the cube without changing any exterior variable in the stored data. Thus a decoder can restore $T_f$ by fresh Haar and invert the frames.

For each $f\in S$ write $z_f=\sqrt\beta\log X_f^{\rm tree}$ in this common frame. Every finite moment norm of $z_f$ is $O(r^2)$ by filling the corresponding tree loop with $O(r^2)$ faces, then applying #36. The same bound holds for scaled boundary edge logs in the tree frame. The probability that any $|z_f|\ge\pi\sqrt\beta/2$ is at most $C r^5\exp(-c\beta/r^4)$ by a union bound on the fillings.

Transform the three components of the normalized target score and its trial together to the tree root by the adjoint action at the target origin. This preserves the root mean square vector error and gives precisely the left score for that non-tree edge since the tree transport does not depend on it. For each spatial face inside the cube use the tree frame at its base instead of the transported frame in the trial. The two routes differ by a loop of length $O(r)$, so this costs $O_{L^2}(r^2/\sqrt\beta)$ per scaled face by Hölder.

For each face outside the cube the links of that face are retained. A coordinate path from the target to its base can be chosen with monotone lifted coordinates. After first leaving the cube it never re-enters. Replace the part up to its last boundary vertex, including the initial root-to-target path, by a boundary tree path. If the base is on the boundary just use its boundary tree path. The changed loop again has length $O(r)$ and costs $O_{L^2}(r^2/\sqrt\beta)$ per face, independent of the distance to the remote face. The determinant of the frame rotation is one. The modified exterior contribution is now a function of survivors only. These comparisons take place on the original law, and the stencils fit in the lifted torus by the geometry assumption.

In the common tree frame a scaled interior face imaginary part is its linear curl in the scaled logs with root mean square error $O(r^4/\sqrt\beta)$. This follows by expanding each of the four unit quaternions to first order, bounding the remainder by the sum of squared log lengths and using fourth moments. Boundary logs contribute to a survivor-only linear term. With $M$ the principal compression of $A=D^*hD$ to $S$, tensored with color identity, we obtain
$$\|1_{\mathcal B}(\nabla_{z_e}\log p(z\mid U,Y)-l_e(U)+(Mz)_e)\|_2
\lesssim K^{-1}+r^4\log^2(2K)/\sqrt\beta\lesssim K^{-1}.$$
Here $\mathcal B$ is the product of the same half-radius balls as in GaussianErase. Passing to Euclidean scores costs $O((1+r^2)/\sqrt\beta)$ as before, using fourth moments of the true normalized edge score. All terms involving the omitted forest disappeared in tree coordinates.

## Axial exits and the inverse precision

Extend a variation on $S$ by zero, and write $E=\|Dv\|_2^2$. For every transverse link line the left endpoint value vanishes. Through layers $1,\ldots,r-1$ the increments are the $1i$ curls because the axial links there are fixed. Thus the transverse squared norm is at most $r^2 E$ by Cauchy, and that on the last interior plane is at most $r E$. On the final interval the transverse value at the right boundary is zero. The spatial gradient of the axial exit field is determined by the last curls and the last interior transverse values. Its squared norm is at most $2(1+r)E$. The exit field vanishes at its transverse boundary, so one more partial sum gives squared norm at most $2r^2(1+r)E$. Therefore
$$\|v\|^2\le5 r^3 E.$$
Frequencies with $s<1/K$ carry at most $\|v\|^2/K$ of $E$. On the remainder $h\ge(1-e^{-1/12})^2$ by the high-pass polynomial and the subprobability multiplier bound. Since $r^3/K\to0$, $M\ge c r^{-3}I$.

Apply the conditional Gaussian argument of GaussianErase with this precision and linear term $l(U)$ on the product of balls. The bound is $O(r^3)$ for the auxiliary Poincaré constant, $O(r^3)$ for the number of scored links, and $O(K^{-2})$ per squared error, plus the exponentially small tail. This proves the stated affinity loss. All tree-frame inputs transform by the same root conjugation, and fresh Haar restores the original gauge-orbit variables. Two independent decoders on the two endpoints cost $O(r^3/K)$ in absolute purity angle by the triangle and contraction arguments there.

## Range

With logarithmic coupling growth the allowed physical radius $ar$ tends to zero. Disjoint boxes with disjoint stencils can be treated together by the same score proof with block diagonal precision and additive affinity error bound. This does not give control for a tiling at fixed physical resolution. No product structure of the surviving action is inferred.

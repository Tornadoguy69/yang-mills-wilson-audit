# Spatial capture with centered boxes on the original time cuts

Use [SpatialInnovation](SpatialInnovation.md), its literal signed mark $f$, $h=P_A f$, $k=P_C f=P_C h$, $v=(h-k)/\sqrt F$, $F=\|h\|_2^2>0$ on the actual Wilson torus. Keep the complete antipodal near cuts and actual non-antipodal far cuts. The displacement to the far cuts is fixed and positive in physical units. Below $T=t-b$ as in [SlabInnovation](SlabInnovation.md).

We obtain three-dimensional orthogonality and concentration **without a partition shape hypothesis** for a class of raw tests using a local space-time boundary. It costs off-cut data. This is not a near-only assertion.

## Finite box projection

Choose a fixed physical rectangular box straddling a near cut. Alternatively use the union of one such box at each near cut, with the same spatial footprint. Choose time half-width strictly below the displacement to the far cuts. Round on lattice planes with clearance. For a box set $D$ let $B$ be its separator, $I$ its open interior and $O$ the exterior including $B$. Use link sets. For example take links with an endpoint strictly inside as $I$, use all other links in plaquettes meeting $I$ as $B$, and let $D=I\cup B$. Allow the one-link halo in every spacing and clearance. Write $P$ with a subscript for conditional projection on the indicated links.

Each plaquette meeting $I$ reads only $D$. Haar integration gives conditional independence of $I$ and $O$ given $B$, with the exact Wilson conditional distribution inside. Thus
$$
 Q_D=P_D-P_B,\qquad
 \mathrm{ran}(Q_D)=L^2(D)\cap L^2(O)^\perp,\qquad
 Q_D h=P_{B,A\cap I}h-P_Bh,\qquad Q_D k=0 .
$$
The third equality integrates the exterior near data given just $B$. The ranges are nested when both $I$ and $D$ increase, so the squared projection norm is nondecreasing. The statements use no boundary gauge fixing. All projections of invariant functions are invariant by equivariance of restriction and invariance of the original law.

For $|b_D|\le1$ measurable on $B,A\cap I$ set $W=b_D-P_B b_D$. It depends only on these same links. Then
$$
 \langle v,W\rangle=\langle Q_D h,b_D\rangle/\sqrt F,\qquad
 \sup_{b_D} \langle v,W\rangle=\|Q_D h\|_1/\sqrt F .
$$
The sign of $Q_Dh$ is an admissible invariant function for the unrestricted local supremum. Evaluating it may involve integrating exterior variables in the law. No exterior configuration is supplied to the test. For nested $D\subset D'$ the smaller first norm is at most twice the larger since $Q_D=Q_D Q_{D'}$ and $\|Q_D\|_{1\to1}\le2$.

## Exact collective gain

Take a grid of boxes whose interiors are separated and whose boundaries avoid every interior. Conditional on the common exterior $O_*$ the variables $W_j$ are independent, centered and in intervals of length at most two. For any $\sum a_j^2=1$,
$$
 S=\sum a_j W_j,\qquad
 \mathbb E[e^{sS}\mid O_*]\le e^{s^2/2},\qquad \|S\|_2\le1 .
$$
Indeed each conditional logarithmic moment generating function has zero initial value and slope, and second derivative at most one by the tilted variance bound. In particular if $c_j=\langle v,W_j\rangle$, choosing $a=c/\|c\|_2$ for $c\ne0$ proves
$$
 \sum_j\|Q_{D_j}h\|_1^2/F\le\sum_j\|Q_{D_j}h\|_2^2/F\le1
$$
where the squared-norm bound follows from orthogonal ranges. If $\|c\|_2\ge\eta>0$, clip $S$ at $\pm M$ to get $S_M$. Subtract its conditional mean given $O_*$, which here reads only the box boundaries by the product conditional law. This re-centering contracts the error against $S$ in second norm. The squared clipping error is at most
$\int_M^\infty 4u e^{-u^2/2}\,du=4e^{-M^2/2}$.
Choosing $2e^{-M^2/4}\le\eta/2$ and dividing the centered result by $2M$ gives a test bounded by one with response at least $\eta/(4M)$, exactly orthogonal to $k$. This construction uses only the union of the indicated boxes.

## Critical response and its propagation

Fix box dimensions and lattice-rounded physical spacings $L_i$ with strict slack over all spatial extents, $i=1,2,3$. For each fixed finite collection of distinct grid translates, orthogonality is exact once $P$ is large and $a$ sufficiently small. In the proof of [OddAperture](OddAperture.md) use all three resolvents with $\alpha_i=T$ in fixed units. Now **every nonzero grid translate**, including diagonal ones, pairs to zero with $W$. Hence for $\mathcal R=\prod_i r_T(U_i)$ the nonnegative absolutely summable inverse coefficients give
$$
 \limsup_P\limsup_a \langle W,\mathcal R^{-1} W\rangle\le (1+4T)^{-3/2}.
$$
Truncate the three Fourier series at each fixed reading first, bound the tail by its coefficient sum, then lift the truncation after the inner limits. The estimate is uniform over the test. For the other factor use commutation with $I-P_C$ and the registered translation Gram of $h$. Under the [spectral hypotheses](ProfileScope.md), with $\mathbb E_t$ the ordered normalized shell expectation, this gives
$$
 \limsup_P\limsup_a|\langle W,v\rangle|^2
 \le (1+4T)^{-3/2}\mathbb E_t\prod_{i=1}^3(1+TL_i^2p_i^2)=O(T^{-3/2}),
$$
$$
 \limsup_P\limsup_a |\langle W,(U_z-I)v\rangle|^2
 \le (1+4T)^{-3/2}|z|^2\mathbb E_t\left[|p|^2\prod_{i=1}^3(1+TL_i^2p_i^2)\right]
 \le C^2 |z|^2 T^{-5/2}.
$$
The last bound requires the **eighth** spatial moment. Both follow from [PhysicalCells](PhysicalCells.md). Translations $z$ are fixed physically at the chosen reading. At zero marked edge the first bound improves to $o(T^{-3/2})$: use $\alpha_i=M T$ for fixed $M>0$, apply the same moment estimates with $\mathbb E_t E^k\to0$, and increase $M$ last.

Consequently suppose a fixed box admits response at least $cT^{-3/4}$ at arbitrarily late readings, uniformly for sufficiently late periods and then fine meshes. The same signed response with at least half the constant holds on all its translates in a cube of side $\epsilon\sqrt T$ for sufficiently small fixed $\epsilon>0$. This uses the second estimate for the finitely many shifts at that reading, with eventual slack. The grid has order $T^{3/2}$ sites, so the normalized equal sum has response bounded below independently of the reading. The bounded clipping construction applies. Conversely a positive sum of squared responses on a grid of this size requires some site at that order. No thermal limit or diagonal comparison was used.

The hypothesis would exclude zero marked edge by the preceding bound. It is **unproved**. The calibrated dictionary, joint spectral inputs and ordered limits remain required. Projecting a test onto all near cuts can import exterior data and change its innovation pairing.

## Signed cancellation

For $b_D$ on the interior near links alone the missing estimate concerns
$$
 \sqrt F\,\langle v,W\rangle
 =\mathbb E[f b_D]-\langle P_Bh,P_B b_D\rangle .
$$
In fact if $f$ lies outside the box then $\mathbb E[fW]=0$ exactly. Replacing $h$ by $f$ inside the centered response would erase the effect under study.

Here is an exact obstruction to a lower bound from the first term and screening alone. Take spins $X,r,D_+,D_-$ with positive weight
$$
 \prod_{\sigma=\pm}(1+jXD_\sigma)(1+lD_\sigma r),\qquad 0<j,l<1 .
$$
Attach to $r$ two independent binary Markov chains conditional on $r$, one per arm, with two steps of correlation $0<\rho<1$ each. The near pair is $(X,r)$ and separator is $(D_+,D_-)$. The arms are mirror distributed and independent given the near pair. Use a far independent symmetric spin. Take $f$ equal to the later minus earlier spin of the positive arm and $b_D=-X$. Then
$$
 h=(\rho^2-\rho)r,\qquad k=0,\qquad
 \mathbb E[f b_D]=\rho(1-\rho)\frac{2jl}{1+(jl)^2}>0.
$$
But $h$ is exterior, so $\langle h,W\rangle=0$. The entire first term is accounted for by the separator. All interior transitions have full support. This is a finite conditional model, not a Wilson counterexample. It isolates precisely why the raw signed overlap cannot be counted as the projected one. See the [exact enumeration](check_guard_array.py).

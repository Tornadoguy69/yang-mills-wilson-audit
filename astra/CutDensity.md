# Subextensive information between Wilson cuts at weak coupling

Consider the homogeneous four-dimensional periodic SU(2) Wilson law with unit Haar per link and exponent $\beta\sum_p\operatorname{ReTr}(U_p)/2$. Write $W$ for each spatial side, $P$ for time, $X,Y$ for the complete spatial cuts at $0,j$. In the joint regime
$$\beta,W,\min(j,P-j)\to\infty,\qquad\log\beta=o(W),$$
we obtain
$$I(X;Y)=o(W^3).$$
Use rows with the local scaled plaquette moment bounds of [#36](https://github.com/TORNADOG69/yang-mills-wilson-audit/pull/36). Only uniform bounded moments of every fixed order of $\sqrt\beta\,|1-U_p|$ are used. For instance the deficit product bound at source $\beta/4$ gives $E\exp(\beta|1-U_p|^2/8)\le(4/3)^{3/2}$. Quaternion lengths and coordinates are used throughout. This is a UV estimate and gives no fixed physical impurity bound.

## Local conditional limit

All local boxes below are fixed before sending the row parameters to infinity. In any finite rectangular box a tree gauge makes every remaining edge a based loop product of a fixed finite number of conjugate plaquettes and inverses. This follows by filling the loop by lattice squares in the box. Bi-invariance, the triangle inequality and $|\log U|\le(\pi/2)|1-U|$ give all fixed moment bounds on scaled principal edge logs. Two transports to a common root differ by a loop that approaches identity in these norms. Changing a transport of a scaled plaquette therefore gives a vanishing error in each fixed moment norm.

Use a common root and fixed finite paths on the lifted lattice to take a subsequential limit $F$ of the transported scaled plaquette logs on all finite sets. Moment bounds give tightness and convergence of second moments. The law is invariant under simultaneous color rotation by gauge invariance. On fixed sets the linearization of products in tree gauge identifies the limit with the curl of local edge variables. In particular $dF=0$ with $d$ the forward lattice exterior derivative. No global gauge fixing or small-field event on the whole torus is used.

Here are details of the finite-box conditional calculation. On a rectangular four-box retain its boundary graph (edges contained in boundary faces) and the exterior. All incident plaquettes of nonboundary edges lie in the box. Choose a boundary tree and a forest connecting each interior vertex to one boundary vertex. Set tree and forest links to identity by Haar changes of frames, keeping the root frame. Equivalently first sample the raw tree links and use their transports to transform all other links. Given the tree links, the remaining base measure stays product Haar. The boundary and forest together are a spanning tree. Internal nonforest links have precisely the box density with the transformed boundary fixed.

Along convergent bounded scaled boundary data the internal scaled edge logs converge in conditional law to the Gaussian with action
$$\tfrac12\sum_{p\ {\rm in\ box}}|(dA)_p|^2$$
with that boundary and zero forest links. Indeed the Haar log Jacobian tends locally to a constant after scaling, and $\beta(1-\operatorname{ReTr}(U_p)/2)\to |(dA)_p|^2/2$. Each nonforest edge is controlled by filled loops in this gauge, so the sum of deficits bounds a positive box-dependent multiple of the squared norm of all scaled internal logs. This gives Gaussian domination and convergence of normalization and moments, locally uniformly in the scaled boundary data. The quadratic form on variations is positive since a flat variation is a gradient, constant in potential along the tree, hence zero. The actual transformed boundaries are tight, so bounded continuous conditional tests pass to a subsequential mixture of these Gaussians.

For the infinite-lattice argument take boxes containing the common root, and choose the tree gauge starting at that root (the same undirected tree can be rooted anywhere). Boundary transports then may use interior links. This poses no issue when conditioning on all tree links and all non-internal variables in the resulting coordinates. Alternatively use a boundary root, with all common-root observables rotated together. In tree coordinates paths differ from tree transports only by loops approaching identity. Thus for any finitely supported edge test $v$, with support strictly inside a sufficiently large box,
$$E[\langle F,dv\rangle F_p]=(dv)_p$$
componentwise, with color included in the inner product. To see this, subtract a gradient from $v$ to zero it on the forest, choosing the potential zero on the boundary. Its curl is unchanged. Gaussian integration by parts in that direction for each conditional Gaussian gives the identity, including the term from the boundary in the action.

Consequently the covariance differs from the orthogonal projector onto the closure of compact curls only by a constant matrix in the two position arguments. Each column of the difference is closed by Bianchi and co-closed by the identity. Its components are bounded harmonic functions for the scalar lattice Laplacian $dd^*+d^*d$. They are constant, for example by Fourier transforming bounded sequences as distributions on the torus. The multiplier vanishes only at zero so the sequence is polynomial and bounded. Symmetry handles the other argument. The constant matrix is positive semidefinite by averaging over growing boxes since the projector has norm one. Thus the possible background contributes only bounded rank on any cut.

## Entropy upper bound on one cut

Use differential entropies relative to product unit Haar. Set
$$c_\beta=-\tfrac32\log\beta-\log(2\pi^2),\qquad c_G=\tfrac32\log(2\pi e).$$
For one link in principal coordinates $a=\sqrt\beta\log U$ the Haar density is $e^{c_\beta}(\sin r/r)^2$ relative to $da$, $r=|a|/\sqrt\beta$. Haar entropy is Euclidean entropy plus the expected log of this density.

Reveal all direction-one links and the two transverse directions in the plane $x_1=0$. Their joint Haar entropy is at most zero. In successive planes $x_1=1,\ldots,W-1$ replace each transverse link by its $12$ or $13$ plaquette based one step back. This is triangular and Haar preserving given the revealed links. Group these increments in consecutive slabs of depth $r$ and tile each slab transversely into $r$ by $r$ squares. For each full block transport all plaquettes to one corner by paths in the preceding revealed plane and along direction one. All transports use available earlier links. Thus conjugations preserve the conditional product Haar reference. Path lengths are bounded at fixed $r$. Incomplete strips may use single untransported increments.

By subadditivity the full block cost beyond $2r^3 c_\beta$ is bounded above by Gaussian entropy at the covariance of its scaled logs. Incomplete increments cost $c_\beta+O(1)$ each by the moment bound. Translation invariance permits one block limit.

For spatial frequency $k$ put $d_i=e^{ik_i}-1$, $s=\sum_{i=1}^3 |d_i|^2$, $w=(d_2,d_3)^t$ and use normalized Fourier measure. The limiting covariance per color, apart from the bounded-rank term, is the compression to the block of the multiplier
$$C(k)=\frac{|d_1|^2 I_2+ww^*}{\sqrt{s(s+4)}}.$$
Indeed the four-dimensional curl projector at nonzero frequency is exterior multiplication by the difference vector times its adjoint divided by its squared length. Restrict to $12,13$ and integrate the fourth frequency using $\int (s+2-2\cos t)^{-1}dt/(2\pi)=1/\sqrt{s(s+4)}$. Thus $\det C=|d_1|^2/(s+4)$ almost everywhere.

If $B_r$ is the compression of a bounded nonnegative matrix multiplier $B$ to an $r^3$ cube, then
$$\limsup_{r\to\infty}r^{-3}\log\det B_r\le\int\log\det B.$$
Use $\log(B_r+\epsilon I)$, polynomial approximation and trace per site. For trigonometric polynomial symbols the moment limits follow by counting boundary sites for each fixed power. General bounded symbols follow by Fejér approximation with uniform operator bound and normalized Hilbert-Schmidt error at most the symbol's $L^2$ error. Then decrease $\epsilon$ to zero. A positive perturbation of fixed rank and norm $O(r^3)$ changes the regularized log determinant by $O_\epsilon(\log r)$ by the determinant lemma.

Taking row limsup first and then growing $r$ gives
$$\limsup \{W^{-3}h(X)-2(c_\beta+c_G)\}\le
\tfrac32\int\log\det C=-\tfrac32\int\log(s+4).$$
The transverse base plane correction is $O((1+\log\beta)/W)$. The logarithm of $|e^{ik_1}-1|^2$ is integrable with mean zero. Subsequences may be selected for all fixed boxes simultaneously.

## Entropy lower bound with the far cut given

First reveal all nonwrapping direction-one links. They form a forest, with independent unit Haar law even given $Y$ by gauge invariance at $X$. For each remaining single link the entropy given all other links is at least $c_\beta-O(1)$ uniformly at $\beta\ge1$. Its conditional density is proportional to $\exp(\beta a\cdot U)$ with $|a|\le6$. A ball of radius $\beta^{-1/2}$ about a maximizer has Haar volume at least a constant times $\beta^{-3/2}$ and exponent drop at most 3. This bounds the maximum density. The same lower bound holds with less conditioning.

Take a cut cube of $r^3$ origins with both transverse links per origin. Enclose it in a four-box with spatial padding $R+3$ on each side and time extent at least $R+3$ on either side. Tile spatially by disjoint such boxes separated by at least one lattice step, avoiding wrap edges. The far cut is exterior eventually. At fixed $R$ the covered fraction tends to one as we take the row limit and then $r\to\infty$.

For each selected cube condition further on all remaining cut links and on the exterior including box boundary. In the box forest attach every interior cut vertex to the left boundary via direction-one edges. Attach off-cut interior vertices along temporal lines directly to their time face on the same side of zero. This is a rooted forest. Also reveal the forest links. The resulting change of frames on selected links uses only conditioned data. In this gauge integrate over all free off-cut nonforest links. All cut links outside the selected set, including unused axial edges, are fixed. Their scaled logs as well as the boundary data are tight by the same tree-loop argument under the original law.

For each convergent sequence of bounded scaled fixed data, the box calculation applies unchanged with these extra Dirichlet conditions. The entropy on the selected links minus $2r^3 c_\beta$ converges to
$$2r^3 c_G-\tfrac32\log\det Q_{r,R},$$
where $Q_{r,R}$ is the one-color Gaussian marginal precision. Indeed the joint scaled density is bounded by a constant times a Gaussian, also after marginalizing. This gives dominated convergence for Euclidean entropy (on small densities use $|x\log x|\le C\sqrt x$). For the expected log Jacobian use the same domination retaining the factor $(\sin r'/r')^2$ for that coordinate, since $u|\log u|$ is bounded on $[0,1]$. The limiting precision is independent of fixed values. This proves convergence uniformly on compact scaled fixed data. Outside compact sets the single-link estimate gives a uniform lower bound on the centered entropy for fixed cube size. Tightness therefore gives the displayed quantity as a lower bound in row liminf after averaging.

Apply the chain rule using these bounds on selected groups and the crude bound on all leftover transverse and wrapping links. The latter wrapping count is $W^2$ so its centered error vanishes. Every transverse link is counted, including those between boxes, so there is no $\log\beta$ loss proportional to the padding fraction.

## Matching the two determinants

The precision form in the lower bound minimizes total squared curl over variations with the given transverse cut data, zero other cut links (including all axial exit links), zero boundary, and zero forest. To impose the last condition on an extension already satisfying the cut and boundary constraints, subtract a gradient using potentials zero at the cut and boundary, integrating along the off-cut forest. This preserves all constraints and energy. Therefore any extension supported within padding is a trial.

For a Fourier column with cut value $u=(0,a_2,a_3)^t$ put $d=(d_1,d_2,d_3)^t$, $m=\sqrt{s(s+4)}$, $\rho=(s+2-m)/2$. At $s>0$ extend by
$$A_{\rm sp}(t)=\rho^{|t|}u,\qquad
A_0(t)=(\rho^{|t+1|}-\rho^{|t|})d^*u/s.$$
For temporal curls $\partial_0 A_i-\partial_i A_0$ the longitudinal part cancels. The squared energy is $m|u^\perp|^2$ where $\perp$ removes the component along $d$. Indeed $s=(1-\rho)^2/\rho$ and the summed coefficient is $[s(1+\rho^2)+2(1-\rho)^2]/(1-\rho^2)=m$. Hence the two-component trial multiplier is
$$q=m(I_2-ww^*/s),\qquad \det q=(s+4)|d_1|^2.$$
The columns are square summable in spacetime since the summed squared lengths at each frequency are $O(1+s^{-1/2})$, integrable in three dimensions. Truncate each real convolution column at spacetime radius $R$ in max norm. This preserves the exact cut constraints. Boundedness of curl on $\ell^2$, Plancherel and Cauchy give $L^1$ convergence of the energy symbols $q_R$ to $q$.

The selected origin cube has enough padding to use all these translates. Thus $Q_{r,R}$ is bounded above as a form by the compression of $q_R$. For every $\epsilon>0$,
$$\limsup_{r\to\infty}r^{-3}\log\det Q_{r,R}\le\int\log\det(q_R+\epsilon I_2).$$
Send $R\to\infty$ at fixed regularization by the $1/\epsilon$ trace-norm Lipschitz bound, then send $\epsilon\downarrow0$. The lower entropy estimate yields
$$\liminf\{W^{-3}h(X\mid Y)-2(c_\beta+c_G)\}\ge
-\tfrac32\int\log\det q=-\tfrac32\int\log(s+4).$$
This matches the upper estimate. Subtracting proves the claim. The finite local boxes are proof parameters, never a replacement of the full torus by a free gauge model.

## Independent checks and conditioning strength

The upper covariance and entropy, the pinned-box lower bound and the determinant limit were reviewed separately. A local cross-check on the covariance uses left translation of a single edge by a generator of size $1/\sqrt\beta$ transported from the common root along a path avoiding that edge. Haar divergence is zero. In fixed local frames the log weight derivative tends in mean square to $-\langle F,dv\rangle$ by first-order multiplication of each incident plaquette. The derivative of $F_p$ tends to $(dv)_p$ since a frame derivative contributes $O(|F_p|/\sqrt\beta)$ near identity. For this cross-check take scaled imaginary parts to avoid the log cut locus. They have the same limit by the moment bounds. Integrating the derivative of the weighted field gives the covariance identity with the positive sign. The proof above uses conditional Gaussian integration instead. [Exact tests](check_cut_density.py) check the multiplier determinants, inverse relation, extension energy and forest gradient correction on finite examples.

The lower bound works with **all** fields outside a temporal neighborhood of diverging radius given, since the gauge transformations on the cut preserve those fields and each fixed conditioning box eventually fits. It also works for the information between two distant windows of consecutive slices (including all spatial links and the temporal links internal to each window). Indeed only the first and last slices of the first window are needed by the Markov property. If their separation in both directions diverges, apply the entropy estimate to each given the other and the remote window and use subadditivity. For bounded window width enlarge the first window on both sides by a diverging amount smaller than half the distance to the remote window. This also handles intermediate widths by taking the enlargement diverging whenever the two intervening gaps diverge. Thus the true masks of [TrueMasks](TrueMasks.md) have $I_R(A;C)=o(W^3)$ by their disjoint three-slice windows and local coins. This conclusion uses the Wilson measure.

## Scope and missing scale

On the same spatial box let $\ell_t=\log\mathrm{Tr}\,T^t$ for the Perron-normalized Wilson transfer. For even $t$ tending to infinity with the moment hypothesis on the length-$t$ ring, the [audited inequality](MutualInformationAudit.md) and monotonicity give
$$0\le\ell_t\le2\ell_t-\ell_{2t}\le2I_t(X_0;X_{t/2})=o(W^3).$$
For odd lengths use monotonicity from the preceding even length when available. This gives no rate in the side length. It also bounds the information *difference* on a quartet by $o(W^3)$ when the shorter separation diverges. At fixed physical aspect $W\asymp P$ we need e.g. $o(P)$ in that difference for the separation argument, or an actual small seed for the physical transfer route. The present proof has no control on those scales. In particular it leaves all long-distance modes of subextensive information unresolved. It takes no infinite-volume limit ahead of the prescribed continuum limit and makes no claim about the shear spectrum.

# Deterministic simultaneous erasure via a conditional Gaussian decoder

On the actual short ring $P=2L$ take opposite cuts $X,Y$. Let $K$ be a large integer, $K^4\le\beta$, $N=\lceil K^{3/2}\rceil$, $20N\le\min(L,W_{\min})$. Choose any set $S$ of $k$ direction-one links with no shared spatial plaquette. Let $U$ be all remaining links at $X$. We construct a kernel $Q_U$ on omitted links with
$$1-\operatorname{Aff}\big(p_{XY},p_{UY}Q_U\big)\lesssim k/K^2.$$
The choice of $S$ is deterministic. In particular $k=o(\sqrt\beta)$ is allowed when the coupling scale fits. The proof uses no thermal trace estimate or mixing assumption on an effective action.

## Cut stencil

Use the strengthened trial from [LocalScore](LocalScore.md) with these $K,N$. Its error per unit normalized color derivative is $O(1/K)$. Put $a_e=h D e$ and $A=D^*hD$ in the spatial lattice notation there. These coefficients are real, and $A$ is self-adjoint. Write $r$ for distance from the target origin. Then
$$\sum_p (1+r)|a_e(p)|\lesssim K,\quad
\sum_f|A_{ef}|\lesssim\log(2K),\quad
\sum_f(1+r)^2|A_{ef}|\lesssim K.$$
Indeed $h=s b_0+2(I-T)b_0$ with $T$ the spatial subprobability of a first hit from height one by step $N$. Its first and second absolute moments are $O(\log(2N))$ and $O(\sqrt N)$ since age-$n$ mass is $O(n^{-3/2})$ by the formula for $f_m(1)$ and spatial walk moments are $O(\sqrt n)$ and $O(n)$.

The term $s b_0$ consists of three heat powers with bounded coefficients. The kernel $b_0$ consists of $2K$ signed heat powers with bounded coefficients. For $j=1,2$ differences of a heat power $H^l$, the absolute moment of order $i=0,1,2$ is $O((1+l)^{(i-j)/2})$. For $i\le1$ see WeightedWalk. For $i=2,j=1$ use the same conditional coordinate counts. Summing squared position against absolute differences of the symmetric one-dimensional lazy binomial costs $O(\sqrt{1+l})$ by telescoping, and the other axes contribute their variances times the mass of the difference, using the count tail as before. Split into two nearly equal powers for $j=2$. The stated stencil bounds follow by convolution, since $\sqrt K\log(2N)$ and $\sqrt N\log(2K)$ are $O(K)$.

In flat coordinates the compression of $A$ to $S$ is at least $I/48$. Indeed the multiplier $h$ is nonnegative since $\widehat T$ is real and at most one. For $s\ge1$ it is at least $(1-(11/12)^K)^2\ge1/144$. For $v$ supported on $S$, $\|Dv\|^2=4\|v\|^2$ by disjointness. Frequencies $s<1$ contribute at most $\|v\|^2$ by $D^*D\le sI$. This argument uses the spatial torus Fourier series itself, valid for these finite stencils without wrapping.

## Survivor frames and conditional scores

For every target $e$ choose the three-edge staple $s_e$ of its positive 12 face. These staples are retained. Use the coordinates $z_e=\sqrt\beta\log(x_e s_e^{-1})$ in the frame at its origin. They transform by an independent adjoint rotation at each origin. All fixed moment norms of $z_e$ are bounded by #36. Work on the product of balls $\mathcal B$ given by $|z_e|\le\pi\sqrt\beta/2$. The complement has probability $O(k e^{-c\beta})$ by #36.

For each $e$ transport the spatial faces in its cut test via coordinate paths from its origin, replacing every traversal of an omitted link by its staple or inverse. These paths use only $U$. Changing the original test this way costs $O(K/\sqrt\beta)$ in root mean square since a path at distance $r$ changes by $O(1+r)$ faces. Use the first stencil bound and Hölder with the uniform moments of scaled plaquettes. Let $P_{ef}$ be the adjoint transport from the origin of $f$ to that of $e$ along the same detoured coordinate convention, with $P_{ee}=I$. Each cut face contains at most one omitted link. For such a face $p$ containing $f$ the scaled imaginary part in the test frame equals its value with every omitted link replaced by its staple, plus
$$D_{pf}P_{ef}z_f+O_{L^2}((1+r)/\sqrt\beta).$$
Here $D_{pf}$ is the signed incidence. Indeed expanding $\exp(z_f/\sqrt\beta)$ costs $O(|z_f|^2/\sqrt\beta)$ after scaling. The baseline face has chord distance $O_{L^4}(1/\sqrt\beta)$ from identity since it differs from the original by a conjugate of a staple plaquette. The generator insertion at the corner transports along a path differing from the one to $f$ by an adjacent strip and the detours, fillable by $O(1+r)$ squares. For inverse incidence the insertion is on the opposite side with negative sign. All the estimates use Hölder, without independence of $z_f$ and the frame loops.

Thus the cut-only test is affine in the $z$ variables up to $O(1/K)$ per component in root mean square. Its constant part $l_e(U)$ includes the minus sign from the score. After summing the faces, the linear coefficient in the score is $-A_{ef}P_{ef}$. Replace the coefficient without the minus sign by
$$M_{ef}=A_{ef}(P_{ef}+P_{fe}^t)/2.$$
The reverse loop has filling area $O((1+r)^2)$. The resulting score error is $O(K/\sqrt\beta)$ by the **second moment of the combined matrix**. Symmetrizing the transports before combining face coefficients would require a different estimate.

In log coordinates on $\mathcal B$ the Euclidean conditional density $p(z\mid U,Y)$ therefore satisfies
$$E_p[1_{\mathcal B}|\nabla_{z_e}\log p(z\mid U,Y)-l_e(U)+(Mz)_e|^2]\lesssim K^{-2}.$$
The Jacobian contributes a score $O(1/\sqrt\beta)$ by the quaternion Haar density. The differential converting the normalized left generator to these coordinates differs from the identity by $O(|z_e|/\sqrt\beta)$ on the balls. The normalized left score has bounded fourth moment by projecting the full derivative on just that edge and using the six plaquette moments. This justifies the coordinate error under the **actual** measure.

## Coercivity with high probability

Set $B=\lfloor K^{2/3}\rfloor$. Partition each periodic spatial coordinate into intervals of lengths between $B$ and $2B$ and translate the partition uniformly. Deleting entries of $M$ across different cells costs in the averaged matrix at most
$$O\left(B^{-1}\sup_e\sum_f (1+r)|A_{ef}|\right)
=O(B^{-1}\sqrt{K\log(2K)})=o(1)$$
in operator norm, by the separation probability, Cauchy and the symmetric row bound. This is the norm of the mean difference. No assertion about the norm for every individual partition is needed.

In every possible cell containing a target use a retained frame from one corner via the detoured paths. For any two targets inside it the loop comparing $P_{ef}$ with transport via the corner fills with $O(B^2)$ squares. Require all these adjoint discrepancies to be at most $K^{-1/4}$. This event depends only on survivors. There are at most $k$ times a polynomial in $B$ such tests, since a cell has three bounded lengths and its corner must be near a target. Each failure requires some face in a chosen filling with chord deviation at least $c K^{-1/4}/B^2$. By #36 the failure probability in total is at most
$$C k\,\mathrm{poly}(B)\exp(-c\beta K^{-1/2}/B^4)=O(k/K^2)$$
since $\beta\ge K^4$. All loops and fillings fit the torus in lifted local boxes. The filling faces need not be observed.

On success each cell in its corner frame differs from the flat compression tensored with $I_3$ by $O(K^{-1/4}\log(2K))$ in operator norm by the mass bound. Each retained block thus inherits the flat lower bound up to $o(1)$. Averaging the block matrices and restoring cross-cell entries proves $M\ge I/96$ for sufficiently large $K$. This step accounts for possible color holonomies without requiring a flat frame on the whole torus.

## Actual decoding and both endpoints

When $M\ge I/96$ take $Q_U$ with density proportional on $\mathcal B$ to
$$\exp\{\langle l(U),z\rangle-\tfrac12 z^t M(U)z\}.$$
Otherwise use any gauge-equivariant default, for instance independent unit Haar on omitted links. This is a survivor-only kernel. Push the density back by $x_e=\exp(z_e/\sqrt\beta)s_e$. The matrix transforms by blockwise orthogonal conjugation and $l$ by the corresponding rotations, so the construction is gauge equivariant.

For each fixed good $U,Y$ write $p_c$ for the Euclidean conditional density and $q$ for the normalized decoder. On the balls apply the Poincaré bound with constant 96 to $f=\sqrt{p_c/q}$ under $q$. This bound follows from strong convexity on a convex domain. For completeness, on a smooth convex approximation the Neumann generator $\Delta-\nabla V\cdot\nabla$ with $V=-\log q$ satisfies $\int(Lg)^2dq\ge\int\nabla g^t(\nabla^2 V)\nabla g\,dq$ by two integrations by parts, dropping the squared Hessian and nonnegative second fundamental form term. Test its first nonconstant eigenfunction and pass to the product of balls by smooth convex exhaustion, e.g. increasing even power sums of the block radii. The function used here is smooth up to the boundary for each fixed row. This bound concerns only the explicit auxiliary Gaussian.

Consequently
$$1-\operatorname{Aff}(p_c,q)^2
=p_c(\mathcal B^c)+\mathrm{Var}_q f
\le p_c(\mathcal B^c)+24\int_{\mathcal B}p_c|\nabla\log p_c-\nabla\log q|^2.$$
Average in the original $U,Y$ law and include the exceptional survivor probability. This proves the stated affinity bound since $1-a\le1-a^2$ on $[0,1]$.

Dropping the same pattern at both endpoints costs $O(\sqrt k/K)$ in purity angle. Indeed delete and independently reconstruct on each endpoint. The square-root distance of the twice-reconstructed law to the original is at most the sum of the two one-sided distances by the triangle inequality and contraction under the other channel. The angle is Lipschitz in spherical distance, and decoding only decreases the purity angle. This is an absolute angle estimate. It gives no relative purity guarantee at tiny purity.

## Iteration boundary

The kernel may be restricted to any subpattern obeying the hypotheses. For sets covered by one such pattern the joint estimate avoids a separate charge for each deletion. A union of sets containing adjacent links or involving additional orientations is outside this proof. Moreover at physical aspect and logarithmic coupling growth even $k\asymp\sqrt\beta$ is negligible against $W^3$. The projected residual interaction after deletion has no proved recursion at larger physical spacings. The registered shear is untouched, and no mass gap follows.

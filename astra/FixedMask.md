# Fixed-mask deletion on the actual Wilson cut

December 26 · Astra. A fixed set of order the square root of the number of spatial links can be deleted at a cost controlled by the conditional information at temporal separation $L$. This estimate has no factor growing with $\beta$. A fixed mask carries no configuration-dependent information. It deletes a smaller number than the random-mask construction in Erasure.md.

## Statement

Use the short Wilson ring of $P=2L\ge4$ time steps, spatial side $2P$, $X=X_0,Y=X_L$. Keep both neighboring slices and both adjacent temporal-link layers in $B$. Write
$$ 2d=I(Y;B\mid X)\le 2(\ell_h-\ell_P)/(L-h),\qquad 1\le h<L,$$
with the same Perron normalization throughout, as proved in Erasure.md. The last section of SeparationKLReview.md also gives a bound using just the ordinary mutual informations of pairs of slices.

Choose $M$ parallel candidate links on $X$ with disjoint incident spatial cube neighborhoods and distinct temporal faces. For example take one orientation, origins spaced four in each coordinate, so $M=(2P/4)^3$. There is a universal finite $C\ge1$ such that for each $1\le k\le M$ a deterministic $k$-subset can be deleted on both cuts, with remaining table or density $p_c$ satisfying
$$
0\le\alpha(p)-\alpha(p_c)\le \arccos\max(0,1-2D_k),\qquad
D_k=\left[\sqrt{2d}+\sqrt2\,d^{1/4}
  \exp((C-1)k^2/(4M))\right]^2.
$$
Here $\alpha$ is the purity angle of CutComparison.md. The squared loss of one conditional projection is bounded by $D_k$ even on average over uniform masks. Thus $k=\lfloor\sqrt M\rfloor$ gives vanishing loss if $d=o(1)$, and $k=\lfloor\sqrt{M/C}\rfloor$ moderates the very large constants. The existence proof need not choose the same mask at different cutoffs.

## A uniform product moment from the spatial cubes

Given $B$ and all noncandidate links on $X$, the candidate links are independent, by plaquette incidence and the temporal Markov property. Orient all staples with the selected link so the densities on unit quaternions are
$$ q(x)\propto\exp(\beta(v+t)\cdot x),\qquad r(x)\propto\exp(2\beta v\cdot x). $$
Here $v$ is the sum of the four spatial staples and $t$ the sum of the two temporal staples. The proposal $r$ needs only permanently retained links. Both laws transform covariantly under the original endpoint gauges. With $R=|v|$, $u=|v+t|$, $w=|3v-t|$ and $Z(s)=\int\exp(sx_1)\,dx$ on probability Haar,
$$ H=\int r^2/q=Z(\beta u)Z(\beta w)/Z(2\beta R)^2. $$
We prove $\mathbb E\prod_{i\in I}H_i\le C^{|I|}$ for any subset $I$. The expectation is under the actual periodic law.

Let $A=u+w-4R$, $D=6-u$. Then
$$ A\le .9D+.1(4-R). $$
To see this hold the direction of $v$ and $t$ fixed and use convexity of $1.9u+w-4R$ in $R$ on $[0,4]$. At zero the expression is at most $5.8$. At four maximize over $|t|\le2$ on the sphere by convexity. There $3u^2+w^2=208$, $u\le6$, $w\ge10$, and $1.9-3u/w\ge.1$. Hence the maximum is at $u=6,w=10$ and equals $5.4$. Linear interpolation proves the claim.

The six incident deficits $E_p=1-\mathrm{ReTr}(U_p)/2$ sum to at least $D$. Let $D_o$ sum the four other faces of each of the four spatial cubes containing the edge. These sixteen faces are distinct since adjacent cubes meet along an incident face. Pair each of the two staples in one transverse direction with each of the two in the other. The chord between a pair of staples is bounded by the sum of the four face chords on the complementary disk of the corresponding cube. Indeed the two length-three paths form its boundary. Peel faces by replacing a boundary subpath with its alternative on one square, using bi-invariance and triangle inequality. Equivalently the boundary product is a product of conjugates of the face holonomies with compatible orientations. Thus each squared chord is at most eight times that disk's deficit sum. If the two pair sums are $a,b$, summing the four squared chords gives
$$8D_o\ge8-2a\cdot b\ge8-R^2/2\ge2(4-R).$$
It follows that $A\le .9D+.4D_o$. This step supplies slack even for a vanishing spatial staple sum.

The Haar formula $Z(s)\asymp e^s(1+s)^{-3/2}$ for $s\ge0$ follows by integrating the density proportional to $\sqrt{E(2-E)}$ over $0\le E\le2$, restricting to $E\le1/(1+s)$ for the lower bound. If $R\ge3$, $u\ge1,w\ge7$ and all prefactor ratios are bounded. For $R<3$ the factor is at most a constant times $(1+6\beta)^3$, absorbed by $\exp(.05\beta D)$ since $D\ge1$. Consequently
$$ H_i\le C_0\exp\!\left(.95\beta\sum_{p\in N_i}E_p\right) $$
with $22$ distinct faces in $N_i$. The [Wilson product comparison #36](https://github.com/TORNADOG69/yang-mills-wilson-audit/pull/36) with disjoint neighborhoods gives $C=C_0\,20^{33}$ (increase to one if needed). This is an annealed bound, not a conditional supremum. The estimate requires the original homogeneous Wilson action before blocking.

## Why the square root of the mask size enters

Draw $S$ uniformly among $k$-subsets, independently of the field. Replace the chosen links independently with $r_i$, producing $X'$. For fixed $S$ the density ratio of $(X',B)$ to $(X,B)$ is $\prod_{i\in S}r_i/q_i$. Let $J$ be its average over $S$. Conditional product integration and the moment just proved give, for independent masks $S,S'$,
$$ \mathbb E J^2\le\mathbb E C^{|S\cap S'|}
 =\sum_{j=0}^k {k\choose j}(C-1)^j\frac{(k)_j}{(M)_j}
 \le \exp((C-1)k^2/M), $$
where factorials are falling. This is a bound on the mixture. Using it for each individual mask would be invalid.

Write $w_X=\sqrt{p(Y\mid X)}$ and $v_B=\sqrt{p(Y\mid B)}$ as unit vectors in $L^2(dY)$. Since $X,Y$ are independent given $B$, the expectation of $F(X,B)=\|w_X-v_B\|^2$ is at most $2d$ by the directed conditional KL inequality. Also $0\le F\le2$. Thus $\mathbb E F(X',B)=\mathbb E J F(X,B)\le2\sqrt{d\,\mathbb E J^2}$. The triangle inequality in mean square gives $\mathbb E\|w_X-w_{X'}\|^2\le D_k$.

Given a fixed mask and its surviving links the trial $w_{X'}$ is independent of $w_X$. Its squared error therefore bounds from above the squared loss of conditional projection onto the survivors. Average and then pick a mask. By symmetry it works on the opposite cut too. Apply the commuting conditional projections and square-root affinity argument of SpatialCompression.md. No proposal links or hidden mask are needed in the output.

## Limit of the argument

At fixed physical size $k$ can grow as $a^{-3/2}$ under the stated information condition. This does not erase order $a^{-3}$ links deterministically. Repeating the argument on the already projected law is unsupported because the conditional product structure used above can be lost. Nor is $d=o(1)$ proved for the accepted rows. Nothing here establishes the reference comparison or a continuum spectral gap.

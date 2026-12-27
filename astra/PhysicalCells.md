# Physical spatial cells for the registered shear response

## Scope

This is an observable-specific spatial blocking on the actual finite Wilson law. One can integrate out all fine fields keeping a fixed number of real statistics and coarse links per physical cell. We control the spatial reconstruction error **relative to the full filtered two-point signal**, summed over the torus and all levels. The same retained variables work for every eligible separation. We do not obtain a small-error decoder for the full spatial gauge slice, a Markov property on coarse variables, or convergence of the full coarse density at coincident insertions.

We assume the calibrated slab dictionary, the public separated limits, and the phase and stress spectral interfaces used in [#64](https://github.com/TORNADOG69/yang-mills-wilson-audit/pull/64) and [the filtered shear shell proof](https://github.com/TORNADOG69/yang-mills-wilson-audit/blob/ed425af/Wilson-Filtered-Shear-Loss-2026-12-18.md). The estimates are conditional on these continuum identification inputs. There is no assumed decay rate.

## Exact blocking map and induced interaction

Take integer physical period $P$ divisible by four, spacing $a=1/D$ and unit half-open spatial cubes in the centered periodic chart. Each has $D^3$ anchor sites. Translate the width-two registered real time-even shear of [FullCircle](FullCircle.md) to every fine spatial anchor $z$ and integer time center $c$. Write $X_{z,c}$ for its path observable and $X_z$ for its slab operator. The shift acts on the entire fixed smear and stencil. For fixed integer $k\ge1$, in each cube $C$ with origin $o_C$ retain
$$M_{C,c,\gamma}=D^{-3}\sum_{z\in C}(z-o_C)^\gamma X_{z,c},\qquad 0\le\gamma_i<k.$$
Use lifted local coordinates for these powers. Thus there are $k^3$ reals per cell at each physical time. The stencil reaches into adjacent cells by its actual support, with no imposed wall.

Also retain ordered link products on the unit physical mesh in all directions. The coarse interaction is the pushforward by this map $\Phi$ of the **unnormalized** periodic weight,
$$\mathcal W(A)=\int 1_{\Phi(U)\in A}\exp\left[\beta\sum_p(\operatorname{ReTr}U_p/2-1)\right]\prod_e dU_e.$$
Its total mass is exactly the original partition mass in that convention. Normalize once on this box. This definition allows a singular measure, arbitrary induced many-body terms and time memory. The products transform at their endpoints, and the moments are gauge invariant. No center sector is removed. The construction is a measure identity, not an efficient evaluation algorithm.

Start at singleton spatial cells and merge by any nested rectangular subdivisions inside each unit cell. No power-of-two assumption is necessary. For a parent, translate each child's moment coordinates by the binomial theorem, then combine with its fraction of the anchor count. Edge products concatenate, retaining required paths until grouped. Use actual seam links. Integrating out the other variables is associative by pushforward composition.

## An exact positive error formula on every finite ring

Let $L$ be the orthogonal projection in the spatial anchor index onto polynomials of coordinate degrees $<k$ within each cell (uniform counting weights). Use the range on the discrete points, even for small children. On the final grid $D\ge k$ use the monomial Gram inverse. Reconstruct $L X$ by the moment list, using the same linear map on the path observables and on the slab operators.

Use $b,u,d,s,\ell$ of FullCircle and set
$$A_z=K_{s/2}[K_b,X_z]K_{\ell/2}/\sqrt{Z_P}.$$
The diagonal filtered identity holds also for every real linear combination of the $X_z$ by the same expansion. Translation invariance gives $\|A_z\|_2^2=F_{\rm reg}(u)$.

At both ends use the reconstructed shear at the same anchor, form the actual signed second difference, then average over all anchors. Call this $F_k(u)$. With $n=(PD)^3$,
$$F_{\rm reg}(u)-F_k(u)=n^{-1}\sum_z\|((I-L)A)_z\|_2^2\ge0.$$
This is Pythagoras, not a variance estimate on individual path values. On a nested sequence $I=L_0,\ldots,L_j=L$ the right side equals the sum of squared successive differences, with the same normalization. Coarser polynomials restrict to finer polynomials. Thus there is **no sum of separate per-link or per-level upper bounds**. In fact on each individual final cell the identity holds with its own mean and all cells give the same result by translation. The unprojected reading being approximated is precisely the one at the registered anchor, since each translated diagonal equals it at finite cutoff.

## Passing the quadrature through the ordered limits

Fix $u,b,k$ first. By lattice translation it suffices to use a single unit cube and two source centers in a fixed chart compact set for all sufficiently large periods. All profile products needed here have support in a common compact subset of the separated two-point domain, away from the chart seam. At each such period, the finite smear functionals restricted to smooth tests supported there are continuous linear forms, pointwise bounded by the pinned [Converges clause](https://github.com/yang-mills-group/YM/blob/319ecd5274241200b27bb5b143a59133fd670ea6/submissions/openai-20261028/submission/PublicWilson.lean#L73-L90). The uniform boundedness principle on this fixed-support Fréchet space gives equicontinuity, hence convergence uniform on the compact family of translated bump products. For the outer limit the inner limit functionals are continuous there and converge pointwise, so the same argument applies. This uses a fresh compact set for each fixed separation.

The discrete monomial Grams converge to the positive definite continuous Gram on the cube. Expanding $L$ in this finite basis, the sums for $F_k$ therefore converge to the corresponding continuum cell integrals. Equivalently, they give the mean squared projection norm for the Hilbert-valued spatial translates of the filtered source in the ordered spectral representation. Only separated tests were used. This does not require a bound on same-point contact variances.

## A signal-relative bound at every late separation

Write $t=u+4$ for the true separation, $G(t)$ for the ordered registered filtered reading, and $G_k(t)$ for the cell version. In the joint spectral law of the unprojected signal the spatial translates multiply the vector by $e^{ip\cdot z}$. The factor in the energy is exactly
$$e^{-(t-b)E} U(E),\qquad U(E)=(1-e^{-bE})^2.$$
Use the shell decomposition of ed425af, including its tensor, cone and phase hypotheses. After angular integration the remaining density on each invariant mass $m$ is a positive combination of $r^\alpha\,dE$, $r=|p|=\sqrt{E^2-m^2}$, $\alpha=1,3,5$, $E\ge m$. In particular spin two contributes the three terms $m^4r+(2/3)m^2r^3+(4/45)r^5$. The scalar and null contributions are proportional to $r^5$. The radial profile enters the invariant mass weights. The bound below uses angular integration only **after** majorizing by a radial function.

Let $I_{j,q}$ be the integral of $e^{-(t-b)E}U(E)r^{\alpha+2j} E^q$ from $m$ to infinity. For $j\ge1$, $q\ge0$,
$$(t-b)I_{j,q}\le(\alpha+2j+q+2) I_{j-1,q+1}.$$
Integrate by parts, using $EU'\le2U$, $r^2\le E^2$ and vanishing boundary terms. This includes $m=0$.

Iterate from $(j,q)=(k,0)$ and mix the positive unnormalized bounds before dividing by $G(t)$. Write $\mathbb E_t$ for expectation in this normalized law. For $t\ge t_0$ and $\eta>0$ with both $t_0,t_0-\eta$ eligible and positive,
$$\mathbb E_t r^{2k}\le\frac{(2k+7)!}{(k+7)!(t-b)^k}\mathbb E_t E^k,\qquad
\mathbb E_t E^k\le k!\eta^{-k}\frac{G(t_0-\eta)}{G(t_0)}.$$
The second bound uses monotonicity under exponential tilting (covariance of increasing functions) followed by the exponential series. No lower bound on invariant mass is used.

Project each plane wave by comparison with its Taylor polynomial about the center of the cube. For real phase the remainder is at most $(\sqrt3\,|p|/2)^k/k!$ by the integral formula. The polynomial lies in the retained span. Thus
$$\boxed{0\le1-\frac{G_k(t)}{G(t)}\le
\frac{G(t_0-\eta)}{G(t_0)}\binom{2k+7}{k}
\left[\frac{3}{4\eta(t-b)}\right]^k=:\epsilon_k(t).}$$
In particular $\epsilon_k(t)\le128[G(t_0-\eta)/G(t_0)] [3/(\eta(t-b))]^k$. One may take $t_0=b+6,\eta=2$, so a single finite cell order suffices for any specified relative tolerance on **all** $t\ge t_0$ in the ordered readings. For a single reconstructed subcell value the fixed-order vector error relative to the original norm is $O_k((t-b)^{-k/2})$ by bounded polynomial evaluation and Taylor comparison. The sharper squared bound is for the cell mean.

## What passes back to the Wilson ratio

For sufficiently large $t$,
$$ (1-\epsilon_k(t))\frac{G_k(t+b)}{G_k(t)}
\le\frac{G(t+b)}{G(t)}
\le\frac{1}{1-\epsilon_k(t+b)}\frac{G_k(t+b)}{G_k(t)}.$$
At every **fixed** eligible $u$, the finite-ring relative loss is at most $\epsilon_k(t)+\delta$ for all sufficiently late extracted periods and then sufficiently fine meshes, for any $\delta>0$. This follows by ordered convergence and positivity. The thresholds may depend on $u,\delta$. Thus a fixed strict ratio for the cell statistics at an unbounded sequence of such separations would imply a fixed strict ratio for the original source after slightly weakening the constant. This conclusion does not exchange limits.

Conversely the shell bound $(t/(t+b))^{29/4}$ of ed425af gives the upper bound $(t/(t+b))^{29/4}/(1-\epsilon_k(t))$ for the ordered cell ratio. For $k\ge2$ the cell error is smaller order than this guaranteed loss. This is a quantitative contraction at each sufficiently late **fixed** comparison. Its guaranteed margin tends to zero. A null shell would have $G(t)$ proportional asymptotically to $t^{-8}$ and still satisfy the cell bounds. The suppression of low positive energy at small spatial momentum needs an additional interacting estimate.

The compressed physical-cell observable law and the full-circle transfer constructions are distinct. The first makes a fixed spatial grid for these readings but need not be a nearest-neighbor transfer on the coarse links. The second has a common positive transfer on its survivor space, with a limited spatial deletion budget. The cell statistic is not asserted to have small thermal projection loss on full gauge configurations. Neither result proves a continuum mass gap.

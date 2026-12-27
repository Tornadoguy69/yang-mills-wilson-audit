# A quantitative separation rate by compact curl tests

This sharpens [ScoreSeparation](ScoreSeparation.md). All lengths are lattice lengths. There is an absolute constant $c$ such that with
$$N=\lfloor\min(\beta^{1/7},L/20,W_{\min}/20)\rfloor,\qquad N\ge 16,$$
where $W_{\min}$ is the least spatial side, the deterministic mixed score satisfies
$$E_W|\dot\Delta_0|^2\le c C N^{-3/7},\qquad C=9\beta\sum|u_e|^2.$$
No limit of the joint local law is required. The rate is deliberately conservative. Only #36 for individual faces, fixed dimension and finite lattice identities are used.

## Uniform finite tests

Work near the single target at the origin. Use forward differences, spatial gradient $d$, spatial curl $D$, positive scalar spatial Laplacian $s=d^*d$, and forward time difference $\partial$. Use their real lattice adjoints. Write $F=(B,E)$ for spatial and temporal plaquette imaginary parts, multiplied by $\sqrt\beta$, transported to the origin by coordinate paths, projected onto a unit color $b$. Temporal orientation is time first. At time zero use spatial paths. For $v$ an edge test of support in the radius $2N+4$ box let $\mathscr D_v$ be the left vector field of ScoreSeparation, with unit color transported along paths avoiding each differentiated edge, and let $S_v$ be the full log-density derivative. Use simple coordinate paths with a one-square detour if needed, length $O(N)$. They lie within an embedded box, disjoint from the distant observations. In this section $\|\cdot\|_2$ on random variables denotes Wilson root mean square. Deterministic test norms count all cells and components.

The following estimates have universal constants,
$$\begin{aligned}
\sup_p\|F_p\|_2&\lesssim1,\\
\sup_{\rm local}\|\partial B-DE\|_2&\lesssim N^2/\sqrt\beta,\\
\|S_v+\langle Dv_{\rm sp},B\rangle+\langle\partial v_{\rm sp}-d v_0,E\rangle\|_2&\lesssim \|v\|_1 N^2/\sqrt\beta .
\end{aligned}$$

Indeed #36 bounds every fixed moment norm of a plaquette deviation by $O(\beta^{-1/2})$. Two paths used to compare adjacent frames differ by a loop of length $O(N)$ fillable by $O(N^2)$ faces by coordinate sorting and cancellation. This gives an $O(N^2/\sqrt\beta)$ error in every fixed moment norm for frame comparison. Multiplying by a scaled plaquette uses Hölder. In the Bianchi identity on one cube transport the six faces to one corner along its edges with orientations for the closed surface. Their ordered product is identity by canceling edges (equivalently compare a face with the other five). Linearizing its imaginary part costs $O(1/\sqrt\beta)$ after scaling, since all terms of degree at least two contain two face deviations. Replacing the local paths by the chosen frames gives the second estimate. Differentiating the Wilson action gives the negative signed sum of scaled imaginary plaquettes at each link in that link's color frame. The minus sign comes from the real part of a product with an imaginary quaternion. The same path comparison gives the third estimate.

For a test of small $\ell^2$ norm use also
$$E S_v^2\lesssim\|v\|_2^2+\beta^{-1/2}N^2\|v\|_1^2.$$
Indeed divergence freedom gives $E S_v^2=-E\mathscr D_v S_v$. When both derivatives hit plaquette links, unit quaternion norms bound the contribution by $\sum_p(\sum_{e\in p}|v_e|)^2\lesssim\|v\|_2^2$, including repeated derivatives of one link. When a derivative hits a transported generator, its norm before the $v_e/\sqrt\beta$ prefactor is at most $O(N\|v\|_1/\sqrt\beta)$ by the product rule. The differentiated generator is still imaginary, so it pairs only with the scaled imaginary plaquette, bounded in mean. Summation gives even $O(N\|v\|_1^2/\sqrt\beta)$ for these terms. This calculation does not differentiate any error bound.

## High and low spatial frequencies

Write $u$ here for a single unit spatial edge at the origin, as a three-component spatial field. Choose $1\le K\le N$ and let $H=I-s/12$ be lazy spatial averaging. The low part $H^K u$ on the cut, extended by zero, has unit $\ell^1$ norm and squared $\ell^2$ norm $O(K^{-3/2})$. This follows by integrating $(1-s(k)/12)^{2K}\le\exp(-Ks(k)/6)$ using $s(k)\gtrsim |k|^2$ on the frequency cube. Its score has norm at most $O(K^{-3/4}+N\beta^{-1/4})$.

For the complementary part use scalar spatial convolution kernels $b_t$ (distinct from the unit color). Define
$$b_0=\tfrac1{12}\sum_{i=0}^{K-1}H^i,\qquad s b_0=I-H^K.$$
Extend $b_0$ to the two half spaces by the lazy four-dimensional walk $P=I-(s+\partial^*\partial)/16$. From time coordinate $t\ne0$ use the spatial hitting distribution of the plane zero by step $N$, convolved with $b_0$. Both signs of time use the same rule. Then $\sum_t\|b_t\|_1\lesssim KN$, support has spatial radius at most $N+K$ and $|t|\le N$, and
$$\sum_{t\ne0}\|[(s+\partial^*\partial)b]_t\|_1\lesssim K/\sqrt N.$$
Indeed at a nonzero starting time $(I-P)b$ is minus the contribution of first hits at step $N+1$ by the Markov property. Sum their masses over positive starting heights. By reversing these paths the sum is $1/16$ times the probability that the scalar time walk started at one avoids zero for $N$ steps. Conditional on $m$ nonzero steps this is $2^{-m}\binom m{\lfloor m/2\rfloor}$ by reflection. Since $m$ is binomial with parameters $N,1/8$, the expectation is $O(N^{-1/2})$ by the central binomial bound and a binomial lower tail. The other half is identical.

For this high part choose
$$v_{\rm sp}(t)=s b_t u,\qquad v_0(t)=(\partial b)_t d^*u.$$
It has $\ell^1$ norm $O(KN)$ and the required high part at time zero. The trial temporal curl equals $(\partial b)_t D^*D u$ because $D^*D=sI-dd^*$. By summation by parts and the approximate Bianchi identity,
$$\begin{aligned}
-S_v&=\langle s b D u,B\rangle+\langle(\partial b)D u,DE\rangle
+O_{L^2}(KN^3/\sqrt\beta)\\
&=\langle(s+\partial^*\partial)b D u,B\rangle+O_{L^2}(KN^3/\sqrt\beta).
\end{aligned}$$
Keep the term at $t=0$ as a function of $X$ alone. All other terms together have norm $O(K/\sqrt N)$ by the residual bound and the individual moment estimate. The potentially large zero-time term needs no bound.

Add the low test to the high test **before** projecting. Use identical paths in both. The sum of their cut velocities is exactly the required single normalized constant derivative. Integration by parts therefore projects the combined full score to $J$ of ScoreSeparation. Its distance to cut functions is bounded by the trial error. By conditional projection,
$$\|J-J_0\|_2\lesssim K^{-3/4}+N\beta^{-1/4}+K/\sqrt N+KN^3/\sqrt\beta.$$
Taking $K=\lfloor N^{2/7}\rfloor$ and $\beta\ge N^7$ gives $O(N^{-3/14})$. The quartet positivity and distinct-origin gauge cancellations of ScoreSeparation prove the asserted squared estimate.

## Logarithmically growing budget

Return to the collective $u$ and set $g=\dot\Delta_0$, $M(t)=E_W e^{\Delta_t}$, $R_z=K_L(U_{-t}X,Z)/K_L(X,Z)$. Differentiating on the compact row and changing variable $X\mapsto U_t X$ gives
$$M'(t)=E_W g R_z^2.$$
Indeed the factor incident to $Y$ becomes the unshifted kernel while the two copies at $Z$ both shift backwards. Symmetry gives $E g=0$. By the curvature moments of ScoreSeparation, $E R_z^4\le e^{6Ct^2}$ and $E R_z^2=M(t)\ge1$. Therefore
$$0\le M(1)-1\lesssim \sqrt C\, N^{-3/14}\sqrt{e^{6C}-1}.$$
In particular this vanishes uniformly for $C\le(1/14-\epsilon)\log N$ with any fixed $0<\epsilon<1/14$. Exchange $Y,Z$ for the other sign. The two-choice purity comparison in [WilsonRotation](WilsonRotation.md) now loses $o(1)$ at this growing budget.

This is a cutoff-dependent rate in lattice lengths. For logarithmic bare coupling growth and macroscopic separation, $\log N$ grows only as $\log\beta$ up to constants, far short of the order $\beta/a$ budget for smooth link angles of order $a$ throughout a fixed spatial region. The argument has no bound of this type for the field-aligned registered source and proves no physical decay ratio.

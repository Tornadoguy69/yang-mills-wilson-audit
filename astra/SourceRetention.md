# Same-period retention of the signed registered readings

The projections here are defined by the actual Wilson deletion estimates. The source part uses the slab identification, registration and separated four-point hypotheses of [Theorem B′, §3′](https://github.com/TORNADOG69/yang-mills-wilson-audit/pull/321), and the ordered positivity input of [#210](https://github.com/TORNADOG69/yang-mills-wilson-audit/pull/210). No purity seed is used. The result controls what is lost in a specified cut compression. It supplies no strict contraction on the remaining states.

## Projection at the actual period

Let $P$ now denote the **physical** registered period and $K_t$ the Perron-normalized transfer through physical length $t$ with $Z_P=\mathrm{Tr}\,K_P$. Work on the full spatial Haar space, extending positive-time operators by zero off the gauge-invariant subspace. The registered even circumference in sites allows actual opposite cuts with joint density $K_{P/2}(x,y)^2/Z_P$. All statements use that same period, spatial volume and coupling.

Let $x=(u,v)$ be survivor and omitted links, $q(v\mid u)$ a normalized decoder density in unit Haar. Define $Vf(u,v)=\sqrt{q(v\mid u)} f(u)$, $\Pi=VV^*$ and $R=I-\Pi$. Gauge equivariance makes this isometry intertwine the survivor and full gauge actions. If one-end decoding with the actual survivor and far-cut marginal has affinity at least $1-\eta$, its positive square root is a unit vector in the range of $\Pi$ acting on the first coordinate. Orthogonal projection therefore gives
$$\rho:=\mathrm{Tr}(R K_P)/Z_P=\|R K_{P/2}\|_2^2/Z_P\le1-(1-\eta)^2\le2\eta$$
for $0\le\eta\le1$. Norm subscripts denote Schatten norms. Thus $\rho\to0$ at each fixed physical period by [GaussianErase](GaussianErase.md) for $k=o(K^2)$ or [BoxErase](BoxErase.md) under its growing-box restriction, with the walk scale chosen for this same ring. No estimate on $Z_P$ itself enters.

## The source, sign and units

Use the original width-two real Hermitian slab $X$ in X55, with the actual registered normalization. True center separation is $4+u$, so the two raw arms are $u+2$ and $P-u-6$. For positive integer physical $b$ put
$$D=K_b X-X K_b,\qquad D^*=-D,\qquad d=2+b,\quad s=u+2-b,\quad \ell=P-u-6-b.$$
These choices are equivalent to [Audit](Audit.md)'s padded arms after moving the two surplus units per arm into the two slab ends. For aligned $u\ge b$,
$$F_{\rm reg}(u)=B_{\rm reg}(u-b)+B_{\rm reg}(u+b)-2B_{\rm reg}(u)
=\frac{\|A\|_2^2}{Z_P},\qquad A=K_{s/2}D K_{\ell/2}.$$
Indeed the positive terms in $\mathrm{Tr}(K_s D K_\ell D^*)$ have short arms $s+2b,s$ and the negative terms both have $s+b$. In each case total length including the two raw slabs is $P$. Fractional lengths in factorizations below denote spectral powers only. The actual raw traces are on aligned sites. The same proof works for $B_{\rm reg}(0)$ by using $D=X$, $d=2$, $s=2$, $\ell=P-6$. Retaining width two avoids an artificial zero arm at the first reading.

## Compression estimate

For $0<x<P/2$,
$$\|R K_x\|_{P/x}^{P/x}
=\mathrm{Tr}[(R K_{2x}R)^{P/(2x)}]\le\mathrm{Tr}(R K_P).$$
Indeed apply scalar Jensen to the spectral probability of $K_{2x}$ in each unit eigenvector of the compression on the range of $R$, then sum. No operator convexity at large exponent is asserted.

Take aligned $r=1$ strictly below $s$, $t=P/2-2d-r$, $x=(s-r)/2$, $y=(\ell-t)/2$. For each fixed reading and sufficiently large registered period, $x,y>0$, $x+y=P/4$. Put $B=K_{r/2}D K_{t/2}$. Then $A=K_x B K_y$ and Schatten Hölder gives
$$\|R A\|_2/\sqrt{Z_P}\le\rho^{x/P}(\mathrm{Tr}[(B^*B)^2]/Z_P)^{1/4}.$$
Indeed $x/P+1/4+y/P=1/2$ and $\|K_y\|_{P/y}=Z_P^{y/P}$. The right-hand projection costs the same with exponent $y/P$.

For $G=D^* K_r D\ge0$ and fixed aligned $r'=1\le t$,
$$\mathrm{Tr}[(B^*B)^2]=\mathrm{Tr}(K_t G K_t G)
\le\mathrm{Tr}(K_{2t-r'}G K_{r'}G).$$
The eigenbasis sum with nonnegative squared entries is symmetric convex in the arm split. This last step is essential since the symmetric split moves with the period. On the right the four slabs have gaps $r,r',r,2t-r'$ and total length $4d+2r+2t=P$. Upon expanding the signed slabs the raw centers have separation at least three, with the cluster at fixed physical offsets. Translate off the chart seam and use the registered separated four-point input at these placements. Thus the last trace divided by $Z_P$ stays bounded in the ordered limits for fixed $u,b$. No unregistered bare source prefactor may be dropped from this bound.

Finally the two commuting projections on the Hilbert-Schmidt kernel give
$$0\le F_{\rm reg}(u)-\frac{\|V^* A V\|_2^2}{Z_P}
\le (\rho^{2x/P}+\rho^{2y/P})
\left(\frac{\mathrm{Tr}(K_{2t-r'}G K_{r'}G)}{Z_P}\right)^{1/2}.$$
At every sufficiently large fixed extracted period take the mesh limit first. Both exponents are positive there. The right side goes to zero. Then take the extracted periods to infinity. This proof is **not uniform** along arbitrary diagonals since $x/P$ can tend to zero. The same reasoning at $u+b$ and at the raw denominator applies using the same decoder. Under the registered positivity and finite nonzero raw normalization hypotheses the resulting readings have the original ordered ratios. In particular one may use these compressed readings at each fixed aligned separation to test an ordered ratio.

The compressed object is the decoder-weighted amplitude $V^* A V$. It is not automatically the conditional mean of the signed path observable given survivors, and $V^*K_tV$ need not be a semigroup. No log-convexity or watchpoint propagation is assumed for compressed readings. The true #210 argument applies to the original readings. A strict ratio for arbitrarily late separations, or quantitative control on the residual degrees of freedom giving such a ratio, is still missing.

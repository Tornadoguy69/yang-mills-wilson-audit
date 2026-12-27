# Opposite-arm obstruction even with a transfer gap

This tests the inference in the [Dot fixed-reading review bundle](https://github.com/TORNADOG69/yang-mills-wilson-audit/blob/74a8e0d/2026-12-27-r7-1203-spectral-susceptibility-and-source-probes.zip) from small ordinary thermal curvature and separated data. Dot explicitly leaves the cut likelihood open. This is an abstract transfer counterexample, not SU(2). It illustrates why a small thermal trace cannot by itself close this particular forecast comparison, even in situations where a direct transfer gap proof would succeed.

## Fixed geometry

Let $P=2h$ be a multiple of four, $d>0$ a fixed integer, and use the width-two conventions of FullCircle. Fix positive even $b,u$ with $u\ge b$, put $w=2+b$, $i=(u+2-b)/2$ and $j=h-w-i$. Take $P$ large so $j>0$ and $h>d$. For a real Hermitian width-two insertion $X_a$, $D=[K_b,X_a]$, $M=K_i D K_j$ and $N=M K_d$. In the same period the balanced and extended squared forecasts are
$$D_B=\|M\|_2^2/Z_P,\qquad
D_C=Z_P^{-1}\sum_{x,y}|N(x,y)|^2 K_{h-d}(x,y)/K_{h+d}(x,y).$$
Indeed the original joint law on the extended cuts is the product of the two arm kernels divided by $Z_P$, and the conditional forecast is $N/K_{h+d}$ entrywise. Hilbert-Schmidt squares use counting measure. All comparisons first take the inner limit at fixed period.

## A common family independent of the period

Take $a\downarrow0$ through aligned meshes. Put $n=\lfloor(\log(1/a))^{1/3}\rfloor\ge4$, $L=\sqrt n$, $\epsilon=a^{1/(2n)}$. On the chain $0,\ldots,n$ use
$$H_a=\mathrm{diag}(1,L,\ldots,L,0)-\epsilon A-aJ,$$
where $A$ is the path adjacency and $J$ interchanges the two endpoints and vanishes on the interior. Tensor its heat operator with the two-state spin heat operator of generator $(I-\sigma_x)/2$ and write $K_t$ for the resulting product heat operator. The one-step transfer is $K_a$. It is positive definite, real symmetric and strictly positive entrywise by the connected positive walk expansion. The operator norm perturbation of the diagonal chain is at most $2\epsilon+a$, so the gap of the product Hamiltonian is at least $1-2(2\epsilon+a)$ by the variational principle. A scalar shift to Perron normalization cancels from all ratios. We use the unshifted operators.

Use the real symmetric mark $W=J\otimes\sigma_z$, odd under flipping the spin, and the time-even slab
$$X_a=K_{1-a}(W K_a+K_a W)K_{1-a}/2.$$
On a path this is the average of the scalar marks $W(x,y)/K_a(x,y)$ on the bonds just to the left and right of the center. The nonzero entries require the endpoint shortcut with unchanged spin. Its single-jump contribution to $K_a$ is at least $a^2 e^{-a}(1+e^{-a})/2$. Thus the scalar mark grows at most polynomially in $1/a$. It tests a global shortcut on the internal chain, with no Wilson plaquette locality.

At fixed $P$, replacing the entire chain generator by its diagonal part changes every heat kernel up to time $P$ in operator norm by $O_P(\epsilon)$ by the Duhamel integral. The factor from the small negative energy is bounded by $\exp(P(2\epsilon+a))$. Each fixed separated marked trace therefore changes by $O_P(n\epsilon)$ with constants depending also on the fixed number of marks. The diagonal comparison confines any nonempty marked product to the two endpoints in a trace. Its slab converges there to $K_1 W K_1$ for the diagonal chain, with error $O(a)$. Thus all fixed separated marked moments exist and are bounded. The ordinary partition masses satisfy
$$Z_t\to (1+e^{-t})^2\qquad(t>0\text{ fixed}),$$
since $(n-1)e^{-t\sqrt n}\to0$. Both $Z_{P+2d}Z_{P-2d}/Z_P^2-1$ and $Z_{P+4d}Z_P/Z_{P+2d}^2-1$ therefore vanish exponentially in the outer limit. The normalized marked right spectral susceptibility also stays bounded at fixed readings. In a transfer eigenbasis put $B=D^* K_{2i}D$. The diagonal bound $B_{ll}^2\le(B^2)_{ll}$ gives
$$1+\chi^2_{\rm spec}\le\frac{\mathrm{Tr}(K_{4j-P} B^2)}{Z_P D_B^2}.$$
This uses $4j-P\ge0$, true eventually for fixed $i,w$. The right side stays finite by the same comparison and the following explicit denominator.

In the diagonal limit $W$ pairs the ground state with energy two, and exchanges the two energy-one states. The commutator cancels the degenerate pair. With $c=e^{-2}(1-e^{-2b})$,
$$D_B\to c^2(e^{-4i}+e^{-4j})/(1+e^{-P})^2.$$
This is positive also after the outer limit. The balanced ratio at $u+b$ to $u$ tends to $e^{-2b}$, a strict contraction.

## Endpoint likelihood

Put $s=h-d$, $t=h+d$. On every chain pair the entrywise time ratio is at most $e^{(t-s)L}$. Compare positive ordered jump integrals path by path after rescaling their simplexes. A path of length $m$ has the extra factor $(s/t)^m$ and the integrated diagonal penalty costs at most $e^{(t-s)L}$. The spin factor is at most two from its explicit two-state kernel.

On either ordered endpoint pair separate paths without the shortcut. Their length is at least $n$, so the time ratio for their contribution is at most $e^{2dL}(s/t)^n$. The numerator contribution from all paths using the shortcut is $O_s(a)$ by Duhamel with perturbation $aJ$. The denominator contains the monotone path of length $n$ contributing at least $e^{-tL}t^n\sqrt a/n!$. The chain ratio on the endpoint pairs is thus at most
$$e^{2d\sqrt n}(s/t)^n+O_s(\sqrt a\,e^{t\sqrt n} n!/t^n)=o(1).$$
Indeed $\sqrt a\le e^{-n^3/2}$. This takes $a\to0$ at fixed $P$, so $s/t<1$ is fixed.

Outside those endpoint pairs the diagonal-comparison marked matrix vanishes. The actual squared Hilbert-Schmidt mass there is at most $O_P(n\epsilon^2)$ by operator norm comparison. Even multiplied by $2e^{2d\sqrt n}$ this vanishes since $\epsilon\le e^{-n^2/2}$. Hence $D_C/D_B\to0$ at **each fixed sufficiently large period**.

This failure is compatible with the true strict balanced ratio. It rules out a route using just the ordinary curvature, spectral susceptibility, positivity and separated moment bounds for general transfers. It neither proves nor disproves the right-arm estimate for the actual local Wilson shear. A successful right-arm argument would have to control the marked mass of exceptionally small bridge likelihoods, or avoid the unbalanced conditional forecast entirely.

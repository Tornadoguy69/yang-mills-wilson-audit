# Repeated projection through the entire circle with the actual shear

This removes the long source pads of [IteratedRetention](IteratedRetention.md) by using the **full** registered convergence hypothesis. It is conditional on the underlying family and dictionary, independently of a gap or thermal estimate. Throughout use the same transfer normalization for all arms, the source, and the periodic trace. No change of volume in the estimates.

## The extra arity is available at fixed period

At the pinned revision, [AcceptanceSpec.lean](https://github.com/yang-mills-group/YM/blob/319ecd5274241200b27bb5b143a59133fd670ea6/submissions/openai-20261028/checks/AcceptanceSpec.lean#L34-L47) includes public_limit in LatticeAndScale, which is a field of Accepted. In [PublicWilson.lean](https://github.com/yang-mills-group/YM/blob/319ecd5274241200b27bb5b143a59133fd670ea6/submissions/openai-20261028/submission/PublicWilson.lean#L73-L90), Converges quantifies over all arities, token lists and separated tests and gives mesh convergence at **every suitable** period for that test. In particular fix a physical period $P$ first. The arity and test can now be chosen for this particular period. One obtains no uniformity in those choices.

Assume the calibrated shear, real reflection and support dictionary of [#64](https://github.com/TORNADOG69/yang-mills-wilson-audit/pull/64) and [#321 X55](https://github.com/TORNADOG69/yang-mills-wilson-audit/pull/321). Use the unpadded width-two registered Hermitian insertion $X$, including its scalar once. As $4\mid P$, $m=P/2$ is even. Use $m$ translates of the registered bump at spatial origin and times
$$-P/2+1,\ -P/2+3,\ \ldots,\ P/2-1.$$
The compact supports lie strictly inside the centered chart by radius $1/4$, and pairwise time distances on the circle are at least two. The product is a separated test, with no coincident arguments.

Here is the extension needed beyond X55's strictly disjoint slab windows. Each fixed stencil enlarges a bump's time support by at most $R_0 a<3/4$ for sufficiently fine mesh. Thus each insertion is strictly interior to its width-two slab, even across the periodic seam. In the transfer product each touching pair shares one spatial boundary slice with no insertion there. Integrate its Haar coordinates once. The two boundary half weights multiply to one full spatial weight, and the lists of temporal links of the two slabs are disjoint. The gauge projections sew at their common invariant slice. The same rule closes the seam. All Perron factors multiply to the factor for the full length $P$. This proves the trace dictionary directly here without assuming the touching-window case of X55. Since $m$ is even,
$$C_P(a)=\frac{\|X\|_m^m}{Z_P}=\frac{\mathrm{Tr}(X^m)}{Z_P}=O_P(1)$$
by the registered mesh limit. This is a norm of a **slab operator**. It is not a pointwise moment of the unsmeared field. No outer limit of these increasing-arity bounds is taken.

## All exposed intervals and both source endpoints

Let $K_t$ be the fine physical transfer, $Z_P=\mathrm{Tr}(K_P)$, $\Pi=VV^*$ any gauge-compatible isometric projection with $\rho=\mathrm{Tr}((I-\Pi)K_P)/Z_P$. Use $T=V^*K_\tau V$ and $X_c=V^*XV$, with $\tau=1$ or an aligned reciprocal integer physical step. Let $Q=\Pi K_\tau\Pi$. For each valid raw reading $v\ge0$ use
$$a_v=v+2,\qquad c_v=P-v-6,\qquad
B_c(v)=Z_P^{-1}\mathrm{Tr}(T^{a_v/\tau}X_cT^{c_v/\tau}X_c).$$
We take $P$ large enough that both arms are positive. The trace equals the corresponding full-space trace with $Q$ and $X$, since each nonempty power has $\Pi$ on both ends.

Split the two arms into positive integer slots $t_j\le P/2$, at most three in total. Use the accumulation bound of IteratedRetention on each slot and telescope. Hölder uses the two source reciprocal exponents $2/P$ and slot exponents $t_j/P$, totaling one. With $\alpha=\min(1,P\rho/\tau)$,
$$|B_c(v)-B_{\rm reg}(v)|\le
E_v:=2 C_P(a)^{4/P}\sum_j\alpha^{t_j/P}.$$
One may take $P/2$ as the first slot of a longer arm. The partition bound there allows $Z_P$ to be replaced after comparison by $\mathrm{Tr}(T^{P/\tau})$ if $\rho/\tau\to0$ at fixed $P$. The ratio at a fixed period uses a common denominator in either convention.

Set $D_c=T^{b/\tau}X_c-X_c T^{b/\tau}$ for fixed positive integer shift $b$. Then $D_c^*=-D_c$, and direct expansion gives
$$F_c(u)=B_c(u-b)+B_c(u+b)-2B_c(u)
=Z_P^{-1}\mathrm{Tr}(T^{(u+2-b)/\tau}D_c T^{(P-u-6-b)/\tau}D_c^*).$$
In particular this works at $u=b$. This is the commutator of the compressed operators, not a claim that compression commutes with taking products. Its squared-entry expansion gives nonnegative log-convex readings. Every arm between the original width-two insertions now uses the **same** compressed transfer.

## Error relative to the signal

Write $e_u=E_{u-b}+E_{u+b}+2E_u$. A verified inequality
$$F_c(u+b)+e_{u+b}\le q (F_c(u)-e_u),\qquad F_c(u)>e_u,$$
would certify the original ratio. At fixed $u$ and each sufficiently late extracted $P$, if $\rho/\tau\to0$, then $e_u/F_{\rm reg}(u)\to0$. Indeed the numerator vanishes by the fixed-period estimate, and the inner mesh limit of the denominator is positive on the eventual period tail by the registered nonzero normalization and [#210](https://github.com/TORNADOG69/yang-mills-wilson-audit/pull/210). The same holds at $u+b$. Thus a uniform strict margin on the compressed ratio for arbitrarily late **fixed** aligned readings in this order would pass with any slightly weakened constant. No error estimate here is uniform for readings moving with the cutoff.

The construction applies to the [sparse](GaussianErase.md) and [box](BoxErase.md) decoders. It has no proof of strict contraction on their surviving Hilbert spaces, nor a proof that the spatial links left by those decoders can all be coarsened to a fixed physical mesh. The earlier four-point proof remains useful under its weaker source hypothesis.

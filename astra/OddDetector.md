# Spatial odd reflections and a clipped physical detector

We give an estimate for the actual signed registered mark on its original compact support. The normalized reflection *direction* can be retained with a bounded detector. Its reflected **size** can still tend to zero. This distinction matters for the change-of-window estimates in [Dot's 10:48 handoff](https://github.com/TORNADOG69/yang-mills-wilson-audit/blob/c2629b1/handoff/STATUS-DOT.md).

## One direction on the actual ring

Let $N=P/a$. Choose an integer width $w$ in sites, twice a fixed early denominator in the [accepted schedule](https://github.com/yang-mills-group/YM/blob/319ecd5274241200b27bb5b143a59133fd670ea6/submissions/openai-20261028/submission/YM/Lattice/Scale.lean), large enough that the fixed stencil centered at the midpoint is strictly interior in that direction. All later denominators are multiples of the early one and $4\mid P$. Hence $p=N/w$ is even. Use $p$ consecutive such slabs about any common residue of anchor centers modulo $w$.

Suppose $U_i$ is a real gauge-invariant path variable in slab $i$, odd under reflection through its midpoint, with $|U_i|\le M_i$. The variable may involve every transverse coordinate. Then
$$
 \mathbb E\exp(t\sum_i U_i)\le\exp\left(\tfrac52 t^2\sum_i M_i^2\right).
$$
The transfer direction here is spatial. The same positive Wilson transfer and half-weight sewing apply by isotropy with transverse time links retained.

For a positive operator $K$ and a skew-adjoint $T$, both Schatten $p$, one has
$$\|K+T\|_p^2\le\|K\|_p^2+4\|T\|_p^2.$$
Indeed for each singular pair $(u_i,v_i)$ with $(K+T)v_i=\sigma_i u_i$, let $x_i=(u_i+v_i)/2$, $z_i=(u_i-v_i)/2$. Then
$$\sigma_i=\langle x_i,Kx_i\rangle-\langle z_i,Kz_i\rangle+2\operatorname{Re}\langle z_i,T x_i\rangle
\le\langle x_i,(K^2+4T^*T)x_i\rangle^{1/2}.$$
Use Cauchy with $\|x_i\|^2+\|z_i\|^2=1$. The $x_i$ are Bessel with bound one by the two orthonormal families. Jensen, allowing extra mass at zero, bounds $\sum\sigma_i^p$ by $\mathrm{Tr}(K^2+4T^*T)^{p/2}$, and the Schatten triangle finishes.


Write $K$ for the unmarked slab transfer, normalized so $\mathrm{Tr}(K^p)=Z_P$. The insertion kernel $Q$ of $U_i/M_i$ satisfies $Q^*=-Q$ by reflection and $|Q|\le K$ pointwise. Skip zero marks. By the chord bound for the real exponential, the tilted kernel satisfies
$$0\le A_i(t)\le K\cosh s+Q\sinh s,\qquad s=t M_i.$$
Even Schatten norms respect absolute kernel domination by a nonnegative kernel, by expanding $\mathrm{Tr}[(A^*A)^{p/2}]$ on the ring. Consequently
$$\|A_i(t)\|_p\le\sqrt{1+5\sinh^2 s}\,\|K\|_p
\le\cosh^5(s)\|K\|_p\le e^{5s^2/2}\|K\|_p.$$
All kernels come from finite compact products with Haar integration and the boundary gauge projection. Trace Hölder for the $p$ slots and division by $Z_P$ give the claim.

For one such variable per site of this axis, apply probability Hölder across the $w$ residues with exponent $w$ and optimize the two Chernoff bounds. Without independence,
$$\Pr(|\sum_j U_j|>R)\le2\exp[-R^2/(10w\sum_j M_j^2)].$$

## Two odd axes of the same shear

Take the real signed difference $f$ of the two registered compact smears in [CutSweep](CutSweep.md) with the original coefficients and time shifts. The spatial shear stencil at each anchor transforms by a minus sign under either axial reflection 1 or 2 about that anchor, including its time-even projection. The scalar weights need no symmetry for this step. At fixed physical reading and period the absolute per-anchor contribution, with the $a^4$ and both weights included, is bounded by $A_N=N^{o(1)}$, taken at least one, by the fixed stencil calibration in [PrivateChains](PrivateChains.md). Group terms with coordinates $(x_1,x_2)=(i,j)$ into $f_{ij}$. Then $|f_{ij}|\le M=N^2 A_N$ by summing over the other two coordinates.

For fixed $i$, apply the preceding estimate along axis 2 to $R_i=\sum_j f_{ij}$. Clip each $R_i$ symmetrically at $L=M\sqrt{10wN}\log N$. The clipped variable is still local and odd in axis 1. Apply the estimate along 1 at threshold $T=L\sqrt{10wN}\log N$. A union bound for the row errors gives
$$\Pr(|f|>T)\le2(N+1)e^{-(\log N)^2},\qquad T=10wNM(\log N)^2=N^{3+o(1)}.$$

The detector $B=\mathrm{clip}(f,-T,T)/T$ has unit sup bound, is gauge invariant, preserves odd symmetries of the signed mark and uses only its original physical support. Since $\|f\|_\infty\le N^2M$, $\|TB-f\|_2=o(N^{-k})$ for every fixed $k$. On the actual original pair of time cuts $A$ let $h=P_A f$, $F=\|h\|^2$. Thus
$$T\mathbb E[hB]=F+o(N^{-k}),\qquad T^2\|P_A B\|^2=F+o(N^{-k})$$
by conditional contraction and the polynomial bounds. At a fixed reading with positive finite inner limit of $F$ the squared normalized reflected overlap tends to one. For any source window $W$ containing the mark,
$$\|P_W h\|_1/\sqrt F\ge(1-o(1))\sqrt F/T.$$
The detector lives on the source window. The projected detector $P_A B$ may require **all** cut data. Even scaling the unclipped mark by its deterministic sup preserves direction. The gain here is one power of mesh resolution in absolute size. There is still a divergent inverse reflected norm in a bounded-proxy stretch error. No uniform positive size, localized cut capture, or physical contraction follows. All estimates precede the outer large-period limit at fixed reading, then the late-reading question.

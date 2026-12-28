# Random deletions inside a dense conditional reveal

Use [DenseGradient](DenseGradient.md) and [SpecifiedLink](SpecifiedLink.md). Let $Y$ be the previous cut data, $B$ the new block, $g=P_{Y,B} f-P_Y f$, $G=\mathbb E g^2$. Choose $m$ candidates $S\subset B$ of a common spatial link color (one orientation, transverse checkerboard parity). For each candidate suppose the paths of $d=3$ or $4$ of its spatial staples are observed in $Y,B\setminus S$. We control simultaneous removal of a growing random subset from this densely observed graph.

Write $D_i^2=\|P_{Y,B} f-P_{Y,B\setminus\{i\}} f\|^2$. With $b=6-d$, let $r_i$ be the norm of the sum of the $d$ known staple quaternions and put $u(r)=\min(b,b^2/(2r))$, $u(0)=b$. Then
$$D_i^2\le C(1+\beta)^3\mathbb E[e^{\beta u(r_i)}|\nabla_i g|^2].$$
Indeed conditional on all observed links except $i$, the bath parameter divided by $\beta$ is a mixture of vectors $s+T$, $|s|=r_i$, $|T|\le b$. The common mass argument of SpecifiedLink gives overlap cost exponent $b$ from the diameter $2b$. For $r\ge b/2$ use instead the common cap centered on $s/r$. The excess over the value there is at most $\max_{|z|\le b}(\sqrt{r^2+2rz+b^2}-r-z)=b^2/(2r)$, attained at $z=-b^2/(2r)$. The component Poincaré and mixture argument now applies to $g$ itself.

### Counting with the actual law

For each upper endpoint $v$ in a subdivision of $[0,d]$ of mesh at most $1/(1+\beta)$, use #36 with tilt fraction $\beta/(1+\beta)$. The $d$ face deficits sum to at least $d-r_i$ and are disjoint among candidates. For any subset $I$,
$$
 \Pr(r_i\le v\text{ for all }i\in I)\le
 [C(1+\beta)^6 e^{-\beta(d-v)}]^{|I|}.
$$
Expand the exponential moment at one of the count to see that with probability at least $1-N^{-60}$ the count is at most $C' m(1+\beta)^6e^{-\beta(d-v)}+60\log N$ for this endpoint.

Condition on the common **observed** complement of $S$. Each bin is now deterministic. DenseGradient applies to the observed conditional density of $S$ with this fixed base, acting on just the bin. Indeed the analytic proof uses only the deterministic sup bound on the original $f-P_Yf$ and product structure given the full complement of the active variables. It does not center the mark again. Thus the cost for that bin is its square root count times a logarithmic power and the conditional second moment of $g$ plus $N^{-30}$ inside the parentheses. The exceptional count event contributes negligibly by $\|g\|_\infty\le N^5$, $m\le6N^3$, and $e^{b\beta}\le N^2$ eventually.

Choose $O(1+\beta)$ bins. The maximum of $u(r)-(d-r)/2$ is $a_d=1/2$ for $d=4$ and $a_d=9/4$ for $d=3$, by convexity above the breakpoint and monotonicity below. Changing the endpoint by the bin width costs a bounded factor. Consequently
$$
 \sum_{i\in S}D_i^2\le
 C(\log N)^{C'}(\sqrt m\, e^{a_d\beta}+e^{b\beta})(G+N^{-30}).
$$

### Cumulative effect

At each step delete a uniformly chosen remaining candidate independently of the fields. Their known staples remain present, and the squared gain of the remaining block given $Y$ cannot increase. Average the last estimate over choices at each step and telescope orthogonal projection losses. For $k\le m/2$ deletions $D$,
$$
 \mathbb E_{\rm mask}\|P_{Y,B}f-P_{Y,B\setminus D}f\|^2
 \le Ck(\log N)^{C'}(m^{-1/2}e^{a_d\beta}+m^{-1}e^{b\beta})(G+N^{-30}).
$$
For $m\asymp N^3$, $d=4$, take $k\le N^{3/2-\gamma/2-\epsilon}$ with $\gamma=11/(3\pi^2)$ and any fixed positive $\epsilon$. For $m\asymp N^2$ and $d=3$, take $k\le N^{1-9\gamma/4-\epsilon}$. The latter exponent is positive for sufficiently small $\epsilon$. This applies to transverse links on an advancing layer with the previous layer present, using two in-plane staples and one backward staple. It does not automatically apply to the first layer. If a reveal is reordered to expose the deleted set last in its own block, the estimate bounds the final conditional gains. With full restoration before each next block, these bounds sum using $\sum G=F$ and at most $6N^3$ blocks.

These are losses in expectation over masks at fixed reading and sufficiently late fixed period as the mesh is refined. The argument does not delete a positive fraction of the layer, iterate deletions with vanished staples, or localize a positive fraction of the remaining signal.

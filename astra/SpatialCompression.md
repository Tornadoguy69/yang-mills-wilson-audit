# A finite output for entire spatial cuts under a bounded entropy hypothesis

December 26. This addresses the spatial size left in FiniteCuts.md. The output size below is independent of mesh if the aspect-four log impurity stays bounded at a single fixed physical geometry. It need not be below any gap threshold. There is also an a posteriori loss bound that does not assume a trace estimate. Neither the boundedness hypothesis nor the required comparison of the outputs has been established for the accepted trajectory.

Use the symmetric full-cut density $p=K^2$ pointwise on the short torus of even side $n$, with $K=T^{n/2}/\sqrt{Z_n}$, three transverse sides $2n$ and the gauge projection retained. Let $\mu(dx)=m(x)dx$ be either marginal. The vectors
$$ w(x)=K(x,\cdot)/\sqrt{m(x)} $$
are unit vectors, namely square roots of the conditional densities of the opposite cut. They and their inner products are invariant under independent endpoint gauges. Their uncentered second moment is the **operator** square $K^2$. Put
$$ S=\mathrm{Tr}\,K=Z_{n/2}/\sqrt{Z_n},\qquad S^2=\exp b,\qquad b=2\log Z_{n/2}-\log Z_n.$$
This is aspect four at time $n/2$ with the same spatial box and coupling. It is not the aspect-two seed on a smaller spatial box.

### Compression loss

For any rank at most $R$ orthogonal projection $P$ let $e=\int\|(I-P)w(x)\|^2d\mu(x)$. Label $x$ by the nearest point to $Pw(x)$ of a radius-$\delta$ net of the projected unit ball, using a measurable tie rule. A maximal separated set has size at most $(1+2/\delta)^R$ by packing. Apply the same labeling to the second cut and let $p_c$ be the resulting table. Then
$$0\le\alpha(p)-\alpha(p_c)\le\arccos\!\left(\max\{0,1-2(e+\delta^2)\}\right),\quad
\alpha(p)=\arccos(A(p)^{1/4}).$$

Indeed on $\mu\otimes\mu$ take the unit amplitude $F(x,y)=K(x,y)/\sqrt{m(x)m(y)}$. Projection onto the first label with the full second endpoint retained costs at most $e+\delta^2$ in squared norm. Use the net point divided by $\sqrt{m(y)}$ as trial function and orthogonality to the discarded subspace. Symmetry gives the same bound on the second side. These two conditional projections commute, so their combined squared loss is at most the sum. If $M$ is the conditional mean of $F$ on the label pair, $C=\sqrt{\mathbb E[F^2|\mathrm{labels}]}$ is the lifted table amplitude and $C\ge M\ge0$. Thus $\langle F,C\rangle=\langle M,C\rangle\ge\|M\|^2\ge1-2(e+\delta^2)$. Apply the sphere and decoration bounds in CutComparison.md.

The leading $R$ eigenvectors give $e\le S^2/(4R)$ for $R\ge1$. Indeed the omitted sum of squared eigenvalues of $K$ is at most $t(S-Rt)$ where $t$ is the next eigenvalue. Thus for $b\le B$ independent of cutoff and period one may choose $R,\delta$ once at any prescribed angular accuracy. The labels are collective observables, with no claim of spatial locality.

### Conditional densities give an alternative construction without diagonalizing the transfer

Start with the empty span. For the current span projector $P$ put $v=(I-P)w$ and $D=\int v\otimes v\,d\mu$. Stop if $e=\mathrm{Tr}\,D=0$. Otherwise draw the next cut $x$ from $\|v(x)\|^2d\mu/e$ and add its row. The expected decrease in $e$ is exactly $\mathrm{Tr}(D^2)/e$ by the rank-one projection formula. Since $\mathrm{Tr}\sqrt D=\|(I-P)K\|_1\le S$, Hölder on the eigenvalues gives $e^3\le S^2\mathrm{Tr}(D^2)$. Hence
$$\mathbb E e_R\le S^2/(R+S^2).$$
Indeed the means obey $u_{j+1}\le u_j-u_j^2/S^2$ by Jensen, and reciprocals grow by at least $1/S^2$ until termination. This is an existence bound and an ideal sampling scheme, not a claim that exact conditional sampling is efficient.

For any chosen rows $x_i$ compute the Gram matrix $G$ of their $w$ vectors and $h_i(x)=\langle w(x_i),w(x)\rangle$. Each such entry is an affinity of two conditional laws on the same periodic torus. With the Moore–Penrose inverse,
$$ e_R=1-\int h(x)^tG^+h(x)\,d\mu(x). $$
This follows by projecting onto the row span. It works with repetitions and needs no absolute pressure. An upper certificate on this residual can replace **all** use of $b$ for the chosen rows. Evaluating the integral accurately in four dimensions is a missing step.

### Exact threshold and obstruction

Compare the table with any certified reference $r$ of log impurity at most $z_0$ by the coupling inequality of CutComparison.md. Discard empty cells. Wilson positivity makes the remaining table positive. For the desired seed the sufficient budget on each axis is
$$
\arccos(e^{-z_0/4})+\arcsin(\tanh(E_c/2))
 +\arccos(\max\{0,1-2(e_R+\delta^2)\})\le\arccos(e^{-.022/4}).
$$
Here $E_c$ uses the actual table and a coupling of its marginals with those of $r$. This inequality is open. A bounded $b$ by itself only bounds how many labels are needed. Even a very large constant bound on $b$ would give this reduction, but no such bound follows here from compactness of ordinary block marginals. There is no substitution of these labels for the registered shear. Only a successful full seed would invoke Audit.md.

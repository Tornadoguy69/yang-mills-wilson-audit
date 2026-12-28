# A gradient estimate for dense conditional reveals

Use [CutSweep](CutSweep.md) and [PrivateChains](PrivateChains.md). All short loops may overlap. Write $N=P/a$, $k=\lceil64\log N\rceil$. Let $Y$ be earlier links on the two cuts and $X$ a disjoint new block. Set $b_0=f-P_Y f$, $g=P_{Y,X} b_0$, $G=\mathbb E g^2$. The signed insertion is supported away from both cuts and $\|b_0\|_\infty\le N^5$ eventually at fixed reading and period. Thus $g=P_{Y,X} h-P_Yh$ for the original forecast $h=P_A f$. For any deterministic set $S$ of $m\ge1$ new links,
$$
 \boxed{\sum_{i\in S}\mathbb E|\nabla_i g|^2\le C\sqrt m\,k^{5/2}(1+6\beta+2k)^2(G+N^{-30})}.
$$
Use unit three-sphere metrics. This averages over earlier observations. It applies to the entire right tail or to any single reveal.

## Product estimate

First use one orientation and transverse-parity class as in StraightProducts. No two selected links share a plaquette. Given the complete complement of $S$, $b_0$ is fixed and the selected links have product density $W=\prod w_i$ against Haar. The factors are proportional to $e^{x_i y_i}$ with $0\le x_i\le6\beta$ and $y_i$ the projection on the unit quaternion determined by the staple, arbitrary at zero. Write $p$ for the marginal density of $(Y,X)$ and $q=pg$. Do not recenter on $X\setminus S$.

For $\Delta=\sum_{i\in S}\Delta_i$ the nonpositive Laplacian and $P_t=e^{t\Delta}$ acting just on these links, we have
$$|\Delta_i^j w_i/w_i|\le D_k^j,\qquad D_k=5(1+6\beta+2k)^2,\quad j\le k.$$
Indeed acting on polynomials after conjugation by the weight gives $(1-y^2)(\partial_y+x_i)^2-3y(\partial_y+x_i)$. Degree increases by at most two and each step costs at most $D_k$ in coefficient sum norm. The ratios have mean zero under $w_i$ for $j>0$.

The comparison $e^{-D_1t}\le P_tw_i/w_i\le e^{D_1t}$ follows by positivity from $|\partial_tP_t w_i|\le D_1 P_t w_i$. The log ratio has nonpositive mean under $w_i$. By Hoeffding's lemma, conditional independence and posterior Jensen,
$$
 R_t=P_t p/p,\qquad \mathbb E_p R_t^s\le\exp(s^2 m D_1^2t^2/2),\qquad s\ge1.
$$
Indeed the marginal ratio is the conditional mean of $P_tW/W$ given $(Y,X)$. Differentiations here are finite-lattice operations with smooth positive densities in the active links.

By positive kernel Cauchy and Hölder for $r\ge2$,
$$\|P_t(pv)\|_{L^2(1/p)}^2\le
\|v\|_{L^{2r/(r-1)}(p)}^2
 \exp((r+1)^2 m D_1^2 t^2/(2r)).$$
The left integral uses Haar with weight $1/p$. It is bounded by $\int P_t(p|v|^2)R_t$, and the $r$-moment under the output law uses the $(r+1)$-moment under $p$.

## Derivative bound including the denominator

Set $\tau=(16eD_k\sqrt{mk})^{-1}$ with $e$ Euler's number. For $0\le t\le\tau$, take $r=k,v=g$. Then $\|P_t q\|_{L^2(1/p)}\le C\sqrt{G+N^{-30}}$ since $\|g\|_{2k/(k-1)}^2\le N^{10/k}G^{1-1/k}$ and $N^{40/k}$ is bounded.

In the fourth moment of $\Delta^k W/W$, expand four ordered lists of $k$ indices. An index appearing just once gives zero by independence and centering. Remaining assignments use at most $2k$ distinct indices, hence at most $(4k)^{4k}m^{2k}$ assignments by partition into equality classes. By posterior Jensen on $b_0\Delta^k W/W$,
$$\|\Delta^k q/p\|_{L^4(p)}\le N^5(4k D_k\sqrt m)^k.$$
Use the heat inequality with $r=2$ on this argument in Taylor's integral remainder. Uniformly on $[0,\tau]$ the degree $k-1$ Taylor polynomial differs from $P_tq$ in $L^2(1/p)$ by at most $C N^5(4eD_k\sqrt m\,\tau)^k=o(N^{-30})$. The polynomial Markov inequality on $[0,\tau]$, by scalar duality, now gives
$$\|\Delta q\|_{L^2(1/p)}\le C k^2\tau^{-1}\sqrt{G+N^{-30}}.$$

Also $\|\Delta p/p\|_{L^k(p)}\le C D_1\sqrt{mk}$ by the bounded independent centered sum on the full complement followed by posterior Jensen. Integration by parts on the group gives the exact sign
$$\int p|\nabla_S g|^2=-\int g\Delta q+\tfrac12\int g^2\Delta p.$$
Apply Cauchy to the first term and Hölder with exponents $k/(k-1),k$ to the second. Summing over at most six colors costs at most $\sqrt6$ in the square root of the link count. This proves the stated bound. The gradients are intrinsic and the quadratic energy is gauge invariant by the bi-invariant metric.

## Implication for the entire sweep

Write $\mathcal L_j=-p_j^{-1}\operatorname{div}_{X_j}(p_j\nabla_{X_j})$ on the observed data through block $j$, varying just its fresh links. It is the nonnegative generator defined by this Dirichlet form, with ordinary marginal weight, including the actual induced interactions. Let $g_j$ denote the corresponding signed forecast increment. At most $6N^3$ nonempty blocks are possible. With $m_j$ their sizes and $A>0$, spectral Markov and $\sum_j G_j=F$ give
$$
 \sum_j \|\mathbf 1_{[A\sqrt{m_j}k^{9/2},\infty)}(\mathcal L_j)g_j\|_2^2
 \le (C/A)(F+6N^{-27}).
$$
Here $\beta=O(\log N)$ as in PrivateChains. All weights are the original marginals. No uniform lower spectral bound is invoked. At every fixed reading then sufficiently late fixed period divide by the positive reading and take the mesh limit, then the extracted periods. This bound is uniform over deterministic orders including the seams. It allows the remaining signal in the low part of every block to be distributed over many spatial layers. The spectral parameter here concerns variation of cut variables, not energy of time translation.

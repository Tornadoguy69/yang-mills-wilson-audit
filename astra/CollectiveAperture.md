# Bounded arrays of spatial shear detectors

A square array of bounded raw Wilson tests individually odd in both shear directions admits arbitrary real weights with bounded sum of squares, even when the tests differ. A response of critical order $1/\sqrt T$ on a fixed box would suffice for bounded collective capture. Its lower bound remains open.

## One axis without divisibility

Take disjoint spatial slabs of common even width $\ell$ in sites, center spacings including the cyclic gap at least $L>\ell$, with $L$ integral and $2L<N$ on a ring of $N$ sites. Require an even integer $p$ strictly between $N/L$ and $N/\ell$. This holds eventually for fixed positive physical spacing slack in the ordered limits. Real gauge-invariant tests $Y_i$ supported strictly inside their slabs and odd through their respective site midplanes may use every transverse coordinate. For $|Y_i|\le M_i$ we have
$$
 \mathbb E e^{s\sum_iY_i}\le e^{(5/2)s^2\sum_i M_i^2},\qquad
 \mathbb E\Big(\sum_i Y_i\Big)^2\le 7\sum_i\mathbb E Y_i^2 .
$$

Use the positive spatial Wilson transfer $K$ with boundary half weights and gauge projection of [OddDetector](OddDetector.md), $Z_N=\operatorname{Tr}K^N$. For nonzero marks the insertion $Q$ of $Y_i/M_i$ is skew by reflection and absolutely dominated as a kernel by $K^\ell$. The chord upper bound replaces each tilted kernel in the trace by the nonnegative kernel $K^\ell\cosh(sM_i)+Q\sinh(sM_i)$ **before** any fractional powers.

Set $\delta=N/p-\ell$. Sandwich each replacement between powers $K^{\delta/2}$ taken from adjacent gaps. In Schatten norms
$$
 \|K^{\delta/2}QK^{\delta/2}\|_p^p\le
 \operatorname{Tr}K^{p\delta}|Q|^p\le Z_N.
$$
Indeed $Q$ is normal with commuting polar factors, so Hölder bounds the sandwiched norm by $\|K^{\delta/2}|Q|^{1/2}\|_{2p}^2$. Interpolate $K^{p\delta z/2}|Q|^{pz/2}$ from operator norm at most one on $\Re z=0$ to Hilbert-Schmidt norm at most $(\operatorname{Tr}K^{p\delta}|Q|^p)^{1/2}$ on $\Re z=1$, evaluating at $1/p$. Equivalently apply scalar three-lines to the trace against the norming dual matrix with singular values $s_j$ replaced by $s_j^{(2p)'(1-z/2)}$, keeping zeros zero. Use finite spectral truncations of both factors, then operator norm convergence in the interior and trace convergence on the right by the Hilbert-Schmidt kernels. Finally $p\delta=N-p\ell$ is integral and $|Q|^p=(-1)^{p/2}Q^p$, so kernel domination on the integer trace gives the second inequality.

The sandwiched unmarked term is $K^{N/p}$ and the insertion remains skew. The positive-plus-skew inequality of OddDetector bounds the sandwiched replacement by $Z_N^{1/p}e^{5s^2M_i^2/2}$ in Schatten $p$. Remaining gaps have lengths $r_i=\text{spacing}_i-N/p>0$ and Schatten $N/r_i$ norms $Z_N^{r_i/N}$. The reciprocal exponents sum to one. Trace Hölder and the original partition denominator prove the exponential bound.

## Second moment for different marks

Use unscaled insertions $Q_i$ in a common real eigenbasis. At directed distance $d$ the cross term is
$Z_N^{-1}\operatorname{Tr}(Q_iK^{d-\ell}Q_jK^{N-d-\ell})$.
Group unordered eigenvector pairs of eigenvalues $\lambda\ge\nu>0$, ratio $r=\nu/\lambda$ and real entries $q_i$ of $Q_i$ in the same orientation. Zero modes contribute nothing since $L>\ell$, and diagonals vanish. Skewness makes the contribution
$$
 -Z_N^{-1}\lambda^{N-2\ell} r^{L-\ell}q_i q_j
 [e^{-x(d/L-1)}+e^{-x((N-d)/L-1)}],\qquad x=-L\log r .
$$
For $0\le x\le1$ the bracket extended to $d=0$ is positive semidefinite. It is constant at $x=0$ and otherwise a positive multiple of the periodization of $e^{-x|d|/L}$ with positive Fourier transform. Its diagonal is at most $2e$. For $x>1$ the off-diagonal absolute row sum is at most $2/(1-e^{-1})$ by cyclic spacing. Thus the negative off-diagonal quadratic form costs at most $6\sum_i q_i^2$.

For each $i$, summing $Z_N^{-1}\lambda^{N-2\ell}r^{L-\ell}q_i^2$ over eigenvector pairs costs at most $\mathbb E Y_i^2$. Indeed the negative covariance with an identical copy translated by $L$ includes this term plus the nonnegative reverse term. Apply Cauchy to that pair. This also justifies absolute convergence of cross sums. Adding the diagonal gives factor seven. Identical translated marks with nonnegative weights admit factor one directly by reflection.

## Two axes and a bounded detector

Take a rectangular grid satisfying the rules separately in axes 1 and 2. Let $W_{ij}$ be real gauge-invariant raw tests bounded by one, supported in the two open slabs and odd about both slab centers. Write
$$
 S=\sum_{ij}a_{ij}W_{ij}=\sum_i r_i X_i,\qquad
 \sum a_{ij}^2=1,\quad r_i^2=\sum_j a_{ij}^2,\qquad X_i=\sum_j a_{ij}W_{ij}/r_i ,
$$
omitting zero rows. The second moment estimate twice gives $\|S\|_2\le7$. For equal translates and equal positive weights it gives $\|S\|_2\le1$ by applying the identical-copy sign first to each row, then to the identical translated rows. This improvement need not hold for general arrays.

The exponential estimate in direction 2 gives $\Pr(|X_i|>u)\le2e^{-u^2/10}$. Set $Y_i(u)=r_i\operatorname{sgn}(X_i)1_{|X_i|>u}$, still odd and supported in slab $i$ of direction 1. Then $Z(u)=\sum_i Y_i(u)$ has
$$
 \|Z(u)\|_2\le\sqrt{14}e^{-u^2/20},\qquad
 \|Z(u)\|_{2k}\le(2\,10^k k!)^{1/(2k)}
$$
for integers $k\ge2$ by the second moment and integrated Gaussian tail in direction 1. Interpolate with weight $1/(k-1)$ on the first estimate to obtain the $k$ norm. Integrate over $u\ge0$ by Minkowski since $S=\int_0^\infty Z(u)\,du$. This gives $\|S\|_k\le Ck$ with universal $C$. Write $C_4$ for the resulting fourth norm bound.

For $v=\Delta/\sqrt F$ of [OddAperture](OddAperture.md), let $b_{ij}=\langle W_{ij},v\rangle$. Choosing $a=b/\|b\|_2$ when nonzero shows $\|b\|_2\le7$. If $\|b\|_2\ge\eta>0$, clip $S$ symmetrically at $D=2 C_4^2/\eta$. The error has second norm at most $C_4^2/D$, and $\|v\|_2\le1$. Division by $D$ produces a test bounded by one with response at least $\eta/(2D)$. Only the union of the patches is read. Coefficients use the law, never exterior sample values.

## Amplifying a single response

Assume the same spectral interfaces as OddAperture. Suppose at arbitrarily late readings a bounded-by-one raw test $W$ of the original near pair in a centered fixed physical box has $\langle W,v\rangle\ge c/\sqrt T$ uniformly for sufficiently late periods and then fine meshes. Project it to the two odd symmetries preserving the response and bounds. For any spatial displacement $z$ fixed at the given reading the resolvent argument there with $\alpha_i=T$ and fixed physical steps $L_i$ gives
$$
 \limsup_P\limsup_a|\langle W,(U_z-I)v\rangle|^2
 \le\frac{|z|^2}{1+4T}\mathbb E_t\!\left[|p|^2\prod_{i=1}^2(1+TL_i^2p_i^2)\right]
 \le C^2 |z|^2/T^2.
$$
Only the test needs to be odd in this estimate. All spatial multipliers commute with $I-P_C$ and the sixth moment follows from [PhysicalCells](PhysicalCells.md). This bound is uniform over the test and uses finitely many translated Gram entries at fixed reading.

Place identical translates on the grid inside a centered square of side $\epsilon\sqrt T$ using rounded even lattice steps with fixed physical slack over the chosen slab widths. For sufficiently small fixed $\epsilon>0$ each translate has response at least $c/(2\sqrt T)$ eventually. At fixed reading the grid is finite. With $n\asymp T$ grid points their sum $V$ divided by $\sqrt n$ has second norm at most one and response at least some fixed $\eta>0$. The same clipping argument therefore gives a bounded detector in the enlarged region. The region is fixed before either inner limit. The lower hypothesis is unproved.

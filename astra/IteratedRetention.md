# Repeated projection on both arms of the actual signed reading

Use the notation and hypotheses of [SourceRetention](SourceRetention.md). This extends a single projection to powers of **one and the same** compressed positive transfer on both arms. The interaction inside the compressed operator is the full integrated one. There is no assumption about a Wilson parametrization after projection.

## A dimension-free accumulation bound

Let $U=K_\tau$, $\Pi=VV^*$, $Q=\Pi U\Pi$, and $\rho=\mathrm{Tr}((I-\Pi)K_P)/Z_P$. Take any integer $n\ge1$ with $w=n\tau\le P/2$ and $p=P/w$. Then
$$\frac{\|Q^n-K_w\|_p}{Z_P^{1/p}}\le 2\min(1,p n\rho)^{1/p}.$$
Indeed $\|Q^n\|_p\le Z_P^{1/p}$ by compression Jensen. For an eigenvector $i$ of the original transfer of eigenvalue $u_i$ for $U$, set $r_i=1-\langle i,\Pi i\rangle$. Positivity gives $\langle i,Qi\rangle\ge u_i(1-r_i)^2$. Scalar Jensen gives $\langle i,Q^n i\rangle\ge u_i^n(1-2nr_i)$. Thus
$$\mathrm{Tr}(K_{P-w}Q^n)\ge(1-2n\rho)Z_P.$$
Hölder against $K_{P-w}$ gives the midpoint $(K_w+Q^n)/2$ normalized $p$-norm at least $(1-n\rho)_+$. For Schatten $p\ge2$ use
$$\|(A+B)/2\|_p^p+\|(A-B)/2\|_p^p\le(\|A\|_p^p+\|B\|_p^p)/2.$$

For a proof, the trace of power $p/2$ on positive operators is convex and superadditive. The latter follows by writing $X+Y$ as the product of the row of square roots with its adjoint, reversing the products, then pinching the block matrix to its diagonal $X,Y$ by averaging two unitary conjugates. Apply superadditivity to the two midpoint squares and convexity to their sum $(A^*A+B^*B)/2$. The displayed accumulation bound follows from $1-(1-n\rho)_+^p\le p n\rho$. All identities hold also for compact transfers by finite-rank approximation.

If $m=P/\tau$ is integral, the partition function satisfies the sharper bound
$$0\le1-\mathrm{Tr}(Q^m)/Z_P\le m\rho.$$
For the lower estimate on the trace use the equal nonzero spectra of $Q$ and $U^{1/2}\Pi U^{1/2}$. Jensen on the latter in the transfer basis gives the factor $(1-r_i)^m\ge1-mr_i$. This argument alone does not compare signed readings.

## A common physical time step

Choose a fixed filter shift $b$ and unpadded width $d=b+2$ as in SourceRetention. Choose $r=2$, $t=P/2-2d-r$. Fix both for all readings at the same large period. For $s=u+2-b,\ \ell=P-u-6-b$ put
$$w=s-r=u-b,\qquad v=\ell-t=P/2-w,\qquad B=K_{r/2}D K_{t/2}.$$
We use $0<w<P/2$, in particular every fixed aligned $u\ge2b$ eventually. Then
$$Z_P F_{\rm reg}(u)=\mathrm{Tr}(K_w B K_v B^*).$$
The identity uses the same sign and width accounting as SourceRetention. As there, $\|B\|_4^4/Z_P$ stays bounded by a fixed-offset separated four-point function after arm convexity, with $D$ carrying the registered source factors.

Take $\tau=1$ in physical units, or any aligned subdivision of that unit with integer reciprocal. Write $i=w/\tau$, $j=v/\tau$. With $T_c=V^*K_\tau V$ and $B_c=V^*B V$ the projected reading is exactly
$$Z_P F_c(u)=\mathrm{Tr}(Q^i B Q^j B^*)=\mathrm{Tr}(T_c^i B_c T_c^j B_c^*).$$
No additional source fit is involved. Hölder with reciprocal exponents $w/P,1/4,v/P,1/4$ after telescoping the two differences gives
$$|F_{\rm reg}(u)-F_c(u)|\le 2\frac{\|B\|_4^2}{\sqrt{Z_P}}\left[\alpha^{w/P}+\alpha^{v/P}\right],\qquad
\alpha=\min(1,P\rho/\tau).$$
Thus at each sufficiently large fixed extracted period we may even use an increasing number of projections with $\rho/\tau\to0$. The fixed physical step one needs only $\rho\to0$. If desired one may normalize by $\mathrm{Tr}(T_c^{P/\tau})$ using the partition bound. The same compressed transfer and $B_c$ work at $u+b$ with the powers shifted in opposite directions by $b/\tau$. Both readings have the original ordered limits under the same hypotheses.

This iteration uses actual physical time transfers with repeated spatial deletion. The long fixed padding $t$ in $B$ is still evaluated with the original transfer. The proof does not justify pushing a projection through that padding or through the signed slab. $B_c$ need not be skew even though $D$ is. The trace above is nonnegative by its squared-entry expansion. It has no assumed strictly contracting ratio. Because $w/P$ can become small, take the mesh limit at each fixed period first.

## Remaining obstruction

The compressed transfer lives on all the surviving spatial links, still an unbounded number at fixed physical volume. Neither its low spectrum nor the relative weight of pairs with nearly equal energies in $B_c$ is controlled by the projection error. To see the danger of changing the order of limits, let $K_t$ have two eigenvalues $1,e^{-Et}$ with uniform and alternating eigenvectors, take the uniform decoder and let $M$ be diagonal with entries $1,-1$ in the site basis. Then $X=K_1 M K_1$ is Hermitian of width two, $D=[K_b,X]$, and $R$ projects off the uniform vector. One obtains
$$\rho=\frac{e^{-PE}}{1+e^{-PE}},\qquad
\frac{\|R K_{s/2}D K_{\ell/2}\|_2}{\sqrt{Z_P}}=
\frac{(1-e^{-bE})e^{-(s/2+1)E}}{\sqrt{1+e^{-PE}}}.$$
For fixed $E>0$ and $s$, the first tends to zero as $P$ grows and the second stays positive. This is an abstract transfer example. It tests the use of unmarked thermal loss at long periods, not the Wilson law. No mass-gap conclusion is drawn.

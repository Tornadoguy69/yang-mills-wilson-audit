# Independent adversarial review of the normalized two-cut inequality

26 December 2026. This review covers the separate note `resume-dec22/normalized-seed.md` (SHA-256 197d734f22fb6268e57b1cb290828d952e0527a4c98b36c4609a4e04820e312f). It is independent of Gemini Batch 48. **Pass.** The factor two holds for every positive integer split, including odd periods. It is optimal over the general positive-transfer class, even near zero impurity. No corresponding optimality for Wilson theory is claimed.

## Proof from first principles

Fix transverse geometry, coupling and normalization. Use natural logarithms. The slice transfer $T$ on product Haar includes the spatial half weights and the Haar average over temporal gauges. The averaging is the orthogonal projector onto gauge invariants. It commutes with the spatial weight and the temporal convolution. Its kernel on the full link space includes zero eigenvalues off the physical subspace. It projects out no electric sector. For Wilson, positivity of the quadratic form also follows from the nonnegative tensor power expansion of $\exp(\beta x\cdot y)$ for quaternions on each link and sandwiching by the spatial multiplier and projector. This continuous kernel on a compact space is trace class, e.g. the feature expansion has finite integrated diagonal. Its entries are strictly positive. Distinguish these two positivities.

Put $Z_j=\operatorname{Tr}T^j$, $r+s=n$, $r,s\ge1$. Doubling changes only the time length. The two complementary arcs factor at fixed complete endpoint slices, so their probability density is $\rho(x,y)=T^r(x,y)T^s(y,x)/Z_n$. Its two marginals both have density $\mu(x)=T^n(x,x)/Z_n$ and the total integral is one. All expressions below are unchanged by multiplying $T$ by a positive scalar.

Take any probability $\sigma$ with density $f^2$ and $f\ge0$. The affinity $c$ between $\rho$ and $\sigma\otimes\sigma$ is the overlap of their square roots. Apply integral Cauchy to $\sqrt{f(x)T^r(x,y)f(y)}$ and $\sqrt{f(x)T^s(x,y)f(y)}$. For top eigenvalue $\lambda_0$ this gives
$$Z_n c^2\le \langle f,T^r f\rangle\langle f,T^s f\rangle\le\lambda_0^n.$$
The same proof works for a singular component by using only the absolutely continuous part, of mass at most one. Equality in both comparisons holds for equal arms and normalized positive Perron $f$. No equality assertion is needed for unequal arms.

Writing $p_i=\lambda_i^n/Z_n$, one has $p_0^2\le e^{-z}=\sum_i p_i^2\le p_0$, $z=2\log Z_n-\log Z_{2n}$. In particular $e^{-z}\ge c^4$. Under $\rho$, the expectation of $\sqrt{d(\sigma\otimes\sigma)_{\rm ac}/d\rho}$ is $c$. Jensen therefore gives $-2\log c\le D(\rho\Vert\sigma\otimes\sigma)$, with the **actual joint law first**. If the divergence is infinite the upper bound is automatic. Setting $\sigma=\mu$ proves
$$\boxed{z\le -4\log c\le 2I(X;Y).}$$
Only a rank-one transfer can attain equality in the final bound for $n\ge2$, since otherwise $\sum p_i^2>p_0^2$. Conversely a nonnegative rank-one transfer gives $z=I=0$. For the .022 seed, $I\le .011$ nats on the required short tori suffices. Its uniform validity is open.

## Attempts to break the information bookkeeping

Let $U$ depend only on $X$ and $V$ only on $Y$, with independent channel randomness. Write $P$ for the full joint law and $Q=P_{UV}P_{X|U}P_{Y|V}$. Relative to $P_{XU}\otimes P_{YV}$, $P$ has density $dP_{XY}/d(P_X P_Y)$ and $Q$ has density $dP_{UV}/d(P_U P_V)$. Taking the log ratio under $P$ gives
$$D(P\Vert Q)=I(X;Y)-I(U;V)=I(X;Y|U)+I(U;Y|V).$$
Thus projection to $X,Y$ and $2(1-c)\le-2\log c$ justify the stated posterior recovery bound. Given full intermediate separating slices $B,D$ in the two interiors, conditional data processing bounds the two terms by $I(X;B,D|U)$ and $I(Y;B,D|V)$ respectively. This last variant needs interior cuts on both arcs. The basic theorem has no such restriction. Independent gauge rotations leave the gauge-invariant joint law unchanged. Shared random seeds could create mutual information even from independent inputs, so the factorization matters. Even good coarse $I(U;V)$ alone cannot imply the seed, as a constant encoder always has zero information. The reference Hellinger term uses $\sqrt{p_0}\ge e^{-z_0/2}$ for equal arms, not an equality with the purity. The separate heat bound uses six nondegenerate faces per link, eigenvalue $-3$ on a unit quaternion coordinate, two cuts and the $1/4$ score-to-square-root factor, giving $2t\cdot36\beta k/4=18t\beta k$ as stated.

## Sharpness against abstract transfers

Here is a strictly positive definite, entrywise positive family giving $z/I\to2$. The short period is two. The construction does not model the four-dimensional gauge action or establish sharpness along a continuum trajectory.

Let $p$ run through primes $3\bmod4$, $N=p^4$, and use the additive group of four coordinates modulo $p$. Such primes are unbounded by the usual argument taking four times a putative finite product minus one. Join distinct vertices when their difference has $Q(x)=x_1x_2+x_3^2+x_4^2=0$. Write $A$ for adjacency, $J$ for all ones and put
$$T=J+(1-1/p)(p\,\mathrm{Id}-A).$$
The entries are $p$ on the diagonal, $1/p$ on edges and one elsewhere. The degree is $k=p^3-p^2+p-1$. The two nonconstant adjacency eigenvalues are $p-1$ and $-p^2+p-1$.

To check these claims use $\omega=\exp(2\pi i/p)$ and expand the zero indicator by $p^{-1}\sum_t\omega^{tQ(x)}$. At frequency $u$, for $t\ne0$ the sum over $x$ of $\omega^{tQ(x)+u\cdot x}$ is
$$-p^2\omega^{-(u_1u_2+(u_3^2+u_4^2)/4)/t}.$$
Indeed the first pair gives $p$ times its phase by summing over $x_1$. Completing squares gives the other two phases and the square of $\sum_x\omega^{t x^2}$. This sum has modulus squared $p$ by the invertible substitution $(x-y,x+y)$ and conjugate equal to its negative since $-1$ is a nonsquare (an element of order four would contradict $p=3\bmod4$). Summing $t\ne0$, adding the $t=0$ contribution at zero frequency and removing the loop gives the displayed spectrum. Hence $T$ has positive nonconstant eigenvalues, and the constant row sum $M=N+(1-1/p)(p-k)$ is its Perron value.

Put $R=N-1-k+p^2+k/p^2$. The probability of a pair is $T_{xy}^2/(NR)$ with uniform marginals. Thus
$$I=\log(N/R)+(p^2-k/p^2)\log(p^2)/R=1/p+O(\log p/p^2).$$
The top probability is $M^2/(NR)=1-1/p+O(p^{-2})$. The remaining squared probabilities sum to at most $(1-p_0)^2$, so $z=2/p+O(p^{-2})$. This disproves every smaller universal coefficient. The accompanying rational interval checker tests odd and even periods, posterior recovery and this example. No numerical quadrature or assertion of a Wilson mass bound is used.

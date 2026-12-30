# Relative center signs and the actual spatial response

Use [SpatialInnovation](SpatialInnovation.md), with $K=K_H$, $H=N/2$, $Z=Z_N$, $h=M/K$, $g=P_A\Delta=(M-B)/K$ and $\lambda=\|\Delta\|^2/F$. Products of kernel values below are pointwise. Use paired **complete** near slices here.

The elementary spatial center transformation multiplies links crossing a chosen spatial seam by $-1$ on every time slice. This preserves each plaquette, Haar measure and the registered local mark (flat sign fields are pure gauges within the contractible stencil). Hence $K,M,h,g$ are invariant under simultaneous twists and under separate vertex gauges on the slices. The possible remaining ambiguity for all the contractible [six-step traces](SixSteps.md) is the relative group $G=(\mathbb Z_2)^3$. It acts by twisting just the second cut.

Let $P_0$ be the uniform average over $G$ in product Haar space. Let $P_{\rm tr}$ denote conditional expectation in the actual cut law given the two arrays of exact traces. For these invariant functions the reconstruction argument and change of variables under the finite group give
$$
 P_{\rm tr}h=\frac{P_0(MK)}{P_0(K^2)},\qquad
 P_{\rm tr}g=\frac{P_0((M-B)K)}{P_0(K^2)} .
$$
The conditional weights are proportional to $K^2$, not uniform on relative signs.

## Ordinary and marked costs

Define
$$
 \rho=\frac{\|(1-P_0)K\|_{\rm HS}^2}{Z},\qquad
 s=\frac{\|(1-P_0)M\|_{\rm HS}^2}{ZF}.
$$
They are generally different. On each orbit give the eight entries the uniform Euclidean inner product. In flat coordinates the projection of $M$ onto the line of $K$ corresponds exactly to $K P_{\rm tr}h$. Write $u$ for the constant unit vector and $\alpha$ for its angle with $K$. Then $\cos\alpha\ge1/\sqrt8$ by entrywise positivity, and $\mathbb E_{\rm cut}\sin^2\alpha=\rho$. Decomposing $M$ along $u$ and its orthogonal complement gives
$$
 \frac{\|P_{\rm tr}h\|_2}{\sqrt F}\ge
 \left[\sqrt{(1-s)/8}-\sqrt{7s/8}\right]_+,\qquad
 \frac{\|h-P_{\rm tr}h\|_1}{\sqrt F}\le
 \sqrt{s}+\sqrt{(1-s)\rho}.
$$
Indeed the absolute projection of the nonconstant part on the line is bounded by its orbit norm times $\sin\alpha$. For the second inequality the orbit norm of the residual is bounded by the nonconstant norm plus $|P_0 M|\sin\alpha$. Multiply by the orbit norm of $K$, integrate with Haar, divide by $Z$ and use Cauchy. For bounded tests alone, using $\operatorname{sgn}(P_0M)$ shows
$$
 \|h\|_1-\|P_{\rm tr}h\|_1\le2\sqrt{sF}.
$$
Where the sign test loses, $|M|$ is at most $|M-P_0 M|$. Apply Cauchy with $K$.

For the innovation one may apply the orbit bounds directly to $M-B$, with its own squared norm and sector fraction. Alternatively set $r=\|h-P_{\rm tr}h\|_2^2/F$. Then
$$
 \frac{\|P_{\rm tr}g\|_2}{\sqrt F}\ge
 [\lambda\sqrt{1-r}-\sqrt{\lambda(1-\lambda)r}]_+,
 \qquad
 \frac{\|P_{\rm tr}g\|_1}{\sqrt F}\ge
 [\|h\|_1/\sqrt F-2\sqrt s-\sqrt{1-\lambda}]_+.
$$
For the first, $g-\lambda h$ is orthogonal to $h$ with squared norm at most $\lambda(1-\lambda)F$. Test against the direction of $P_{\rm tr}h$, whose component perpendicular to $h$ has norm $\sqrt r$ (the zero projection case is trivial). For the second use the same sign test and $\|k\|_2^2=(1-\lambda)F$. These are bounds on full arrays, with no localization inside the slices.

## What ordinary electric suppression would buy

In slot units write $M=T^i D T^j$ with the signed finite insertion $D$ including the actual filter. At fixed reading and sufficiently large period $j>N/4$. Let $\Pi$ project onto nontrivial electric sectors of one slice. The transfer commutes with the seam transformations, and $(1-P_0)M=M\Pi$. Put $A_*=T^i D T^{j-N/4}$. Schatten Hölder gives
$$
 s\le\sqrt\rho\ \frac{\|A_*\|_4^2}{\sqrt Z F},
 \qquad \|T^{N/4}\Pi\|_4^4=\operatorname{Tr}(T^N\Pi)=Z\rho .
$$
The ratio $\|A_*\|_4^4/Z$ expands as four signed marks with adjoints and the original total period. Its intervening free lengths alternate between $2i$ and $2(j-N/4)$. A uniform bound requires the corresponding **moving** four-mark estimate, including marks whose separations depend on the period. Fixed-chart convergence alone should not be used for that assertion. The estimate proves no smallness of $\rho$, no second-norm tightness of a rare marked contribution from a first-norm estimate, and no capture inside a fixed physical region.

There is a direct way to supply that upper four-mark bound from fixed charts when the separated four-mark dictionary applies. Write $J=D^*T^{2i}D$ and $l=2(j-N/4)$. For any allowed fixed physical free length $a_0$ in slots with $0<a_0<l$,
$$
 \|A_*\|_4^4=\operatorname{Tr}(J T^l J T^l)
 \le \operatorname{Tr}(J T^{a_0} J T^{2l-a_0}).
$$
In a real spectral basis the weights are $|J_{ij}|^2$ and the two unequal-gap monomials average to at least the equal-gap monomial by arithmetic-geometric mean, including zero modes. Choose $a_0$ with strict positive physical clearance. The right hand side now has one long free gap and three fixed free gaps $2i,a_0,2i$. Its expansion divided by $Z$ is bounded at each fixed eligible reading in the ordered limits under the fixed-chart separated four-mark assumptions. No inequality comparing different periods is used. There is no asserted uniform late-reading constant from this argument.

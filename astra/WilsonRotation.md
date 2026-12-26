# Wilson cut compression by collective rotations

Use the exact probability cut construction in CutComparison.md. This estimate for the interacting Wilson measure includes all temporal gauge integrations and periodic sectors. It compares the fine interaction with an explicitly randomized one even if the latter has no Wilson parametrization.

Let $K=\sqrt p$ pointwise, $g=K^*K$, $A=\int g^2$ and use the probability law
$$dW=A^{-1} K(x,y) K(x,z) g(y,z)\,dx\,dy\,dz.$$
For even $n$ this is a marginal of the original doubled torus. For a simultaneous translation $U_t x=(\exp(tu_e)x_e)_e$ of any set of spatial links on one endpoint, with imaginary quaternion coordinates, put $C=9\beta\sum_e|u_e|^2$. Write $U=U_1$ and
$$\Delta=\log\frac{K(Ux,y)K(x,z)}{K(x,y)K(Ux,z)}.$$
Then
$$\boxed{\mathbb E_W e^{\pm\Delta}\le e^C.}$$
There is no restriction on support size or rotation angle. The same proof works for a shear of Haar coordinates where each $u_e$ depends measurably on unrotated links only, using a uniform upper bound on the sum of squares. This permits gauge-covariant choices such as the imaginary part of a frozen loop based at the link origin. For deterministic frames the auxiliary observable need not be invariant.

**Proof.** For a plaquette the absolute second derivative of the normalized trace is at most the square of the sum of participating speeds, by the product rule and quaternion norm. A cut spatial plaquette in the half kernel has weight $1/2$. There are four such plaquettes per spatial link, each involving at most four moving links. Their total lower log curvature cost is $8\beta\sum|u_e|^2$. There is one adjacent temporal plaquette per spatial link in that half, with only that one edge moving. This costs $\beta\sum|u_e|^2$. For the odd lift use the spatial end and $k\ge1$. Work with nondegenerate spatial squares. The endpoint gauge integration acts by fixed rotations inside the integral, which preserve speeds. Integrating positive weights preserves the lower log curvature by the nonnegative score variance. Thus
$$K(Ux,z)K(U^{-1}x,z)\ge e^{-C}K(x,z)^2.$$
After multiplying the density by $e^\Delta$, replace $K(x,z)^2/K(Ux,z)$ by its upper bound. The remaining integral is
$$ A^{-1}\int \langle K(Ux,\cdot),g K(U^{-1}x,\cdot)\rangle\,dx
=1-\frac1{2A}\int\|g^{1/2}(K(Ux,\cdot)-K(U^{-1}x,\cdot))\|^2dx\le1.$$
Indeed $g$ is positive semidefinite and each diagonal integral is $A$ by Haar preservation. Interchange $y,z$ for the other sign. Applied at speed $su$ and expanded at zero this gives $\mathbb E_W|(D_u\log K)(x,y)-(D_u\log K)(x,z)|^2\le2C$.

## Deletion of random rotation bits

Independently of the other cut, output $x$ or $U^{-1}x$ with equal probability, hiding the coin. Then $K'=\sqrt{(K^2+(K\circ U)^2)/2}$ pointwise. The exact change satisfies
$$1\le A'/A\le(1+e^C)/2.$$
For fixed $x,y,z$ put $a=K(x,y), b=K(x,z), c=K(Ux,y), d=K(Ux,z)$ and $h=(ab+cd)/2$. The squared ratio of $K'(x,y)K'(x,z)$ to $h$ equals
$$1+\frac{(ad-bc)^2}{(ab+cd)^2}\le 1+(\cosh\Delta-1)/2.$$
Now $\int h\,dx=g(y,z)$. Square the integral for $g'$ by weighted Cauchy with weight $h$, then integrate over $y,z$. This bounds $A'/A$ by the mean of $(1+\cosh\Delta)/2$ under the average of $W$ and the law with the two $K(x,\cdot)$ factors replaced by $K(Ux,\cdot)$. The second case follows by changing variables and inverting the translation. The lower bound follows by marginalization.

For successive fixed translations on physical endpoints, each preceding random word conjugates the next speeds by fixed unit quaternions preserving the bound. Taking the square root of a mixture of squared kernels preserves lower log curvature by log-sum-exp convexity. Thus loss in $z$ is at most $\sum_j\log[(1+e^{C_j})/2]$, with no count of links beyond the squared speeds. This iteration is not asserted for general adaptive compositions. To restore gauge covariance one can randomize frames under endpoint gauges and retain them as endpoint data, applying the same Gram argument on the extended space with frame fixed under each translation. Forgetting the frames is an additional channel.

**Failure at physical scale.** This proof buys bounded loss for total quadratic rotation budget of order $1/\beta$. Randomizing even one entire frame by many small independent steps with total squared speed of order one already exceeds that budget at large coupling. There is no decay with the bridge length. To reach the seed one still needs control of the actual mixed increments under a physical-scale compression and comparison of the remaining interaction to a certified reference. This bound alone supplies neither.

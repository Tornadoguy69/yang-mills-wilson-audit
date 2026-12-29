# A finite spatial exchange with the actual far term removed

Use the geometry of [SpatialInnovation](SpatialInnovation.md). Take a near spatial edge with value $U$ and call the remaining near data $a_0$. The source $f$ is the literal later-minus-earlier mark in the positive time arm, separated from the cuts. Write $K_U=K_H(a_0,U)>0$ for the shared unmarked half kernel, $h_U=P_A f$, $k=P_C f$ and $g=P_A(h-k)$. All expectations are in the original law.

The following detector uses **path data** on the physical source support and one spatial edge star. It is generally not measurable on the near cuts. The two regions can be far apart. The statements for this detector must be distinguished from a lower bound on the near-only local class.

For a change $U\mapsto V$ define $r_\pm(U,V)=w_\pm(V)/w_\pm(U)$ using just the incident Wilson factors in each arm. The exponents contain four spatial faces with half weight and one temporal face with full weight in each arm. For a nonnegative symmetric weight $m(U,V)$ that can also depend on $a_0$, set
$$
 W_m=f\int m(U,V)(r_-(U,V)-r_+(U,V))\,dV.
$$
Integrals on a link use probability Haar. Take gauge-invariant weights under simultaneous endpoint rotations of the two link values and corresponding transformations on $a_0$. Then $W_m$ is gauge invariant by change of variable. All integrands below are bounded at fixed mesh.

Given every other link, the conditional density of $U$ is proportional to $w_+(U)w_-(U)$. Multiplying out makes the joint integrand antisymmetric under exchange of $U,V$, since $f$ ignores this link. Thus $W_m$ is orthogonal to the entire off-edge field, in particular $k$. Given $A$, independence of the two arms and a direct change of the incident factors give
$$
 \mathbb E[W_m\mid A]=\int m(U,V)\frac{K_V}{K_U}(h_U-h_V)\,dV .
$$
In fact the minus ratio leaves the insertion in the unchanged positive arm, while the plus ratio changes its boundary to $V$. Therefore
$$
 \boxed{\mathbb E[\Delta W_m]=
 \frac1{2 Z_N}\int da_0\,dU\,dV\, m(U,V)K_UK_V(h_U-h_V)^2.}
$$
No score differentiation or independence between neighboring stars was used.

## Normalization and locality

Write $Z_{a_0}=\int K_U^2\,dU$, $G=\|(I-P_{A\setminus e})h\|^2$. Taking $m=K_U K_V/Z_{a_0}$ gives $P_AW_m=h-P_{A\setminus e}h$ and pairing exactly $G$. This choice uses all near data.

For a local weight let $\beta\sigma(U)$ be the sum of the four spatial half exponents, omitting constants. Take
$$m=\exp[-\beta(|U-V|+|\sigma(V)-\sigma(U)|)].$$
The temporal half-trace is a linear functional of the quaternion of norm at most one. Hence $0\le m r_\pm\le1$, $|W_m|\le |f|$, and integrating the bounds on one arm gives
$$|\log(K_V/K_U)-\beta(\sigma(V)-\sigma(U))|\le\beta |U-V|.$$
In particular $mK_UK_V\ge e^{-4\beta}\min(K_U^2,K_V^2)$ since $\beta|\sigma(V)-\sigma(U)|\le|\log(K_V/K_U)|+\beta|U-V|$.

For fixed $a_0$, $K_U^2$ is a positive mixture of exponentials of linear quaternion functionals of norm at most $6\beta$. Integrate each component on the chord cap of radius $(1+\beta)^{-1/2}$ about its maximum. The loss in exponent is at most three, and cap Haar mass is bounded below by $c(1+\beta)^{-3/2}$ by the three-sphere volume element. Hence $\sup K_U^2\le C(1+\beta)^{3/2} Z_{a_0}$. Substituting the product lower bound for the minimum gives
$$
 \mathbb E[\Delta W_m]\ge c e^{-4\beta}(1+\beta)^{-3/2}G.
$$
By [SpatialLastLink](SpatialLastLink.md) applied to $h$ itself, some transverse edge yields a response of at least $\exp[-o(N^3)]$ after dividing the test by $\|f\|_\infty$ and the pairing by $\sqrt F$. This keeps the signed source exactly. The detector is in the independently specified family indexed by single near edges.

## Near projection and the opposite sign

Projecting the detector onto $A$ changes the pairing to $\langle g,P_AW_m\rangle$. To repair it, use $f+k$ as the multiplier of the ratio difference in the **test**, leaving $\Delta$ unchanged. Since $k$ lives on the minus side, its term gives the opposite difference of $\kappa=P_A k$. Thus the positive sign in the multiplier produces
$$
 P_A W'_m=\int m(U,V)\frac{K_V}{K_U}(g_U-g_V)\,dV.
$$
Pairing this projected test with $\Delta$ gives the same square formula with $g$ in place of $h$. For the normalized kernel this is exactly the final-link residual of $g$ on $A$. The ratio and forecasts can depend on the whole exterior. The construction does not prove a lower bound after retaining only a bounded near region.

### A sign check

Take uniform independent signs $U,V$ on the near data and two further pairs $X,Y$ drawn independently given the near pair, with transition
$$T((u,v),(x,y))=\tfrac14(1+(ux+vy)/4+(uy+vx+uvxy)/8).$$
This positive-entry symmetric kernel has eigenvalues $1,3/8,1/8,1/8$ by the sign basis. Use $h=4U+bV$, $f(X)=(T^{-1}h)(X)$ and $C=Y$. Then $k=(Th)(Y)$ and $g=(I-T^2)h$ has $U$ coefficient $(59-b)/16$. The normalized uncorrected exchange projected onto both near bits is $4U$. Its pairing with the innovation is negative at $b=60$. At $b=59$ all $U$-only detectors are blind although the local near forecast is nonzero. This finite comparison is not Wilson. [Exact replay](check_spatial_exchange.py) also tests both sign conventions on positive finite arm weights.

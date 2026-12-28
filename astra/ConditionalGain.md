# Conditional right gains from an unmarked spatial separator

Use [SpatialPower](SpatialPower.md), with the same original cuts and half containing the entire previous and new observations $X,Y$. Let $Q=P_{X,Y}-P_X$ and $D$ be the two complete spatial separators. Define
$$
 \tau=\sup_{|W(X,Y)|\le1}\|P_D QW\|_2,\quad
 R^2=\sup_{y\in I}\lim_P\lim_a\mathbb E[f_y\Theta f_y]/F.
$$
Write $\bar\tau$ for the ordered upper limit. $R$ is finite by the same spatial two-endpoint argument. Then
$$
 \boxed{\limsup_P\limsup_a\|Qh\|^2/F
 \le M_s^{2(1-\omega)}
 [(R\bar\tau)^{1/3}(2K^{1/4})^{2/3}]^{2\omega}.}
$$
No entropy of a finite partition enters. The whole reveal must stay on the indicated side. This gives no estimate on a last wrap completing the ring.

At an opposite shift put $g_y=Q h_y/\sqrt F$. Dualizing with bounded $W$ and using spatial independence,
$$
 |\langle W,g_y\rangle|
 =|\langle P_D QW,P_D f_y\rangle|/\sqrt F
 \le\tau\sqrt{\mathbb E[f_y\Theta f_y]/F}.
$$
Also for either observation field $C=X$ or $(X,Y)$,
$$
 |P_C h_y|^2\le P_C h_y^2=P_C(f_y\theta f_y)=P_C P_D(f_y\theta f_y).
$$
Taking the $L^2$ norm on the right gives at most the square root of the four-mark reading. Hence the ordered upper limits of $\|g_y\|_1,\|g_y\|_4$ are bounded by $R\bar\tau,2K^{1/4}$ respectively. Interpolate to $L^2$ and use the slit argument with $v=Qh/\|Qh\|$ (zero when needed). Since $Qv=v$, the boundary cost is at most $\|g_y\|_2$. This proves the display. For arbitrary orthogonal projections into $L^2(C)$ the same proof by direct $L^2$ duality gives $M_s^{2(1-\omega)}(R\limsup\|P_DQ\|_{2\to2})^{2\omega}$ instead.

For conditional laws of $Y$ given $(D,X)$ and $X$ let $V$ be their total variation distance. Since $P_D QW=P_D(P_{D,X}W-P_XW)$, Jensen gives
$$\tau^2\le\min(1,4\mathbb E V^2)\le\min(1,2I(D;Y\mid X))$$
in nats. The last step follows by coarse graining to the positive difference set and the binary relative entropy second derivative at least four. The squared-gain power in conditional information is $\omega/3$. Forgetting a block whose conditional law is insensitive to the distant separator loses little normalized gain at that reading. This has no implication yet for the localization lower bound.

# Comparing exact cut interactions across unrelated meshes

December 26. This stability theorem addresses M149. The interaction is between two complete cuts after integrating the paths. It need not be Wilson. Its mixed error on the accepted trajectory remains open.

## Preserve the scalar by cutting the short torus

Use the same fine Wilson action and coupling as on the registered row on each auxiliary box. Take short side $n\ge2$ and three sides $2n$. Write $Z_n=\mathrm{Tr}(T^n)$ and $z=2\log Z_n-\log Z_{2n}$, doubling only the short side. Keep unit Haar, spatial half actions, temporal gauges and all electric sectors. For even $n$ the full opposite slices have probability density $p(x,y)=T^{n/2}(x,y)^2/Z_n$.

For a general two-cut density $p$ let $M_p$ have kernel the pointwise square root of $p$. Put
$$A(p)=\mathrm{Tr}[(M_p M_p^*)^2],\qquad \alpha(p)=\arccos(A(p)^{1/4}).$$
Here $A(p)=e^{-z}$ exactly. It is the affinity between two independent copies and the law with their right endpoints exchanged, by integrating four square roots around the rectangle. Independent stochastic channels on the cuts increase $A$ by Cauchy on observation fibers. Appending independent local decorations while retaining their inputs gives equality by projecting back. Shared randomness is excluded.

For $n=2k+1$ write $T=P M K M P$, with gauge projection $P$, spatial multiplier $M$ and product temporal convolution $K$. For one unit quaternion link the kernel $\exp(\beta x\cdot x')$ factors as $GG^*$ through standard Gaussian measure on four coordinates with $G(x,g)=\exp(-\beta/2+\sqrt\beta\, x\cdot g)$ by Gaussian integration. Multiply over links, splitting any scalar by square roots. Then $B=T^k P M G$ has nonnegative kernel and $BB^*=T^n$. Use density $B(x,g)^2/Z_n$ on the slice and auxiliary plane. It gives the same purity formula. Left and right quaternion multiplication act orthogonally on the Gaussian variables. Projection and equivariance retain endpoint gauge invariance.

## A bound modulo both one-cut actions

Let $r$ be a reference law with $A(r)\ge e^{-z_0}$. Pick any coupling $\pi_X$ of its left marginal with the actual left marginal and likewise $\pi_Y$ on the right. In the product base $\pi_X(dx,du)\pi_Y(dy,dv)$ use densities
$$P=\frac{dp}{d(p_X\otimes p_Y)}(x,y),\qquad R=\frac{dr}{d(r_U\otimes r_V)}(u,v).$$
They have identical one-end marginals. They retain $A(p),A(r)$ respectively, by independent decorations. Couplings may be gauge averaged separately at each endpoint. Let $m$ have density $(P+R)/2$. Set
$$ E^2=\inf_{f,g}\int [\log(P/R)-f(x,u)-g(y,v)]^2\,dm.$$
Use bounded one-end subtractions or their square-integrable closure. Assume positive densities and square-integrable logs as on compact Wilson cuts at fixed cutoff. For the Gaussian lift log growth is at most linear in the Gaussian radius plus a box constant. Then
$$
 \boxed{\alpha(p)\le\arccos(e^{-z_0/4})+\arcsin(\tanh(E/2)).}
$$
For $z_0<.022$ a sufficient tolerance is
$$ E\le 2\,\mathrm{atanh}\sin\big(\arccos e^{-.022/4}-\arccos e^{-z_0/4}\big). $$
No site count multiplies this tolerance. The residual itself may grow with the number of sites. Constants and both one-cut terms drop from the log residual. The coupling and expectation still depend on the true marginals. For Wilson the nonseparable terms needed are twice the logs of the half-bridge kernels with opposite signs.

**Proof.** Put $t=(P-R)/(P+R)$ and $c=\int\sqrt{1-t^2}\,dm$, the affinity. Since $t$ integrates to zero against every one-end function under $m$,
$$2\int t\,\mathrm{atanh}(t)\,dm\le E\sqrt{\int t^2dm}\le E\sqrt{1-c^2}.$$
The function $F(w)=s\,\mathrm{atanh}(s)$ with $s=\sqrt{1-w^2}$ is convex. Its second derivative is $[s/(1-s^2)-\mathrm{atanh}(s)]/s^3\ge0$ by integration. Jensen gives $2F(c)\le E\sqrt{1-c^2}$ and hence $c\ge\mathrm{sech}(E/2)$, including $c=1$.

Join the two square roots by the shortest great circle in the real unit Hilbert–Schmidt sphere. Its length is $\arccos c$. At unit speed write $A=\mathrm{Tr}[(MM^*)^2]$ and let $\lambda_i$ be squared singular values. The tangent is perpendicular to $M$, so
$$|A'|\le4\|MM^*M-AM\|_{\rm HS}=4\sqrt{\sum_i\lambda_i^3-A^2}\le4A^{3/4}\sqrt{1-\sqrt A}.$$
Thus $|(\arccos A^{1/4})'|\le1$. At rank one use continuity and integrate on open intervals off that level. The linear coefficient $1/2$ at zero is sharp. For a uniform binary product reference use $p_{ij}=(1+\epsilon ij)/4$, $i,j=\pm1$, identity coupling. Then $A=1-\epsilon^2/2$ and $E=|\epsilon|+O(\epsilon^2)$ by subtracting a constant for an upper bound and the inequality just proved for a lower bound.

## Charge only the dependence of discarded modes

Alternatively apply the bound to coarse data and include the following loss. Start from independent endpoint encodings. Append the hidden variables of one side at a time, retaining previous observations. At one step write $p(x,y)$ for the current density and $q(dX|x,y)$ for the new variables. Put
$$g(y,y')=\int\sqrt{p(x,y)p(x,y')}\,dx,\qquad
d(y,y')=\frac{\int\sqrt{p(x,y)p(x,y')}\,[1-\mathrm{Aff}(q_{xy},q_{xy'})]\,dx}{g(y,y')}.$$
Set $d=0$ on zero weights. Disintegration gives the new kernel $g(1-d)$ exactly. Hence
$$ A_{\rm new}/A_{\rm old}=\mathbb E_{g^2/A_{\rm old}}(1-d)^2\ge (1-\bar d)^2,\qquad \bar d=\mathbb E_{g^2/A_{\rm old}}d.$$
Transpose when revealing the right side. After both fine endpoints are restored all encoding randomness cancels. Add $\sum_j -2\log(1-\bar d_j)$ to the coarse upper bound on $z$ (convert the angle back only below $\pi/2$). Modes whose posterior depends only on their own endpoint cost exactly zero regardless of their local action.

There is no estimate here that makes the coarse angle and sum fit inside .022 on cofinal accepted rows. A channel forgetting everything gives $A_{\rm coarse}=1$ even for gapless models. A reference certificate must be on the appropriate purity or be converted to it. A $3^3$ bound on $h_2$ is not an aspect-two certificate on a $4^3$ slice.

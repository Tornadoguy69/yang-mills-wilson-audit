# Separation of deterministic collective Wilson rotations

Use the actual quartet of [Separation-KL](Separation-KL.md) on temporal period $4L$ with $X=X_0,Y=X_L,Z=X_{3L}$. Let $\beta,L$ and all spatial sides diverge. For deterministic imaginary quaternion velocities on positively oriented spatial links let
$$U_s X=(\exp(su_e)X_e)_e,\quad C=9\beta\sum_e |u_e|^2,\quad
\Delta_s=\log\frac{K_L(U_s X,Y)K_L(X,Z)}{K_L(X,Y)K_L(U_s X,Z)}.$$
We prove, uniformly over $C$ in a bounded set,
$$E_W|\dot\Delta_0|^2=o(1) C,\qquad E_W e^{\pm\Delta_1}=1+o(1).$$
No bound on the total thermal trace, number of excited modes or total information drop is assumed. The inputs are the local covariance calculation in [CutDensity](CutDensity.md), positivity, gauge symmetry and bounded total speed. No growth restriction relating $\beta$ and the side lengths is needed here.

## Upper bound on joint Fisher information

Fix one positive spatial edge at the origin on $X$, one unit color generator $b$, and differentiate by left translation at speed $b/\sqrt\beta$. Write $J$ for this derivative of the log joint density of $X$ and any observations of distant layers (for instance $Y,Z$), and $J_0$ for the log marginal score of $X$. Densities are in Haar coordinates. The observations stay outside each fixed temporal neighborhood eventually. Marginal differentiation gives $E[J\mid X]=J_0$.

Let $v$ be any compact real 4D edge field with restriction to the spatial cut the singleton unit edge. Extend the derivative to all links of its support by left translation at speed $v_e b_e/\sqrt\beta$, where $b_e$ transports $b$ from the origin to the initial vertex by a fixed local path avoiding that edge. Use the identity path at the target. Each component has zero Haar divergence since the speed is independent of the coordinate differentiated. The sum is divergence-free, even when speeds depend on other moving coordinates. For the full log-density derivative $S_v$, integration by parts against any test on the observed variables gives $E[S_v\mid X,\text{observations}]=J$. The derivative is infinitesimal only.

In common local frames $S_v=-\langle F_\beta,b\,dv\rangle+o_{L^2}(1)$ with $F_\beta$ the transported scaled plaquette logs. Indeed differentiating $\beta\operatorname{Re}U_p$ inserts one transported generator with the signed incidence of the oriented edge, times $\sqrt\beta$. Its real part is minus the inner product with the plaquette imaginary part. Cyclic rotation of a product and the paths to the root differ only by fixed loops, approaching identity in every moment norm. Replacing scaled imaginary parts by scaled principal logs costs $o_{L^2}(1)$ by #36. The covariance identity in CutDensity gives $E S_v^2\to\|dv\|^2$ since the test is an exact curl. Thus $\limsup E J^2\le\|dv\|^2$.

With the same spatial Fourier notation as CutDensity write $u$ for the constant spatial unit column in the chosen direction in this paragraph, $P_\perp=I-dd^*/s$, $m=\sqrt{s(s+4)}$. The extension there works in all directions and truncation keeps the prescribed cut exactly. Hence
$$\limsup E J^2\le H:=\int m |P_\perp u|^2.$$

## Matching lower bound from the cut alone

Write $D(k)u=d(k)\wedge u$ for the spatial curl. For a finite real spatial face test $a$ with Fourier value zero at frequency zero take $G_a$ the pairing with the scaled plaquette imaginary parts on $X$, transported to the origin within $X$ and paired with $b$. Under the same left derivative its expected derivative tends to $\langle a,Du\rangle$ by the product rule. Differentiating a transport contributes only a commutator of order $O_{L^2}(\beta^{-1/2})$, even if the path uses the target. Therefore
$$E J_0G_a\to-\langle a,Du\rangle,\qquad E G_a^2\to\int a^*DD^*a/m.$$
The second formula is the spatial face submatrix of the equal-time covariance. The possible constant background drops out because the test sums to zero.

Take the Fourier test $a_*=(m/s)Du$ off zero. It is bounded with real inverse Fourier coefficients and can be approximated in $L^2$ by real-space finite tests of sum zero. For example first truncate the real coefficients and distribute the negative of their sum uniformly over sufficiently many further sites. The symbol $DD^*/m$ is bounded. Since $D^*D=sP_\perp$, both $\langle a_*,Du\rangle$ and the limiting second moment are $H>0$. By Cauchy, taking row limits before improving the finite test,
$$\liminf E J_0^2\ge H,\qquad E|J-J_0|^2\longrightarrow0.$$
All statements concern one link at a time. The observers need not be near a time midpoint.

## Quartet and collective sum

Take $Y,Z$ as observations. The two factors incident to $X$ in their joint density with $X$ are $K_L(X,Y)$ and $K_L(X,Z)$. For a singleton velocity write $A_Y,A_Z$ for the two log derivatives. Thus $J=A_Y+A_Z$ while $\dot\Delta_0=A_Y-A_Z$. Given $X=x$, the joint density of $Y,Z$ is proportional to $K_L(x,y)K_{2L}(y,z)K_L(z,x)$. Center the same function of each argument at its common conditional mean. Its conditional cross moment is nonnegative by positivity of $K_{2L}$ as an operator. Consequently
$$E|\dot\Delta_0|^2\le E|J-J_0|^2=o(1).$$

The three color components of the derivative on each outgoing link transform by the adjoint action at its origin by gauge invariance of the projected kernels. Cross moments between distinct origins vanish by independent Haar averaging there. At one origin there are only nine direction-color components, so Cauchy and translation invariance give
$$E|\dot\Delta_0|^2\le9\beta\sum_e |u_e|^2\,\max_{i,b}E|\dot\Delta_0(i,b/\sqrt\beta)|^2.$$
This step requires deterministic velocities. A field chosen from the observed configuration can align the summands and defeat the cancellation.

## Finite rotations

For fixed velocities $g=\dot\Delta_0$ satisfies $\dot\Delta_t=g(U_tX,Y,Z)$. The log quartet density in $X$ has second derivative bounded below by $-2C$ along the flow, since each adjacent kernel has bound $-C$ by the [plaquette curvature estimate](WilsonRotation.md). If $R_t$ is the density ratio of the shifted law to the original, midpoint convexity after quadratic compensation gives $R_t^2\le e^{2Ct^2}R_{2t}$, so
$$E_W|\Delta_1|\le e^C\|g\|_2.$$

Let $M_y=K_L(U_1 X,y)/K_L(X,y)$. For $r\ge1$ or $r\le0$ the same curvature estimate gives
$$M_y^r\le e^{Cr(r-1)/2}\,K_L(U_r X,y)/K_L(X,y).$$
The ratio on the right has expectation at most one at $Y$ or $Z$ by kernel composition, diagonal Cauchy for $K_{4L}$ and Haar invariance. Thus for $q>1$, Cauchy gives $E_W e^{\pm q\Delta_1}\le e^{2Cq^2}$. This proves uniform integrability. Exchange symmetry and convergence in probability now give $1\le E_W e^{\pm\Delta_1}=1+o(1)$.

## Arbitrarily many possible rotations on one end

Randomize one endpoint independently by a probability distribution of fixed translations with $C\le C_0$ almost surely, hiding the choice. There is no bound on the number of choices, and they may depend on the row. With $K=K_L/\sqrt{Z_{2L}}$, write
$$K'(x,y)^2=E_U K(Ux,y)^2,\quad G(y,z)=\int K(x,y)K(x,z)\,dx.$$
This is an exact normalized law since Haar translations preserve mass. Put $a_U=K(Ux,y)/K(x,y)$ and $b_U=K(Ux,z)/K(x,z)$. Then $E_U a_U b_U$ integrates to $G$ against $K(x,y)K(x,z)\,dx$. Weighted Cauchy for the new Gram integral and the two-copy determinant identity give
$$0\le\frac{\mathcal A'}{\mathcal A}-1\le
\frac12 E_W\frac{E_{U,V}(a_U b_V-a_V b_U)^2}{E_U a_U b_U}$$
for independent copies $U,V$. Indeed the numerator inside the expectation divided by two is $(E a_U^2)(E b_U^2)-(E a_U b_U)^2$. Jensen bounds the reciprocal denominator by $E_T (a_T b_T)^{-1}$ for a third copy. All positive and negative moments needed here are uniformly bounded by the single-kernel estimate above. Also $a_U/b_U\to1$ in probability uniformly, by the mixed increment bound. Thus the right side tends to zero by uniform integrability. The purity log loss is $o(1)$ even when the fine purity tends to zero. This covers any word of independent rotations whose final translation has the stated deterministic budget on every realization. A conjugation-invariant choice at every vertex, jointly invariant under the product gauge action, gives a gauge-equivariant channel.

## Physical scaling still missing

A translation by an angle of order $a$ on order $a^{-3}$ links in a fixed physical region generally costs order $\beta/a$ in $C$. The argument has no rate to offset this growth. It also gives no cancellation for general field-aligned directions and no quantitative control of repeated changes to the underlying cut law. Small changes in purity under bounded rotations do not imply a small original impurity. The actual filtered Wilson shear, normalized physical readings and ordered limits require a further estimate.

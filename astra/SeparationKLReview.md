# Separation KL audit and a trace-free improvement for the quartet

Use the conventions and definitions of Separation-KL.md. Put $I_t=I(X;X_t)$ for $1\le t<P$ and $D_t=f(t-1)-f(t)$ for $2\le t\le P$. The proof of $D_t=D_P+I(J;X_t|X)$ passes, including $t=P$ where one conditions on just $X$. The conditional bridge factor is $T(X,j)K_{t-1}(j,X_t)/K_t(X,X_t)$, with the actual periodic law in the expectation. In the KL against the auxiliary Perron transition both wave function logs cancel by stationarity. The conditional Markov chain with its starting point held fixed gives monotonicity. The pair density immediately gives
$$ I_t=f(t)+f(P-t)-\ell_P.$$
In particular the original bound on $I(J;X_L|X)$ can use $[I_h-\ell_P]/(L-h)$ instead of $[\ell_h-\ell_P]/(L-h)$ since $f(P-h)\ge\ell_P$ and $f(L)\ge\ell_P$.

## The quartet actually needs less information

For $P=4L$, $1\le h<L$, define
$$ d_* = D_L-D_{P-L}=I(J;Y|X,Z)\le (I_h-I_L)/(L-h). $$
The equality uses $J\perp Z\mid X,Y$. For the inequality sum $I_{t-1}-I_t=D_t-D_{P-t+1}\ge D_L-D_{P-L}$ over $h<t\le L$. One can also use the minimum with the original bound. This subtracts all information common to the forward transition laws at those two time separations.

At fixed $X=x$, the joint kernel of $Y,Z$ is proportional to $K_L(x,y)K_{P-2L}(y,z)K_L(z,x)$. With respect to their common conditional marginal the Markov operator $C_x$ from $Y$ to $Z$ is a self-adjoint positive contraction, since the middle kernel is positive semidefinite and the factors at the ends agree. Let $\nu_y$ be the conditional density of $J$ given $x,y$ and $F_y=\sqrt{\nu_y}$ a unit vector in $L^2(dj)$. By reflection $\nu_z$ is the density of the **backward** neighbor given $x,z$. In contrast let $b_z$ be the density of the **forward** neighbor given $x,z$. Then $b_z=\mathbb E[\nu_Y|x,z]$. With expectations conditional on $x$ in the next display,
$$
\begin{aligned}
\mathbb E\|F_Y-F_Z\|^2
&=2\langle F,(1-C_x)F\rangle
 \le 2\langle F,(1-C_x^2)F\rangle\\
&=2\mathbb E\|F_Y-\mathbb E[F_Y|x,Z]\|^2
 \le 2\mathbb E\|F_Y-\sqrt{b_Z}\|^2\\
&\le 2\mathbb E D(\nu_Y\Vert b_Z).
\end{aligned}
$$
Integrate in $x$. The expectation of the last KL is exactly $d_*$. Total variation squared is bounded by the squared norm on the left, so the original estimates of the finite MGF and tangent remain true with $d_*$ substituted everywhere. This argument uses positivity of an operator, not merely positive entries.

In detail the geometric curvature bound gives $\mathbb E R^8\le e^{28C}$ and $\mathbb E R^{-8}\le e^{36C}$. The two fourth roots give the factor $2e^{16C}$ after including the sum of conditional second moments. The tangent clip at $b^2=2C\log(e/d_*)$ gives $4\sqrt{Cd_*\log(e/d_*)}$ from the clipped part, while the two omitted tails cost at most $4\sqrt{Cd_*/e}$ for $0<d_*\le1$. Use the untruncated zero argument when $C$ or $d_*$ vanishes.

A further finite-rotation option for $p>1$ is
$$\mathbb E_W e^{\pm\Delta}-1\le 4\,d_*^{1-1/p}\exp(8Cp).$$
Set $\chi=\|F_Y-F_Z\|^2/2\le1$, so $\mathbb E\chi\le d_*$. By Cauchy, $(M_Y-M_Z)^2\le4\chi(B_Y+B_Z)$. The symmetry formula then costs $2\mathbb E[\chi(B_Y+B_Z)/(M_YM_Z)]$. Hölder with exponents $p/(p-1),2p,2p$, Jensen and Cauchy give at most $4d_*^{1-1/p}(\mathbb ER^{4p}\,\mathbb ER^{-4p})^{1/(2p)}$, proving the claim. This has near-linear dependence on small $d_*$ at fixed $C$ by allowing $p$ to grow.

## Short ring

For $P=2L$, $Y=X_L$, $J_+=X_1$, $J_-=X_{P-1}$, the interiors of the two arcs are independent given $X,Y$ (also for $L=2$). Thus the chain rule and reflection give
$$ I(Y;J_+,J_-|X)=2(D_L-D_P)-(D_{P-1}-D_P)\le 2(D_L-D_P). $$
In particular the bound $2d$ with $d=(\ell_h-\ell_P)/(L-h)$ from the original argument holds on this ring too. Since $f(L)=(I_L+\ell_P)/2$, one also has
$$D_L-D_P\le\frac{I_h-(I_L+\ell_P)/2}{L-h}\le\frac{I_h-I_L/2}{L-h}.$$
The quartet subtraction $D_L-D_{P-L}$ would vanish identically for this geometry and is not a substitute here.

No bound uniform in the physical volume and cutoff on $I_h-I_L$ has been proved. The sharper difference concerns actual periodic full slices, not independent infinite-chain states. It does not imply a macroscopic compression or gap by itself.

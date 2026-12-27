# Spatial innovations of the actual two-cut forecast

This is a bound on detection of the surviving signal in physical slabs. It uses the actual Wilson law for localization and the ordered spectral interfaces of [PhysicalCells](PhysicalCells.md) for the limiting dispersion. The needed lower estimate remains open.

## Exact same-period normalization

Take even aligned $b,u$ as in [OppositeArm](OppositeArm.md), $t=u+4$, $T=t-b$, $H=P/2$, $i=(u+2-b)/2$, $j=H-2-b-i>0$. Use the real time-even calibrated width-two slab $X$. Inside the positive time half put the signed difference $f$ of the **later minus earlier** raw insertion at centers $i+1+b$ and $i+1$. Its transfer is $M=K_i(K_b X-X K_b)K_j$. Write $A$ for the spatial link configurations at $0,H$. Under the full periodic probability the density of $A$ is $K_H(x,y)^2/Z_P$ and
$$
 h=\mathbb E[f\mid A]=M(x,y)/K_H(x,y),\qquad
 \|h\|^2=\|M\|_{\rm HS}^2/Z_P=F_b(u).
$$
Here the transfer is gauge projected with the usual half spatial weights. Given the two cuts the two interiors are independent. The reflected path has the same forecast and the transposed insertion. The two mixed terms give $-2B(u)$ and the other two give $B(u-b)+B(u+b)$. A simultaneous spatial translation acts unitarily on the full law. The same calculation for $\langle h,U_x h\rangle$ gives the translated filtered reading. No changed period, one-sided pad estimate or thermal comparison is involved.

For the surviving [low channel](TwoGrids.md), replace $f,h$ by the linear spatially filtered $f_W,h_W$ with multiplier $\chi$. Projection on $A$ commutes with translations. In the ordered limits $\|h-h_W\|^2/\|h\|^2$ vanishes exponentially as $t$ grows since $(1-\chi)^2\le 1-\chi^2$. Hence the two unit vectors differ by a vanishing norm. No locality of $f_W$ is used.

## A Wilson projection

Choose a physical slab in direction 3 of width $L$, centered to within one site at the source, spanning the other directions including all Euclidean time. Take two separating planes of lattice sites. Let $B$ now denote their full tangential links (including time links), and $I$ all intervening links including the normal links up to the planes. With $P_{\cal D}$ denoting conditional expectation, put
$$Q=P_{B,I}-P_B,\qquad d=\|Qh\|^2/\|h\|^2.$$
Every plaquette meeting $I$ uses links in $I\cup B$. The product Haar reference and the actual exponential weight therefore give conditional independence of $I$ and the exterior given $B$. This remains true at the seam. So $Qh$ is orthogonal to every function outside the open slab including both faces. In fact $P_{B,I}h=P_{B,A\cap I}h$, since one can integrate the exterior part of $A$ conditional on just $B$. The conditional expectations preserve gauge invariance by equivariance of restriction and invariance of the measure. They need not commute with $P_A$.

For $Qh\ne0$, let $v=Qh/\|Qh\|$. Its translates by distinct integer multiples of $L$ that fit without overlapping interiors are orthonormal. Two neighboring slabs may share a face. Using **just their own two faces** in each projection avoids any period divisibility condition.

## Transverse law with a finite-time error

In the ordered filtered probability write $\mu_t=\mathbb E_t E$, $m_*=\inf\operatorname{supp}E$ and $Y=\sqrt{T}\,p_3$. The [shear shells](https://github.com/TORNADOG69/yang-mills-wilson-audit/blob/ed425af/Wilson-Filtered-Shear-Loss-2026-12-18.md) at fixed invariant mass and $p_1,p_2$ have transverse weight proportional to
$$e^{-T E}U(E)\,dp_3/E,\quad U(E)=(1-e^{-bE})^2.$$
Indeed the $12,12$ tensor factors do not involve $p_3$ and the radial profile depends only on mass. Integrate the derivative of $e^{-T E}U(E)g(Y)$ in $p_3$. For bounded smooth $g$ with bounded derivative,
$$\mathbb E_t[Yg(Y)]=\mathbb E_t[E g'(Y)]+T^{-1/2}\mathbb E_t[p_3(U'/U)g(Y)].$$
There are no end terms, even at a zero transverse mass by $U(0)=0$. The last multiplier before $g$ inside the expectation has magnitude at most two by $E U'/U=2bE/(e^{bE}-1)$. This also justifies summing over shells. Thus $\phi_t(\xi)=\mathbb E_t e^{i\xi Y}$ satisfies
$$|\phi_t'(\xi)+m_*\xi\phi_t(\xi)|\le |\xi|(\mu_t-m_*)+2/\sqrt T.$$
Solving from zero and using conjugacy gives
$$|\phi_t(\xi)-e^{-m_*\xi^2/2}|\le \tfrac12\xi^2(\mu_t-m_*)+2|\xi|/\sqrt T.$$
The right side tends to zero at each fixed $\xi$. Indeed exponential tilting concentrates the mean at the infimum by comparison of the tail above $m_*+\epsilon$ to positive mass below $m_*+\epsilon/2$, using a finite first moment at a fixed earlier time. This includes $m_*=0$. This characteristic function estimate concerns the **ordered** law. It does not differentiate a finite lattice dispersion.

## Quantitative restriction on localization

Take aligned $L=L(t)$ with $L/\sqrt{T}\to\lambda>0$ in fixed physical units. Integers rounded up suffice. Let $\bar d$ denote the successive upper limits of $d$, first in mesh at fixed period and reading, then in the extracted periods, then in the late aligned readings. Define $\sigma=\lambda\sqrt{m_*}$, dimensionless. Then
$$
 \boxed{\bar d\le\left(\int\sqrt{w_\sigma}\,dm\right)^2
        \le\sqrt{2/\pi}\,\sigma}
$$
for $\sigma>0$, and $\bar d=0$ if $\sigma=0$. Here $m$ is normalized Haar on the circle and $w_\sigma$ the density relative to $m$ of a wrapped centered Gaussian with variance $\sigma^2$ before wrapping. The same bounds apply to $h_W$.

To see this, take $U_L$ on the complexification of the full probability space, and its unit-vector spectral probabilities $\nu$ for $h/\|h\|$ and $\rho$ for $v$. For each strictly positive continuous circle function $r$, Cauchy gives
$$d=|\langle h/\|h\|,v\rangle|^2\le\int r\,d\nu\,\int r^{-1}d\rho.$$
The inequality is trivial at $d=0$. Every fixed nonzero Fourier coefficient of $\rho$ is zero once $P>(|k|+1)L$ for that index $k$, by the Wilson projection. For $\nu$, the coefficient at $k$ passes to $\phi_t(kL/\sqrt T)$ by the translated reading identity and separated convergence. Taking the three limits for continuous tests follows by uniform trigonometric approximation. No limits of the projections themselves are assumed. At positive $\sigma$ choose $r=w_\sigma^{-1/2}$, continuous and strictly positive. At zero take $r$ equal to $\epsilon$ at zero, rising to one outside an arc of size $\epsilon^2$, and send $\epsilon$ down to zero. Finally subadditivity of square root in the periodization sum bounds the affinity by $(2\pi)^{-1/2}$ times the integral on the line of the square root of the ordinary Gaussian density. Squaring gives the displayed constant.

Thus even a **subsequence** with $\bar d\ge\delta>0$ would imply $m_*\ge \pi\delta^2/(2\lambda^2)$. The ordered full filtered ratio would be bounded by $\exp[-b\pi\delta^2/(2\lambda^2)]$ by Laplace positivity. Any fixed weakening towards one then passes to the original same-period readings at each fixed eligible separation in the required order by strict positivity and convergence. This is an implication for the marked spectral edge under the cited interfaces. The lower bound on $\bar d$ has not been proved.


## Attempt at a lower bound and an obstruction

Use the original $f$ here, wholly inside $I$ for sufficiently late $t$ and fine mesh. Write $C=A\cap I$, $g=P_B f$, $z=P_{B,C} f$, $F=\|h\|^2$. By Wilson conditional independence and then the tower property,
$$F=\langle P_{B,I}h,f\rangle=\langle h,g\rangle+\langle Qh,z-g\rangle.$$
Hence
$$d\ge \frac{|F-\langle h,g\rangle|^2}{F\|z-g\|^2}$$
when the denominator is nonzero. A zero denominator forces the numerator to vanish. This is a test involving an extra spatial conditional law on the actual period. It avoids replacing any cut law by a product. A nonvanishing right side along the ordered upper limits would suffice. In particular one would need to deal with the forecast on the spatial faces, whose distance from the source grows only as $\sqrt T$, and the norm with **both** sets of boundary observations. Applying this argument directly to the nonlocal $f_W$ would be unjustified.

Here is a counterexample to controlling that norm just by positive symmetric sewing, bounded separated four-mark data and a small spatial forecast. Let $0<e\le1/4$, $s=e^4$ and, indexing from zero, set
$$
 K=\begin{pmatrix}2e&s&s&e\\s&1&s&e\\s&s&1&e\\ e&e&e&1\end{pmatrix},\qquad
 X_{01}=1,\quad X_{02}=-1
$$
with all other marked entries zero. $K$ is symmetric strictly diagonally dominant with positive diagonal, hence positive definite, and all its entries are strictly positive. On $(c,a,b,r)$ put the law
$$K_{cb}K_{ab}K_{cr}K_{ar}/Z,\quad Z=\mathrm{Tr}(K^4)\to3,\qquad f=X_{cb}/K_{cb}.$$
This square has conditional reflection independence in both directions. Take $A=(c,a)$, $B=(b,r)$, $I=c$. The mean is zero by the simultaneous swap of labels 1 and 2. $h$ and $g$ are the entrywise quotients of $XK$ and $X^\top K$, respectively, by $K^2$ (matrix square). Their marginal weights are the entrywise squares of $K^2$ divided by $Z$. Thus
$$Z F=2(1-s)^2,\quad Z\|g\|^2=2(5e^2+2s^2),\quad
 Z\|z\|^2=Z\|f\|^2=2(K^3)_{01}/s\sim4/e^2.$$
For the last equivalence the leading paths are $0,3,3,1$ and $0,3,1,1$. The separated product of the four marks has mean $\mathrm{Tr}((XX^\top)^2)/Z=4/Z$.

But $h$ vanishes off $c=0$ and there equals
$$(1-s)(1_{a=1}-1_{a=2})/(e^2+s(1+2e+s)).$$
Conditional on $(c,b,r)$ the two labels of $a$ cancel unless at least one of $b,r$ is in $\{1,2\}$. The event $c=0$ and this latter condition has probability at most $4s(K^3)_{01}/Z=O(e^6)$. Thus $\|P_{B,I}h\|^2=O(e^2)$ and $d=O(e^2)$. The numerator of the lower estimate stays positive. It is the extra conditional norm that diverges. [Exact replay](check_slab_innovation.py) enumerates all four indices, including the subtraction of the face mean.

This model has a directional signed mark and a divergent contact variance. It has no Wilson gauge fields, calibrated commutator or continuum identification. It invalidates the indicated shortcut only. In the actual Wilson problem no uniform lower bound on the fraction or on the ratio of the two sides of the Cauchy estimate is established.

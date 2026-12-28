# Local power control of the squared shear forecast

At each sufficiently late **fixed** physical reading a cutoff-dependent event on a macroscopic part of the original cuts cannot carry a positive fraction of the squared signal if its Wilson probability tends to zero. This includes joint observations after a dense earlier reveal. We use the ordered separated inputs of [ProfileScope](ProfileScope.md). No convergence of the detectors is required.

## Geometry and bound

Use the literal [SlabInnovation](SlabInnovation.md) source $f$, later minus earlier, in the positive time half. Keep $A$ the two original time cuts, $h=P_A f$, $F=\mathbb E h^2=F_b(u)$ with positive finite ordered limit and $T=t-b$. Translate the entire calibrated mark and forecast in direction 3 by $y$, rounding to sites. Let $C$ be any data on the part of $A$ inside the spatial half $[d-P/2,d]$ for a fixed aligned physical $d$, including tangential boundary links. No normal link may leave it. Choose a compact nondegenerate interval $I$ of positive shifts $y>d+1$ so the translated source lies strictly inside the opposite half for large periods. Reverse coordinates for the other orientation.

Write $\theta,\Theta$ for temporal and spatial reflections and define
$$
 K=\sup_{y\in I}\lim_P\lim_a
 \frac{\mathbb E[f_y\,\theta f_y\,\Theta f_y\,\theta\Theta f_y]}{F^2},
 \qquad M_s^2=\mathbb E_t\cosh(2s p_3).
$$
The first constant is finite by separated four-mark convergence. For uniformity bracket $I$ by two still separated translates. In spatial transfer the reflected reading of the translated cluster $f_y\theta f_y$ has terms $|X_{ij}|^2\lambda_i^r\lambda_j^{L-r}/Z$ with $X$ its fixed-width slab transfer, $r$ increasing by two slots per site, $L$ fixed on this ring. Convexity bounds every interior reading by the larger endpoint. The second constant uses the normalized ordered momentum law. Choose $s>0$ small enough that shortening $T$ by $2s$ preserves separation. The cone bound $|p_3|\le E$ and weight $e^{-TE}(1-e^{-bE})^2$ give finiteness.

Let $\omega$ be the harmonic measure at 0 of the slit $I$ in $|\operatorname{Im}z|<s$ with $I$ removed. For arbitrary events $B$ measurable on $C$ put $p=\limsup_P\limsup_a\Pr(B)$. Then
$$
 \boxed{\displaystyle
 \limsup_P\limsup_a\frac{\mathbb E[1_B h^2]}F
 \le M_s^{2(1-\omega)}(Kp)^{\omega/2}.}
$$
Limits are first along the mesh at fixed actual period, then along the extracted periods. The estimate includes adaptive choice of the event, by selecting approximate maximizers.

## Two reflections followed by continuation

At fixed cutoff and period for $y\in I$ the original temporal conditional independence and then spatial conditional independence give
$$
 \mathbb E[1_B h_y^2]=\mathbb E[1_B f_y\theta f_y]
 =\mathbb E[P_D1_B\,P_D(f_y\theta f_y)]
 \le\sqrt{\Pr(B)\,\mathbb E[f_y\theta f_y\Theta f_y\theta\Theta f_y]}.
$$
Here $D$ consists of all tangential links on both spatial separators, including time links. The squared norm of the second conditional expectation is the displayed four-mark reading by reflection. No link independence within $C$ is assumed.

Take subsequences realizing the left side of the boxed estimate in the ordered sense. When $\|1_Bh\|>0$, put $v=1_Bh/\|1_Bh\|$, otherwise zero. Consider
$$ A_{a,P}(y)=\langle v,h_y/\sqrt F\rangle.$$
Its value at zero is $\|1_B h\|/\sqrt F$ and on the interval its absolute value is bounded by the fourth root of the finite four-mark ratio times $\Pr(B)^{1/4}$. Pass to limits on a countable dense subset of $I$ together with 0. Take convergent inner subsequences at each period for these bounded numbers and event probabilities, preserving the inner extremum, then outer subsequences. Keep each finite list only for eventually suitable periods. The Gram matrices of normalized translates converge in this order to those of $e^{i p_3 y}$ in the ordered probability law by the calibrated two-mark dictionary. Rounding by $O(a)$ is allowed by separated smooth translate convergence as in [PhysicalCells](PhysicalCells.md).

Cauchy for every finite linear combination therefore represents the limiting function on that set as $A(y)=\langle v_*,e^{i p_3 y}\rangle$ with $\|v_*\|\le1$ in the complex spectral space. It extends analytically to the strip with bound $M_s$ by transverse symmetry and the exponential moment. Continuity gives $|A|\le(Kp)^{1/4}$ on the slit. Apply the maximum principle to $\log|A|$ with these two boundary bounds, taking limits of positive upper bounds if necessary. This proves the estimate after squaring. No complex finite-lattice shift, fractional transfer kernel, or vacuum replacement is used.

## Physical scale and clipping

Map the strip by $w=\tanh(\pi z/(4s))$ to the disk and $I$ to $[r_1,r_2]$, length $\ell$. The average over this segment of $\log|(1-uw)/(w-u)|$ vanishes on the circle and is harmonic off the segment. Its value at zero is at least $-\log r_2$ and its supremum is at most $\log(4e/\ell)$ by integrating $-\log|w-u|$ at the midpoint and using $|1-uw|\le2$. Comparison gives
$$\omega\ge-\log r_2/\log(4e/\ell)>0.$$
By the moments in PhysicalCells, $z_0=4s^2/(\eta T)<1$ gives
$$ M_s^2\le 1+128\frac{G(t_0-\eta)}{G(t_0)}\frac{z_0}{1-z_0},$$
since $(2k+7)!k!/[(k+7)!(2k)!]\le2^7$. Thus for $|d|=O(\sqrt T)$ we can take $s$ and both endpoints and the length of $I$ proportional to $\sqrt T$ in fixed units. The exponent stays positive uniformly in late readings. **The prefactor involving $K$ may grow.**

A window of bounded physical width at fixed reading can move anywhere on the spatial circle. Use the four half arcs starting or ending at $\pm D_0$, for a fixed integer $D_0$ larger than its width plus the link margin. Once $P/2>3D_0$, the largest gap of consecutive starting points is at most $P/2-D_0$, so the preceding start covers the entire window. Take the worst of these four estimates. For the [CutSweep](CutSweep.md) seam range and any central window ending before $d$, the whole prefix through that window fits inside $[d-P/2,d]$ for sufficiently large $P$ at each fixed reading. This latter assertion does not include arbitrarily long prefixes around the ring.

For nested data $C_0\subset C_1\subset C$ let $g=(P_{C_1}-P_{C_0})h/\sqrt F$, allowing the zero projection for the earlier term. Then $\|g\|_2\le1$. On $B=\{|g|>R\}$ its squared integral is bounded by
$$
 2\sum_{j=0}^1\mathbb E[(P_{C_j}1_B)h^2]/F
$$
by Jensen. The boxed bound also holds for weights between zero and one in $C$, replacing probability by mean. Indeed use $\sqrt w$ on both sides of the first Cauchy pairing with the translates (take $v=w h/\|\sqrt w h\|$), and $w^2\le w$ in the spatial estimate. Consequently
$$\limsup_P\limsup_a\mathbb E[g^2 1_B]\le4M_s^{2(1-\omega)} K^{\omega/2}R^{-\omega}.$$
If the squared gain has ordered lower limit $\delta>0$, choose finite $R$ making this cost at most $\delta/2$. Then $W=\mathrm{clip}(g/R,-1,1)$ satisfies $\liminf_P\liminf_a\mathbb E[gW]\ge\delta/(2R)$. Its residual $(W-P_{C_0}W)/2$ is a unit bounded detector of $h/\sqrt F$ with at least half that response. These projections on link data preserve gauge invariance by equivariance. This is a conversion of local gain to bounded capture. Neither positive gain nor a uniform physical ratio is proved.

## Why one cannot concatenate such marginal bounds

On a four-label square as in SlabInnovation take $K_0=I+e\mathbf1\mathbf1^\top$, $e>0$, and $X=(pq^\top+qp^\top)/2$ with $p=(1,-1,0,0)$ and $q=(0,0,1,-1)$. Use the law proportional to $K_{0,cb}K_{0,ab}K_{0,cr}K_{0,ar}$ and insertion $X_{cb}/K_{0,cb}$. The two-cut forecast is $h(c,a)=X_{ca}/(K_0^2)_{ca}$ since $XK_0=X$. With $Z=3+(1+4e)^4$, the signal and four-mark reading are both $2/Z$. Each individual marginal of the normalized $h^2$ law is identical to the ordinary one and the individual forecasts are zero. Yet $\mathbb E|h|=4(2e+4e^2)/Z$ tends to zero. Thus the strongest marginal event control alone permits rare **joint** support. This is an abstract comparison, with no Wilson or shell claim. [Exact replay](check_spatial_power.py) checks this example and the coefficient and covering calculations.

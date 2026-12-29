# Third-direction cost of a fixed-box detector

This addresses the critical fixed-box input of [CollectiveAperture](CollectiveAperture.md). We prove a finite Wilson comparison with explicit shape costs. If the rectangular ratio below stays bounded in the ordered limits, even that input is impossible. This uses neither a uniform spectral gap nor a replacement of the registered innovation by a one-cut source.

## Boundary failure and corrected comparison

Keep $N=P/a$ divisible by four. In axes $(1,3)$ write coordinates $(x,y)$ and use periods
$$
 \mathrm{ax}:\ (N,0),(0,N),\qquad
 \mathrm{dg}:\ (N,-N),(N/2,N/2),\qquad
 \mathrm{rect}:\ (N/2,0),(0,2N).
$$
The two other directions keep their original periods. All three partition functions use the same coupling, Haar and local action convention. These are the shapes of [Claude E5](https://github.com/TORNADOG69/yang-mills-wilson-audit/blob/3044ef9/claude-board/lane-e/E5-DOUBLE-REFLECTION-STATE-REPLACED-BY-A-PARTITION-RATIO-2026-12-28.md), with axes relabeled.

The diagonal reflection $R_s(x,y)=(s-y,s-x)$ fixes $x+y=s$. On the **original** torus it translates the antipodal plane by $\tau=(N/2,N/2)$. Let $X$ be a tangential $02$ plaquette trace there. Then $Y=X-U_\tau X$ is gauge invariant and $R_sY=-Y$. Strict positivity of the Wilson density and nonconstancy give
$\mathbb E_{\rm ax} Y R_s Y=-\mathbb E_{\rm ax}Y^2<0$.
Thus the usual closed-half reflection proof fails. This example does not decide positivity for tests far from the seam.

Use instead the two halves cut at $x+y=s,s+N/2$. Each is a cylinder with tangential period $(N,-N)$. On dg both separators are fixed pointwise. Sewing the halves on ax requires a tangential half-period translation on the second separator. For a real mark $A$ strictly in one half and $B$ strictly in the other, use their corresponding cylinder placements on dg. Then
$$
 Z_{\rm ax}|\mathbb E_{\rm ax} A B|\le
 Z_{\rm dg}\left(\mathbb E_{\rm dg} A R_s A\cdot\mathbb E_{\rm dg} B R_s B\right)^{1/2}.
$$

To see this, keep separator tangential links with half weights for plaquettes within each separator. Every plaquette crossing it splits into two paths between the same separator vertices. These are precisely the bisected $13$ plaquettes. Their kernel on path holonomies is proportional to $\exp[(\beta/2)\operatorname{ReTr}(g h^*)]$. It is a Gram kernel by the real matrix inner product and its exponential tensor series with nonnegative coefficients. Each half therefore gives a vector by integrating the interior with the insertion and all its path features. Use the tensor product over bisected plaquettes and $L^2$ over separator links. Orient corresponding paths from the same endpoint. Translation on a separator permutes these features and Haar variables unitarily. Untwisted sewing is the inner product with the reflected half, twisted sewing inserts that unitary. The squared half norms are the indicated unnormalized dg pairings. This proves the comparison by Cauchy, including the boundary features.

Let $W$ be a real gauge-invariant raw test bounded by one and odd in axis 1. It fits in a box about zero in axes 1 and 3. All other coordinates are arbitrary. Choose a step $L$ in sites larger than the full extent along $x+y$ of a centered bounding box, with strict slack also for open even axial slabs as in CollectiveAperture. Fix $m\ge1$ and take $N$ sufficiently large compared to $mL$ for all placements below and for that note's even exponent condition with circumference $N/2$. Write
$$
 F(k)=\mathbb E_{\rm dg} W R_{kL}W,\qquad
 C(k)=\mathbb E_{\rm ax} W U_{(0,2kL)}W .
$$
Then $F(k)\ge0$ for $0<|k|<2m$. Applying the comparison at $s=kL$ gives
$$
 |C(k)|\le (Z_{\rm dg}/Z_{\rm ax})\sqrt{F(k)F(-k)}\quad (1\le k\le m).
$$
Indeed conjugation by the second displacement moves the reflecting plane back to $-kL$. Use local lifts near the separating plane before identifying either torus.

## Summing the comparison

Put $n=2m$ and $S=n^{-1/2}\sum_{j=0}^{n-1} U_{(jL,jL)} W$, with $S'$ the same sum for $R_0 W$. On dg, in the axis-1 transfer, there is a circle of length $2N$ along axis 3 and closing translation by a half-$N$ step after $N/2$ transfer sites. This follows from the equivalent period basis $(N/2,N/2),(0,2N)$. Accordingly
$$
 R=Z_{\rm rect}/Z_{\rm dg}\ge1,\qquad
 \mathbb E_{\rm dg}e^{sS}\le R e^{5s^2/2}.
$$
The closing translation is a unitary permutation of fields. The first inequality is trace domination by the positive unmarked transfer without the unitary. For the second place the seam in an unused gap. Each translated mark is still odd in its own axis-1 slab. Apply the chord comparison inside the positive twisted path integral first. The ensuing fractional gap argument of CollectiveAperture works with the unitary as an extra operator-norm one factor commuting with free transfer. The unmarked Hölder cost is precisely $Z_{\rm rect}$. The other sum has the same bound by axis 3 since $R_0 W$ is odd there.

Averaging both signs at $s^2=2/5$ gives $\mathbb E_{\rm dg} S^2\le5(eR-1)$. Alternatively integrate $\min(1,2R e^{-u^2/10})$ in $u^2$ to get $10(1+\log(2R))$. Both hold also for $S'$. Write $H(R)$ for the smaller bound. Translation invariance gives
$$
 \sum_{|k|<n}(1-|k|/n)F(k)=\mathbb E_{\rm dg} SS'\le H(R).
$$
As $F(0)\ge-1$, arithmetic-geometric mean and the weights at least $1/2$ through $m$ give the finite estimate
$$
 \boxed{\sum_{k=1}^m |C(k)|\le
 \frac{Z_{\rm dg}}{Z_{\rm ax}}(1+H(R))
 \ \le\ 5e\,\frac{Z_{\rm rect}}{Z_{\rm ax}}.}
$$
There is no twist cancellation assumption in this inequality. Neither ratio is identified with a physical reading.

## Conditional spatial obstruction

Suppose the first right hand side in the box has finite ordered upper limit $D$ on the required trajectory. In particular an ordered bound on the rectangular ratio suffices. A bounded diagonal ratio alone does not control this proof. The shape condition is open.

Take $W$ of a fixed physical centered box, odd-projected in both shear axes as in [OddAperture](OddAperture.md), still bounded by one. Choose fixed physical steps in 1 and 2 and use twice the above diagonal step for axis 3, all with legal lattice rounding. In the three-axis version of that note put $\mathcal R=\prod_{i=1}^3 r_T(U_i)$ with $T=t-b$ in fixed numerical units. For each fixed reading,
$$
 \limsup_P\limsup_a \langle W,\mathcal R^{-1}W\rangle
 \le (1+2D)(1+4T)^{-3/2}.
$$
Indeed strip off the first two inverse factors using the axial signs in succession. Translations in the other directions preserve the relevant support and oddness at each step. Only then apply the third estimate to the original bounded $W$. Its inverse coefficients are bounded by the zero coefficient. Truncate at $m$ before the inner limits and discard the remaining absolutely summable tail using $\|W\|_2\le1$, then increase $m$. No bound on unbounded tests under a change of geometry is needed.

For the literal normalized innovation $v$ on ax the other Cauchy factor $\langle v,\mathcal R v\rangle$ has ordered upper bound $O(1)$ by the original translated forecast Gram and sixth spatial moment, under the same registered and spectral assumptions. Hence fixed-box bounded response is $O(T^{-3/4})$ under the shape condition. In particular the proposed critical $c/\sqrt T$ response cannot then hold. This does not exclude detectors growing on all three axes, a fixed-reading lower bound, or full-cut capture. A uniform physical decay ratio remains open.

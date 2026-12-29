# A spatial translation that leaves the far observations fixed

This gives an actual Wilson lower bound for the literal innovation. It decays exponentially in the number of sites in a slice. The proof uses a unit spatial shift on the near cuts. It avoids a cost proportional to the bare coupling per site and needs no equilibrium replacement of the two arms. It is not a uniform physical bound.

Use [SpatialInnovation](SpatialInnovation.md) and the ordered translation law in [ProfileScope](ProfileScope.md). Let $V=N^3$, $A$ the near pair, $C$ disjoint exterior cut links as there, $h=P_A f$, $k=P_C f$, $\Delta=h-k$ and $F=\|h\|^2>0$. All action and probability estimates below use one original Wilson law.

### Change of variables on the cut

With $e$ a spatial unit vector in direction 3, change spatial links on both near slices only by
$$
 (R U)_i(x)=U_3(x) U_i(x+e) U_3(x+\hat i)^{-1}.
$$
Longitudinal links are unchanged and conditional on them the transverse change is a permutation with fixed Haar rotations. The transformation is invertible and preserves product Haar. On either cut this is translation followed by a vertex gauge. It preserves the total spatial action, even across the seam. Thus $h\circ R$ is the spatial translate of $h$ by one lattice step, up to the convention for the sign of the shift, while $k\circ R=k$. These facts would not follow by moving the full spacetime field.

Write $D_p=1-\operatorname{ReTr}(U_p)/2$. For each changed transverse link $l$ the squared quaternion displacement is exactly $2D_{p(l)}$ where $p(l)$ is its spatial plaquette with direction 3. The list contains $4V$ distinct plaquettes. Each of the $8V$ affected temporal plaquettes $q$ sees one changed link for large $N$. By the triangle inequality
$$
 D_q(RU)\le 2D_q(U)+2D_{p(l)}(U).
$$
Consequently on the good event $G$ where the sum of $\beta D$ over the $12V$ old plaquettes is at most $32V$, the increase of the action $\beta\sum D_p$ is at most $128V$. By [the deficit bound](https://github.com/TORNADOG69/yang-mills-wilson-audit/blob/5a50d33/Wilson-Deficit-Product-2026-12-12.md) with tilt $\beta/2$,
$$\Pr(G^c)\le\exp[-(16-18\log 2)V].$$
For example, the change of variables applied to $1_G|\Delta\circ R|^2$ costs at most $e^{128V}$ in the integral, with the original weight divided by the transformed weight. It follows that
$$
 \|h\circ R-h\|^2\le
 2(1+e^{128V})\|\Delta\|^2+4\|f\|_\infty^2 e^{-(16-18\log 2)V}.
$$
The sign of the tilt and the unchanged spatial action are essential.

### Detecting a nonzero displacement

Fix a nonzero physical shift $s$ and take $n$ nearest to $s/a$, using $s>0$ for definiteness. On functions of $A$ which are gauge invariant the step is a unitary translation in the actual marginal. Hence $n\|h\circ R-h\|\ge\|h\circ R^n-h\|$. By the registered translation Gram,
$$
 \lim_P\lim_a\|h\circ R^n-h\|^2/F
 =2\mathbb E_t[1-\cos(s p_3)]>0.
$$
Strict positivity uses the nonzero shell law with a continuous transverse distribution, not a postulated massive shell. By the [transverse estimate](SlabInnovation.md) the constant for fixed $s$ need not be uniform in $t$. For each fixed eligible reading and sufficiently late fixed period, the superpolynomially small error beats $a^2 F$ by [PrivateChains](PrivateChains.md). Therefore for sufficiently fine meshes,
$$
 \lambda=\|\Delta\|^2/F\ \ge\ c_{t,s}\,(a/s)^2 e^{-128V}.
$$
A direct finite version uses the measured squared displacement in place of the ordered moment. The telescoping is only for the two-cut marginal. No iterated change of the full measure is used.

Thus for the **complete** near product class of SpatialInnovation, including joint gauge averages, $\Gamma\ge\exp[-(256+o(1))V]$ in the inner limit. All gauge-dependent frame choices inside $R$ disappear on $h$. This quantitative lower bound still tends to zero. It neither confines the response to a bounded physical subregion nor gives the required period comparison or physical ratio.

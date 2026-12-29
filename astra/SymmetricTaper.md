# Spreading a cut translation through a Wilson collar

Under the assumptions of [CovariantShift](CovariantShift.md) we obtain
$$
 \boxed{\displaystyle \lim_{a\to0}\frac{-\log\lambda}{N^3}=0,\qquad
 \lambda=\frac{\|P_A f-P_C f\|^2}{F}.}
$$
Here the mesh limit is at each sufficiently late fixed period for a fixed physical reading. The near cuts are antipodal and the outward buffers contain arbitrarily many lattice steps in the mesh limit. All statements refer to the original four-dimensional Wilson probability. This also gives $-\log\Gamma=o(N^3)$ for the complete jointly gauge-averaged near product class of [SpatialInnovation](SpatialInnovation.md). These bounds are consistent with a vanishing continuum innovation.

## A family of real skew operators

Put $V=N^3$. Keep direction-3 links fixed and let $B$ shift strings of open path variables forward one step in direction 3 with parallel transport of both endpoints back to the old locations. This is real orthogonal and isometric for every counting $\ell^p$ of quaternion lengths. It satisfies $B(uv)=(Bu)(Bv)$ on composable paths with the indicated shifts of origins understood. On links this is the transformation in CovariantShift. Put $D=B-I$. For positive-link fields $U$ in the other directions, $|DU|^2$ is twice the deficit of the corresponding longitudinal plaquette.

Given $\epsilon>0$, choose a finite family of Laurent polynomials $A_j(B)=\sum_k c_{jk} B^k$ with real coefficients $c_{j,-k}=-c_{jk}$ so that on the unit circle
$$
 \operatorname{avg}_j|e^{A_j(z)}-z^2|^2\le\epsilon^2|z-1|^2.
$$
Take many distinct angles in $(\pi/3,2\pi/3)$ and disjoint small neighborhoods there. For each angle use a smooth odd periodic real phase equal to $2\theta$ from zero up to the neighborhood, and to $2\theta-2\pi$ above it through $\pi$. Smooth the jump inside the neighborhood, extending by oddness on the negative axis. At any frequency at most one branch is exceptional, where $|z-1|$ is bounded below. Approximate the phases in $C^1$ by odd trigonometric polynomials (their smooth Fourier series suffice), then multiply by $i$. Near zero the error is proportional to $|\theta|$ since each phase vanishes there. This proves the claim by first increasing the family size and then improving the approximations. The inverse signs obey the same bound. Two steps ensure compatibility at $z=-1$.

We use $A$ for a selected polynomial locally in this proof, distinguishing it from the near observation. Constants with subscript $A$ may depend on this fixed polynomial. Choose an integer taper length $L$ after fixing the family. Let $s_t$ be one on the near slices and their two adjacent layers on either side, then decrease to zero over $L$ steps, zero elsewhere, $|\delta_t|=|s_{t+1}-s_t|\le1/L$. Use the time of the origin for each positive link. For sufficiently fine lattice spacing the two collars are disjoint and miss the far cuts. Time here is a lattice index. The flow parameter $\tau$ below has no interpretation as physical time.

## Conditional Haar flow

For $|\tau|\le1$ evolve every transverse link, including the temporal links, by
$$
 \dot U=s_t(AU-U\langle U,AU\rangle).
$$
Use the real quaternion inner product pointwise. Conditional on all direction-3 links the flow acts separately on each string. For large $N$ the polynomial has no diagonal block, so $AU$ at a site is independent of that site's quaternion as a function on the product space. The intrinsic divergence there is $-3s_t\langle U,AU\rangle$, the Laplacian of a linear coordinate on the unit three-sphere. Its sum along each string vanishes by skew-adjointness. Thus the smooth flow preserves product Haar, also after conditioning is removed. The flow and endpoint replacements below are equivariant under vertex gauges.

Define the defect $Q_{ij}$ of each face as the difference of its two length-two positive paths. Its squared norm is twice the plaquette deficit. Use all affected layers and a fixed extra margin, extending $s$ by zero. Write $U_0$ for the initial transverse field collectively in norm estimates. For $p=2,4$ one has
$$
 \|DU(\tau)\|_p\le C_A\|DU_0\|_p.
$$
Indeed $B$ commutes with the vector field as transport is orthogonal. The field is Lipschitz in each such norm on the product of spheres by finite support. Apply Gronwall to $BU,U$. This works on any union of whole strings. The radial term costs at most $C_A\|DU_0\|_4^2$ in $\ell^2$ because
$$
 \langle U,AU\rangle=-\tfrac12\sum_k c_k|B^k U-U|^2.
$$
Throughout use $\|(B^k-I)U\|_p\le |k|\|DU\|_p$, so $\|AU\|_p\le C_A\|DU\|_p$.

## The symmetric action estimate

On temporal faces transverse to 3 write $Q=uv-wz$, where the first path takes the temporal edge $u$ at $t$ then the spatial edge $v$ at $t+1$. Both edges of the other path start at $t$. Put $G=u(Av)$. With $A$ acting on the appropriate open paths,
$$
 \dot Q=s_t A Q+\delta_t G+R,\qquad
 \dot G=s_t A G+\delta_t u(A^2 v)+R',
 \qquad \|R\|_2+\|R'\|_2\le C_A\|DU_0\|_4^2.
$$
Indeed the Leibniz error is exactly
$$
 A(ab)-(Aa)b-a(Ab)=\sum_k c_k(B^ka-a)(B^kb-b).
$$
Use Hölder, the preceding radial estimate, $D(Av)=A Dv$, and the bounded sup norm of $Av$. Applying $A$ to a radial error also costs only a fixed operator norm. For transverse spatial faces the first equation holds with $\delta=0$. For direction-3 faces use the equivalent defect $DU$ and commute $D$ with $A$. There is no taper difference for these faces, including direction-3 temporal faces.

Set $G=0$ on the faces with no taper term. Conjugate both equations by $e^{-\tau s_t A}$ on each string of paths, an orthogonal operator. Integration first for $G$ and then $Q$ gives
$$
 Q(\pm1)=e^{\pm s_t A}(Q(0)\pm\delta_t G(0))+E_\pm,\qquad
 \|E_\pm\|_2\le C_A(\|DU_0\|_4^2+L^{-2}\|DU_0\|_2).
$$
Here the second power of $L^{-1}$ comes from applying the first taper difference to the error in $G$ with its own taper difference. The leading cross term in the **sum** of the two squared norms cancels exactly. Estimating the two changes separately by absolute values at that step would lose a power of $L$.

With failure probability smaller than every inverse power of $N$, on the $O(LV)$ faces used here,
$$
 \|Q(0)\|_2^2\le C LV/\beta,\qquad
 \|Q(0)\|_4^4\le C LV/\beta^2.
$$
The same bounds with $L$ removed hold on the fixed number of central layers including all incident faces of the near slices. For the second moment use [#36](https://github.com/TORNADOG69/yang-mills-wilson-audit/blob/5a50d33/Wilson-Deficit-Product-2026-12-12.md) directly. For the fourth, set $x=\beta |Q|^2/2\le2\beta$. Then $x^2\le C e^{x/2}$, so the expectation of any product of these squares over distinct faces is bounded by $C_0$ to the number of faces. Use the chord bound $e^{x^2/(4\beta^2)}\le1+(e-1)x^2/(4\beta^2)$, expand over subsets, and apply exponential Markov at a sufficiently large constant times the count. The failure bound is $e^{-c\,\mathrm{count}/\beta^2}$ since $\beta=O(\log N)$. No independence is needed.

Consequently the sum of the two action increases is at most
$$
 C_A V(1/L+L/\sqrt\beta).
$$
Indeed multiply the squared-norm changes by $\beta/2$, using $\|G(0)\|_2\le C_A\|DU_0\|_2$ and the error estimate. On the fixed central layers the taper differences vanish, so the norm of the evolved incident defects is at most $(C+o_A(1))\sqrt{V/\beta}$ with **absolute** leading constant.

## Replacing the endpoints and paying the correct likelihood

At each near slice replace the final values on its spatial transverse strings by $B^{\pm2}U_0$ there. Leave all other strings at their flow outputs. For each branch and sign this defines a product-Haar preserving bijection $R_{j,\pm}$, since the selected strings were autonomous conditional on the direction-3 links. The far data and thus $k=P_C f$ stay fixed. On the two near slices the resulting action on $h=P_A f$ is exactly translation by two sites with the given sign, independently of branch.

By Duhamel for the link equation on the central strings the pre-replacement values differ from $e^{\pm A}U_0$ by at most $C_A\sqrt V/\beta$ in two-norm on the good event. By the spectral theorem for the orthogonal $B$ the mean over branches of the squared error between the latter and $B^{\pm2}U_0$ is at most $\epsilon^2\|DU_0\|_2^2$ on these strings. Choose a branch minimizing the sum for both signs. By telescoping the at most four product factors, each link having bounded incidence, the total change in incident defects in two-norm is at most
$$ (C\epsilon+o(1))\sqrt{V/\beta}.$$
The little-oh is for fixed family and taper. With the absolute central bound above the extra action change for either sign is at most $(C'\epsilon+o(1))V$ for $0<\epsilon<1$.

Fix any $\rho>0$. First choose $\epsilon$ small, then $L$ large relative to every branch constant, then mesh fine. For the selected branch the **sum** of the two action increases is at most $\rho V/2$. For any one of the fixed Haar bijections, the exponential of minus the action increase has expectation one by change of variables. Thus outside an additional bad set of probability at most $2J e^{-\rho V/2}$, where $J$ is the family size, none decreases the action by more than $\rho V/2$. In particular the selected positive sign costs at most $\rho V$. This avoids any assumption that the data-dependent choice itself preserves Haar.

Write $h_+$ for the positive two-step translate. On the good set use $h_+-h=\Delta\circ R_{j,+}-\Delta$ with the selected branch. Sum the transformed squared terms over all $J$ fixed branches, changing variables **on the selection events** with likelihood at most $e^{\rho V}$. On the bad set use the polynomial contact bound of [PrivateChains](PrivateChains.md). Thus for every fixed $b_0>0$,
$$
 \|h_+-h\|^2\le2(1+J e^{\rho V})\lambda F+o(N^{-b_0}).
$$
The two-step version of the telescoping in CovariantShift uses nearest multiples of $2a$ and yields a lower bound $c_t a^2 F$ in fixed units. The constant is positive for the fixed reading and eventually suitable periods. Therefore $\limsup_a(-\log\lambda)/V\le\rho$. Send $\rho$ to zero. The reverse inequality is automatic since $\lambda\le1$.

The taper is nonlinear, acts on many layers and uses both signs of the flow for the action estimate. Its physical width goes to zero at each fixed accuracy. The result does not furnish a fixed positive fraction of $F$, a fixed-region product witness, or a bound uniform at late readings. No period limit has been interchanged with the mesh limit.

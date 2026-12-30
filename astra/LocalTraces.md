# What can escape a dense set of very short Wilson traces?

Consider the original spatial near links at one or both antipodal times, in a rectangular cubical subcomplex $X$ with every side at least two lattice steps, no wrapping. Include all its edges. We also discuss the full three-torus. Use the original Wilson law at $\beta\ge0$. Each observation below is a **real half-trace** of a loop on the observed slice. All loops have at most twelve steps. They overlap densely.

## Local reconstruction modulo the center

At every vertex $u$ choose one inward sign for each of the three coordinate directions and take the three coordinate plaquettes through $u$ using those choices. Write the based holonomies as unit quaternions $P_i=(s_i,v_i)$ and $V_u=[v_1,v_2,v_3]$. In addition to all elementary plaquette traces, observe

* $\operatorname{Re}(P_i P_j)$ and $\operatorname{Re}(P_1P_2P_3)$ at each vertex,
* for every edge $e:u\to w$, all nine $\operatorname{Re}(P_i(u)U_e P_j(w)U_e^{-1})$.

Here $\operatorname{Re}$ denotes the scalar part. Quaternion multiplication gives
$$
 V_u^\top V_u=(v_i\cdot v_j)_{ij},\quad
 v_i\cdot v_j=s_i s_j-\operatorname{Re}(P_i P_j),
$$
$$
 \det V_u=s_1s_2s_3-\sum_{\rm cyclic}s_i(v_j\cdot v_k)
             -\operatorname{Re}(P_1P_2P_3).
$$
The edge data similarly determine $V_u^\top\operatorname{Ad}(U_e)V_w$. All loops are gauge invariant, including the orientation test at length twelve.

Where the frames are invertible, the Gram matrices and determinants determine them up to proper rotations. Lift the rotations to independent vertex gauges. The edge data then fix each adjoint link, leaving just a central sign per edge. Nonzero elementary plaquette traces force the product of these signs around every face to be positive. On the rectangular box a flat sign field is a vertex coboundary by path independence, so a further central gauge removes it. On a full torus it also has three winding signs, as seen by lifting to the periodic cover and comparing the gauge after each period. Conversely all the listed data are unchanged by these twists. The generic conditions hold almost surely by the estimates below.

This identifies the full invariant sigma field of the box up to null sets. One can choose the frames by triangular Gram factorization and a determinant sign, use measurable quaternion lifts and solve the finite sign system, or use the continuous orbit map on compact sets with fixed nondegeneracy bounds. For two disjoint cuts vertex gauges can be chosen separately.

## Stability under the Wilson law

Let $N=P/a$. Require all least frame singular values and absolute elementary half-traces to exceed $\tau\in(0,1)$. Failure probability is at most $CN^3(1+\beta)^{3/2}\tau$. Indeed the one-link conditional density is proportional to $\exp(x\operatorname{Re}(U V^{-1}))$, $0\le x\le6\beta$. A cap of radius $(1+x)^{-1/2}$ on $S^3$ has Haar mass at least $c(1+x)^{-3/2}$ with exponent within a constant of the maximum. Thus the density is bounded by $C(1+\beta)^{3/2}$. The same applies to a plaquette conditional on all other links except one of its edges. Each scalar coordinate has bounded Haar density. If $\|V_u c\|\le\tau$ for a real unit vector $c$, some $|c_i|\ge1/\sqrt3$, so $v_i$ lies within $\sqrt3\tau$ of the other columns' span. Each chosen plaquette has an opposite edge unique among the three. Condition off that edge and use a measurable unit normal to the other two columns. The scalar estimate and union bound suffice.

Let two good samples agree to $\epsilon\ll\tau^3$ on each listed scalar. The Gram matrices, oriented determinants and transported cross matrices differ by $O(\epsilon)$, with equal determinant signs. Use polar decomposition to gauge the orthogonal factors at each vertex to agree. This takes a proper rotation even if both factors are improper. The aligned frames differ by $O(\epsilon/\tau)$: for the two positive square roots $A,B$, solve $A(A-B)+(A-B)B=A^2-B^2$ in their two eigenbases with eigenvalues at least $\tau$.

The two adjoint rotations on an edge differ by $O(\epsilon/\tau^2)$. Multiply the cross-matrix difference by the inverse transpose and inverse of the first frames. The two relative frame matrices differ from identity by $O(\epsilon/\tau^2)$. The quaternion lifts agree up to sign within $O(\epsilon/\tau^2)$ by the rotation angle formula. A negative sign around a face would give nearly opposite scalar traces within $O(\epsilon/\tau^2)$, impossible by goodness and trace agreement. Remove the resulting flat sign on a box as above. Thus after gauge the maximum link discrepancy on $X$ is at most $C\epsilon/\tau^2$.

## Uniform error for the signed response

Use [SpatialInnovation](SpatialInnovation.md) with actual $v=\Delta/\sqrt F$ and $R_X=P_Xv$. For any near subset $X$,
$$
 R_X=P_X(f-k)/\sqrt F,\qquad k=P_C f.
$$
Both functions inside the projection read no $X$ links, by strict temporal clearance of the insertion and the distinct outward cuts. Their difference is bounded by $2\|f\|_\infty$. Gauge invariance on $X$ holds by extending vertex transformations to the rest of the lattice. Between two fixed configurations of $X$ at maximum quaternion distance $d$ the log weight changes by at most $6\beta |X|d$ at every fixed completion by plaquette telescoping. Normalization doubles that bound for the log conditional density ratio.

Let $\mathcal Q$ record all listed scalars in bins of width at most $\epsilon$. For a box or two boxes at distinct cuts we obtain
$$
 \|R_X-P_{\mathcal Q}R_X\|_2^2\le
 C\,\frac{\|f\|_\infty^2}{F}
 \left[(\beta N^3\epsilon/\tau^2)^2 + N^3(1+\beta)^{3/2}\tau\right]
$$
when $\beta N^3\epsilon/\tau^2\le1$. The left side is half the mean squared difference of two conditionally independent evaluations given the bins. Charge either bad sample by the deterministic bound and use the exponential density ratio on good pairs.

Take $\tau=N^{-14}$ and $\epsilon=N^{-45}$. By [PrivateChains](PrivateChains.md) the actual calibrated $\|f\|_\infty\le N^{4+o(1)}$ and $\beta=O(\log N)$ at fixed period. At every fixed eligible reading and sufficiently late fixed period with positive finite inner limit of $F$, the squared error is $O(N^{-3+o(1)})$. For every raw unit-second-norm test on $X$, conditioning it on the bins changes its normalized pairing by at most this error's square root by self-adjointness and Cauchy. A unit absolute bound is also preserved. There are $O(\log N)$ bits per trace with equal-width bins, but still $O(N^3)$ traces. This is no reduction to a fixed physical mesh, no bound on joint interaction order, and no signed lower.

# Six-step refinement on a rectangular near patch

The [local trace result](LocalTraces.md), including its precision estimate up to powers of $1+\beta$, holds using only half-traces of loops of length at most six. This is for a full rectangular cubical box at either near slice, or the two such boxes together. On full tori retain the same qualification about center twists.

## Paths and frames

At each vertex use one inward signed direction on each axis, depending only on that coordinate. For signed directions $i,j,k$ on distinct axes write $P(i,j)$ for the based plaquette word $(i,j,-i,-j)$. Form
$$
 A=P(i,j),\qquad B=P(j,k),\qquad C=P(k,i).
$$
Retain their individual half-traces, the cyclic pairs $AB,BC,CA$ and the triple $ABC$. Adjacent words cancel one shared edge and the triple cancels three pairs cyclically inside its trace. Thus these use at most six steps. They determine the oriented Gram data of the three imaginary vectors $a,b,c$ as in LocalTraces. Retain also all elementary face traces for center signs.

For each permissible reversal of a direction, cyclically relabel the triad so that direction is $i$. Add the same data for $D,B,E$ with $D=P(-i,j)$ and $E=P(k,-i)$, and the mixed traces of $DA^{-1}, E^{-1}C$. Both reduce to six steps. They give $a\cdot d,c\cdot e$ for the corresponding imaginary vectors. The remaining proper rotation of the second triad around $n=b/|b|$ is determined by those two numbers when
$$
 M=\begin{pmatrix}
 a_\perp\cdot d_\perp & a\cdot(n\times d)\\
 c_\perp\cdot e_\perp & c\cdot(n\times e)
 \end{pmatrix}
$$
is invertible. Here $\perp$ removes the $n$ component. The matrix acts on cosine and sine by Rodrigues' formula. Rotating the second triad around $n$ changes the two columns by an orthogonal matrix, so the singular values are intrinsic.

Across an edge in direction $i$ use the triad pointing along the edge at its start and back at its end. The transverse choices agree. Conjugation by $U_i$ carries the terminal $D,E$ to $A^{-1},C^{-1}$ at the start by canceling steps. Two noncollinear vectors determine a proper rotation. This recovers the adjoint transport, with no external frame at a boundary vertex. The plaquette signs finish as in LocalTraces.

## Small denominators

Use the same good conditions as LocalTraces for every triad and require also $|b|\sigma_{\min}(M)>\tau$ in every reversal. Each extra failure has probability at most $C(1+\beta)^{9/2}\tau$. To prove this, failure requires one row to lie within $\sqrt2\tau/|b|$ of the other row's span. For the first row choose a unit normal to the second, fixed when varying a private outer edge of $A$. The first row dotted with this normal is a scalar coordinate of $a$ times $|d_\perp|$, since the two coefficient vectors in that row are perpendicular and of equal length. The conditional cap estimate of LocalTraces bounds the probability by
$$
 C(1+\beta)^{3/2}\tau/(|b||d_\perp|).
$$
Its average uses two more private edges, one each for $B,D$. The five plaquettes $A,B,C,D,E$ have distinct private outer edges. Repeated single-edge conditional domination bounds the joint density of $B,D$ by $C(1+\beta)^3$ relative to product Haar. Under Haar the inverse imaginary radius has finite mean by the $\sin^2\theta$ angle density. The inverse sine of the angle between the independent imaginary directions also has finite mean by the $\sin\theta$ density. The other row uses $C,E$ in place of $A,D$. All degeneracies have probability zero.

## Transport stability

Between two good samples with trace discrepancies at most $\epsilon\ll\tau^3$, align the default and reversed triads separately to $O(\epsilon/\tau)$ as in LocalTraces. The two aligning rotations at a vertex differ by a rotation moving $b$ by $O(\epsilon/\tau)$, hence within $O(\epsilon/(\tau|b|))$ of a rotation fixing $b$. This follows by composing with the shortest rotation restoring its unit direction. The mixed dot products give
$$
 \left| M(\cos\alpha-1,\sin\alpha)^\top\right|
 \le C\epsilon/(\tau|b|)
$$
for that axial rotation (change the sign of $\alpha$ if needed). The extra good condition and $|b|\ge\tau$ show that the two alignments differ by $O(\epsilon/\tau^2)$.

First compare the rotations transporting the shared pair in the two **separately aligned** edge triads. The two input vectors have least two-column singular value at least $\tau$, and the rotation discrepancy on each is $O(\epsilon/\tau)$. Thus on their plane the operator discrepancy is $O(\epsilon/\tau^2)$. The bound extends to the unit normal by the cross product of an orthonormal basis. Changing back to the default vertex alignments costs another $O(\epsilon/\tau^2)$ additively. This proves the link estimate without multiplying a second time by a frame inverse.

Use the same $\tau=N^{-14},\epsilon=N^{-45}$ in LocalTraces. Replacing $(1+\beta)^{3/2}$ by $(1+\beta)^{9/2}$ in the failure term preserves the squared response error $O(N^{-3+o(1)})$ on the stated trajectory at fixed reading and period. The dense observations do not supply a lower response or bounded factor norms.

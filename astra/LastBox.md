# Overlapping spatial tests with one last centered box

Use [GuardArray](GuardArray.md). Linear tests in individual boxes can miss information stored entirely in interactions. There is a way to retain arbitrarily high orders in the spatial sum with the same concentration and translation estimates as for individual boxes.

## Construction on the actual periodic law

Use fixed physical lattice-rounded grid spacing $L_i$ in each spatial direction. At centers indexed by $j\in\mathbb Z^3$ put copies of the same box or paired boxes of GuardArray. Use a bounded spatial chart before the mesh and period limits and require clearance between interiors and all other boxes. The finite chart may grow with the reading. Include the one-link plaquette halos.

Fix a translation invariant total order of grid indices, for example lexicographic. At index zero choose a real gauge-invariant function $b$, bounded by one, which reads

* links in the interior $I_0$ and its separator $B_0$,
* any finite collection of interiors $I_j$ with $j<0$,
* any links in the prescribed patch outside **all** grid interiors, including other separators.

Restricting each interior read to near links is allowed. Use the **extended grid**, even for slots outside the chosen finite list meeting the support. For any finite family of translations lift a common chart containing all translated supports plus halos before identifying the period. The order is never imposed cyclically.

Put $W=b-P_{O_0}b$ where $O_0$ excludes just $I_0$. The second term integrates that interior by the Wilson kernel given $B_0$ keeping the other arguments fixed. It is gauge invariant and local to the same patch including the separator. In particular $W$ is orthogonal to $k=P_C f$. No odd parity is required.

For any finite set $J$ of distinct shifts use $W_j=U_{Lj}W$, with $Lj$ the vector of grid displacements. Condition on the complement $O_*$ of $\bigcup_{j\in J} I_j$ and reveal these interiors in increasing order. Each $W_j$ is measurable at its reveal. Its conditional mean before reveal is zero by the tower property from $O_j$. Its conditional range is contained in an interval of length two known before reveal, since the subtraction depends only on previously available data. Consequently
$$
 \langle W_i,W_j\rangle=0\quad (i\ne j),\qquad
 \mathbb E[\exp(s\sum_j a_j W_j)\mid O_*]\le\exp(s^2\sum_j a_j^2/2).
$$
Iterate the conditional variance proof in GuardArray. Independence of the $W_j$ is unnecessary. A general bounded joint function of the entire observed past and current box is allowed.

After clipping the sum, its conditional mean given $O_*$ uses all original noninterior arguments in the union of the translated patches and the separators. The independent conditional integrations over the selected interiors must be jointly applied to the clipped function, since a later term may use previously revealed variables. This gives exactly the local bounded test and far orthogonality of GuardArray.

## Consequence for the full conditional gain, with no degree cutoff

Choose a finite grid $J$ in a cube of side $O(\sqrt T)$ with $O(T^{3/2})$ sites. First reveal data $G$ in this patch including all selected separators and avoiding all interiors of the extended grid. Then at each site reveal $X_j=A\cap I_j$. Write $D_j$ for successive conditional projection differences. The common exterior was used to prove estimates, not as revealed input.

Conditional on $O_j$, the law of $X_j$ depends only on $B_j$, already revealed. Thus $D_j v$ is centered given $O_j$ by integrating the last argument. Also $D_j k=0$ by exterior measurability, so $D_j v=D_j h/\sqrt F$. If nonzero take $W=D_j v/\|D_j v\|_2$ at pivot $j$. It is local and centered with no future interior. Its grid translates are orthogonal by the preceding argument, which for second moments only requires square integrability. Also $\langle W,v\rangle=\|D_j v\|_2$.

Apply the three-axis inverse resolvent estimate of GuardArray. The test may be chosen at a maximizing pivot since support clearances for each fixed translation truncation are uniform over the cube at fixed reading. Under the same registered spectral hypotheses this gives
$$
 \limsup_P\limsup_a\max_{j\in J}\|D_j v\|_2^2=O(T^{-3/2}),
$$
with little-oh if $m_*=0$. Consequently in that case
$$
 \limsup_t\limsup_P\limsup_a
 \frac{\|P_{G,X_J}h-P_G h\|_2^2}{F}
 =\limsup_t\limsup_P\limsup_a\sum_{j\in J}\|D_j v\|_2^2=0 .
$$
This covers all orders of nonlinear dependence among the revealed interiors. It leaves the initial term $P_G h$ uncontrolled. The initial reveal cannot contain future slots omitted from a finite list.

For bounded capture take $b=\operatorname{sgn}(D_j v)$ at any site. Then $W=b-P_{O_j}b=D_j b$ and $\langle W,v\rangle=\|D_j v\|_1$. The translated difference estimate for $W$ uses the eighth momentum moment as before. A lower $\|D_j v\|_1\ge c T^{-3/4}$ at one site at arbitrarily late readings would give bounded capture in a cube of side $O(\sqrt T)$ after summation, clipping and re-centering. The cube grows by the translation range, with no factor depending on the number of past observations. A lower on the sum of squared second norms alone suffices for unit-second-norm capture by normalizing the projection difference. It does not by itself give a uniformly bounded test.

No signed lower is proved. These detectors read off-cut guards. Projection onto the complete near cuts can require exterior samples. The guard data cannot simply be dropped.

## Why truncating the degree instead would be risky

Here is a positive periodic transfer example. It has bounded physical excitation energy and an arbitrarily high conditional interaction order. It is not a Wilson model.

Use $n$ bits, $d=2^n$, $\chi(x)=\prod x_i$, $P_0=\mathbf 1\mathbf 1^\top/d$ and $T_s=P_0+e^{-Es}(1-P_0)$ with $E>0$. A step copies the state with probability $e^{-Es}$ and otherwise refreshes all bits independently. Keep the choice of step type as a common exterior flag. Given flags the bits factor. Take the periodic trace with $P=2H$, $H=i+b+j$, $j\ge i>0$, and $X=\operatorname{diag}\chi$. At the antipodal cuts $(x,y)$ one obtains
$$
 K=T_H,\quad M=T_i(T_bX-XT_b)T_j,\quad
 M(x,y)=[B\chi(y)-A\chi(x)]/d,\quad (A,B)=(1-e^{-Eb})(e^{-Ei},e^{-Ej}).
$$
Indeed the nontrivial part of the commutator is $P_0 X-X P_0$. The forecast $h=M/K$ uses entrywise division and $F=(A^2+B^2)/Z$ with $Z=1+(d-1)e^{-EP}$. These formulas retain the original trace even if its thermal term is large.

Reveal the flags plus all trajectories outside a collar of half-width $\delta<i$ around $x$. At least one refresh in each half of that collar has probability $(1-e^{-E\delta})^2/Z$, since any product containing a refresh has trace one. On this event $x$ has conditionally independent fair bits even after revealing the exterior. The parity coefficient of $h$ in $x$ at fixed $y$ has magnitude at least $A(1-1/d)$. In detail, writing $s=e^{-EH}$, its value is
$$
 -A/(1-s)+(A-B)\left[(1-s)^{-1}-(1+(d-1)s)^{-1}\right]/d.
$$
Hence the degree-$n$ conditional variance contribution divided by $F$ is at least
$(1-1/d)^2(1-e^{-E\delta})^2/2$.
The sum of conditional single-bit resampling losses counts that component $n$ times. Subdivision of the temporal steps leaves the example intact. A transfer-energy bound and conditionally independent interiors do not justify an order cutoff. Here the common refresh flag and global parity source prevent any inference of this behavior for the registered local shear. See [exact checks](check_last_box.py).

# A finite test for source capture in a straddling box

**Status.** Exact projection inequality on the original Wilson torus. The critical positive margin is open. This gives a sufficient test for [Dot's PG-1 optimum](https://github.com/TORNADOG69/yang-mills-wilson-audit/blob/2e65071/handoff/STATUS-DOT.md) using a signed ordinary source cross and only **unmarked** conditional integrations on a larger region. It does not identify the raw source with its cut forecast. The [rational replay](check_guarded_return.py) tests the algebra and a cancellation obstruction.

## Geometry and local integrations

Use the original two antipodal time cuts $C$ and the literal signed registered shear $f$ on its source arm, in the convention of [SlabInnovation](SlabInnovation.md). Reflect the **whole** label including the signed stencil when evaluating $F=\|P_C f\|^2>0$. The temporal contrast is odd about its own midpoint. Put $h=P_C f/\sqrt F$, which has unit second norm. All expectations include the original normalization and actual period. The late target has spatial width $c\sqrt{T}$ with $T=t-b$ in fixed physical units. At each fixed reading take sufficiently large periods, use aligned planes with clearance, and keep the mesh, period and subsequent reading limits in their prescribed order.

As in [GuardArray](GuardArray.md), choose an open box of links straddling a cut, with full touching plaquette collar $D$. Write $X$ for the interior cut links, $J=D\cup X$ and $Q=P_J-P_D$. The target fraction is $\|Qh\|^2$. Enclose the complete inner box and its collar strictly in a second open box $R$ with full plaquette collar $E$. Both boxes can have comparable diffusive width. Use each link exactly once and include seam plaquettes. In the exterior-source case keep the whole source outside $R$. Set
$$
 H=(C\cap R)\cup E,\qquad L=C\cup R^c .
$$
All these projections are conditional expectations. For any function of $J$, conditioning on $L$ integrates the noncut interior of $R$ with fixed interior cut and $E$. Indeed every plaquette meeting $R$ is in its closure, and the fixed cut splits the product Haar reference. Hence
$$
 P_L Q=P_H Q,\qquad QP_L=QP_H,\qquad Qh=QP_Hh.
$$
Use $U=P_L Q|_{L^2(L)}$. It is a positive contraction with $\langle y,Uy\rangle=\|Qy\|^2$ and is zero on $L^2(L)\ominus L^2(H)$. On $H$ use just $P_H Q$. The reverse integrations $P_J,P_D$ of $H$-functions require the **true unmarked marginal** on the closure of $R$. Free box weights cannot replace it.

Let $z$ be a bounded real gauge-invariant function of $C\cap R$ only. It may be a nonlinear combination of smoothed relational cut observations. Integrate auxiliary noise before testing and require the entire pullback to read only these cut links. In particular one cannot insert a general four-dimensional smearing here. All subsequent conditional averages preserve gauge invariance by equivariance. The eventual detector reads $J$, including both arms of the inner collar. It need not be cut-only.

## A bounded detector with a computable margin

Fix $\tau>0$ and an integer $n\ge1$. Put
$$
 A=(I-U)/(1+\tau),\qquad w=\sum_{j=0}^{n-1}A^jz/(1+\tau),\qquad r=A^nz,\qquad
 B_n=\sum_{j=0}^{2n-1}A^j/(1+\tau)+A^{2n}/\tau .
$$
All powers on $z$ stay in $H$. The **local witness** is $W=Qw$. It is centered conditional on the full exterior of the inner box by plaquette locality. In particular $\langle f,W\rangle=0$ if the source is exterior. Nevertheless the following identity holds:
$$
 2\langle h,W\rangle-\|W\|^2
 =\underbrace{2\langle f,z\rangle/\sqrt F-\tau-\langle z,B_n z\rangle}_{b_n(z)}
 +\tau\|h-w-r/\tau\|^2 .
$$
Indeed $(U+\tau I)w=z-r$ and
$\langle z,B_nz\rangle=\langle w,(U+\tau I)w\rangle+2\langle w,r\rangle+\|r\|^2/\tau$
by the geometric sum. Expand the square, using $\langle h,z\rangle=\langle f,z\rangle/\sqrt F$ and $h\in L^2(L)$. Thus
$$
 \|Qh\|^2\ge b_n(z), \qquad
 \|W\|_\infty\le 2\|z\|_\infty\sum_{j<n}3^j/(1+\tau)^{j+1}.
$$
The factor three uses only contraction of conditional means. No sup-norm contraction of $I-U$ is presumed. A uniform margin $\delta>0$ for fixed $n,\tau$ and a uniform bound $K>0$ on this last display give $\langle h,W/K\rangle\ge\delta/(2K)$. For an innovation the same pairing holds if the subtracted forecast is measurable on the exterior of the inner box. Check that geometry separately. No positive bound for the near-only detector class follows from this mixed witness.

## What must survive refinement

For a unit second-norm direction $z$, put $\alpha=\langle f,z\rangle/\sqrt F$. Optimizing the scalar multiplier gives $\alpha^2/\langle z,B_n z\rangle-\tau$. The multiplier has absolute value at most $1+\tau$ since $B_n\ge I/(1+\tau)$. A mere bounded dictionary need not give uniformly bounded normalized directions. For any closed span $S$ of cut codes, the best margin is at most $(1+\tau)\|P_S h\|^2-\tau$. Iteration cannot rescue a linearly invisible source.

In spectral order $B_n=(U+\tau I)^{-1}+A^{2n}(\tau^{-1}I-(U+\tau I)^{-1})$. It decreases to the inverse with norm error at most $(1+\tau)^{-2n}/\tau$. Write $\mu_z$ for the spectral probability of $U$ at $z$. For any fixed $\eta>0$,
$$
 \tau\langle z,B_nz\rangle\le
 \mu_z([0,\eta])+\tau/(\tau+\eta)+(1+\tau)^{-2n}.
$$
Consequently a strict excess of the ordered lower limit of $\alpha^2$ over $\lim_{\eta\downarrow0}\limsup_{\rm ordered}\mu_z([0,\eta])$ suffices. Choose $\eta$, then $\tau$, then $n$ before the ordered limits. No finite-cutoff nullspace count controls this near-zero tail. At fixed $Q,z,C$ enlarging $R$ decreases the limiting inverse quadratic form by restricting the variational supremum of $2\langle z,y\rangle-\|Qy\|^2-\tau\|y\|^2$ over $y\in L^2(L)$. This monotonicity is for the inverse, not every finite polynomial.

**Obstruction.** For exterior $f$ outside $R$, $y_0=P_H f/\sqrt F=P_E f/\sqrt F$ is in the kernel of $U$ since $f\in L^2(L)$ and $Qf=0$. It has identical cut-code moments to $h$. Completing the square with $y_0$ instead gives $b_n(z)\le\tau(\|P_E f\|^2/F-1)$. The boundary can therefore defeat this test even if the actual gain is positive. The unmarked marginal and signed moment still require physical estimates.

## Falsification

The exact finite replay uses signs $X,Y$ on the cut and reflected pairs of $D,E,f$. Given $X,Y$ the two arms are independent. In each arm the base weight is $(2+XD)(3+2DE)$. The visible model multiplies by $3+Ef$, the blind one by $(2+EY)(3+Yf)$. Both have strictly positive ordinary source cross with $X$. In the latter $P_C f=Y/3$ and $Qh=0$. In the former $\|Qh\|^2=3/5$ and the one-step margin is positive at $\tau=1$. Replacing $X$ everywhere by the product of two base signs leaves the test unchanged. These are algebraic examples only.

For free Maxwell, or a hypothetical gapless adjoint comparator **if** the same shift and Watson implications apply, a strict late uniform margin would contradict the zero spatial-shift deficit. In particular a proposed proof from soft locality or gauge covariance alone must explain why it does not apply in those models. No claim of adjoint gaplessness, physical Wilson margin, or continuum gap is made here.

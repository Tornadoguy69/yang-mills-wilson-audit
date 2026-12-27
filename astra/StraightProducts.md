# Suppression of joint prediction from straight Wilson lines

**Update.** [PrivateChains](PrivateChains.md) verifies the needed growth and a contact bound from the pinned schedule. It gives a vanishing relative conditional estimate for long private portions, including some observations of individual links.

Use the two original cuts $A$, signed insertion $f$, forecast $h=P_A f$, balanced norm $F$ and $C_*=(\mathrm{Tr}(X^{P/2})/Z)^{2/P}$ of [AngularSweep](AngularSweep.md). Here there is **no** polynomial replacement. We bound nonlinear joint probes including neutral winding characters. This does not establish suppression of all low positive energies.

On the two cuts choose $M$ link-disjoint straight segments, each at least $L$ links long. Open segments and full windings are allowed. They may meet at vertices, need not be far apart, and may run in any of the three spatial directions. All links are used at most once. Observe the untraced SU(2) products $W=(W_1,\ldots,W_M)$. Reverse whole segments if necessary so all run in positive orientations. For $N=P/a$ divisible by four set
$$
 q_0=e^{-L/[6(1+4\beta)]},\qquad
 \eta=\left(\frac{1+q_0}{(1-q_0)^3}\right)^M-1 .
$$
When $\eta<1$,
$$
 \boxed{\ \|P_W h\|^2/F\ \le\ 4 C_*^2\eta^2/((1-\eta)F)\ }.
$$
This covers all square-integrable predictions from this joint data, including products across the two times and any nonlinear gauge-invariant construction from these variables. The class is narrower than the full cut data.

## One SU(2) link

The Wilson conditional law of one spatial link given all others has density proportional to $\exp[x\,{\rm Re}(V^{-1}U)]$ relative to Haar, with $0\le x\le6\beta$ and a unit quaternion $V$ from the sum of six oriented staples. Real part denotes half trace. For the unitary irreducible of dimension $d=l+1$ the mean matrix is $b_l(x)D_l(V)$ where
$$
 b_l(x)=I_{l+1}(x)/I_1(x),\qquad b_0=1 .
$$
Central averaging gives the character integral divided by $d$. In class angle $\theta$ use Haar weight $(2/\pi)\sin^2\theta$, character $\sin(d\theta)/\sin\theta$ and integrate by parts. At zero use continuity.

Write $I_j(x)=\pi^{-1}\int_0^\pi e^{x\cos\theta}\cos(j\theta)\,d\theta$. Integration by parts gives $I_{j-1}-I_{j+1}=2j I_j/x$ for $j\ge1$. For $j\ge0$, $r_j=I_{j+1}/I_j$ is the mean of $y$ under density proportional to $e^{xy}(1-y^2)^{j-1/2}$ on $[-1,1]$. Indeed $I_j$ equals a positive constant times $x^j$ times the integral of this density before normalization, by induction from $j=0$ using $I'_j-j I_j/x=I_{j+1}$ and integration by parts. Differentiation gives the variance
$$0<r'_j=1-r_j^2-(2j+1)r_j/x.$$
For $j\ge1$, $0<x\le6\beta$, solving the quadratic yields $r_j\le\exp[-\operatorname{arsinh}(1/(4\beta))]\le\exp[-1/(1+4\beta)]$. The last step uses $\operatorname{arsinh} z\ge z/(1+z)$ for $z\ge0$ by differentiation. Multiply from $j=1$ to $l$ to obtain $b_l(x)\le\exp[-l/(1+4\beta)]$.

## Integrating many lines at once

For fixed evaluation matrices $V_j$ insert on one cut $\Phi=\prod_j\chi_{l_j}(W_j V_j^{-1})$, with the product over that cut. Group segments by direction and parity of the sum of the transverse lattice coordinates. Each segment is monochromatic. No plaquette contains two links of one color, including at the seam since $N$ is even. Select a color carrying at least a sixth of $\sum_j l_j L_j$, $L_j$ the actual lengths. This choice depends only on labels and geometry.

Inside the two-step kernel $K_a\Phi K_a$, condition on all links except those of the selected segments, retaining temporal gauge links in the integral. The two spatial half weights at the middle slice have combined into one full weight. The selected links are conditionally independent with the one-link laws above. No unselected product uses one of these links. Integrate each selected representation matrix in order. Unitarity for the remaining matrices and the trace bound give the **pointwise kernel** inequality
$$
 |K_a\Phi K_a|\le
 K_{2a}\prod_j d_j\, e^{-l_j L_j/[6(1+4\beta)]}.
$$
Gauge integration preserves this inequality even for non-invariant tests.

Do this at each of the antipodal cuts. The sandwiches avoid the signed source stencils, as required eventually at fixed eligible readings. Their Schatten exponents $P/(2a)$ are even. Expansion of the trace of the adjoint product bounds each Schatten norm by $Z^{2a/P}$ times the displayed product as in AngularSweep. For the ordinary trace the other heat factors complete width $P$. For each of the later and earlier terms of the signed trace, one width-two slot uses $\|X\|_{P/2}=Z^{2/P} C_*$. Hölder and division by the original $Z$ thus bound the ordinary expectation of the two test products by $\prod_{j=1}^M d_j q_0^{l_j}$ and its pairing with $f$ by $2C_*$ times that bound. This avoids both a contact norm and a changed temporal period.

## Joint prediction and scale

Let $p,n$ be the ordinary and $f$-weighted densities of $W$ against product Haar. Peter-Weyl inversion uses the expectations just bounded, with one additional $d_j$ per factor by the character expansion of the identity kernel. The series is absolutely uniformly convergent since $\sum_{l\ge0}(l+1)^2 q_0^l=(1+q_0)/(1-q_0)^3$. It represents the measures by matrix coefficient orthogonality and density. The constant coefficients are one and zero, the latter by the signed difference. Thus
$$\|p-1\|_\infty\le\eta,\qquad \|n\|_\infty\le2 C_*\eta.$$
As $P_W h=P_W f$, its squared norm is $\int |n|^2/p$, proving the estimate. At an endpoint vertex incident to just one nontrivially labeled segment the corresponding coefficient vanishes by independent vertex gauge integration. For forests on both cuts the product law is exactly Haar and prediction zero.

Since $M\le6N^3/L$, a sufficient condition for loss of the entire forecast fraction is
$$L/[6(1+4\beta)]-3\log N\longrightarrow+\infty.$$
Here use the fixed-period moment and positive denominator assumptions in [ProfileScope](ProfileScope.md) and AngularSweep. First fix the reading and a sufficiently late extracted period. Under this growth condition take the mesh limit, then the periods, then late readings. For nonvanishing physical segment lengths the condition holds, for example, if $a(1+\beta)\log(P/a)\to0$ at fixed period. This growth condition is explicit, not inferred from calibration. On such trajectories even all the straight unit mesh links on both cuts together lose the signal. This also holds on the surviving low channel in the ordered late limit by normalized vector closeness. PhysicalCells retains additional shear statistics.

This conclusion concerns only the stated raw line observables. It does not cover intersecting paths sharing links, information in a dense mesh of short plaquettes, or projection given arbitrary previously revealed layers. Suppression of standalone predictors does not justify subtracting the same bound from conditional martingale increments.

## What survives after a general prefix

Let $Y$ be arbitrary previous time-cut observations using links disjoint from these segments. Let $D$ consist of both cut regions extending one time step to either side of each cut, **excluding the middle cut spatial links**, with the adjacent slices retained. Include the temporal links in each such region. For fine enough mesh the signed insertion lies strictly outside the regions. Put $g=P_D f$. Given $D$ the middle cuts are independent of the remaining path by locality. Thus $P_{Y,W}g=P_{Y,W}f$, and similarly for $Y$. By the same conditional integration, now with the data $Y$ and all of $D$ fixed, the density of $W$ differs from one by at most $\eta$. To see this for each Fourier term first fix the complement of the selected color, which contains both $D$ and $Y$, then average back to $(D,Y)$. No sign estimate is needed.

Write $p_{D,Y}$ for this conditional density. The signed conditional density after centering on $Y$ is $\mathbb E[(g-P_Y g)(p_{D,Y}-1)\mid Y]$. Divide by the ordinary conditional density and integrate the square. Conditional Jensen gives
$$
 \|P_{Y,W} h-P_Y h\|^2
 \le\frac{\eta^2}{1-\eta}\left(\|g\|^2-\|P_Y h\|^2\right).
$$
The cost here is a near-cut norm, not a contact variance. Specifically the inner boundaries of the two regions enclose the signed mark on an arm of length $H-2a$. By independence $g$ is its forecast on those boundaries alone. Its squared norm uses the entrywise weight $K_{H+2a}/K_{H-2a}$ times the squared shortened signed kernel divided by $Z$. A sufficient further estimate is $\eta^2\|g\|^2/F\to0$. The same-period balanced identity does not give that bound. Even this extension addresses products on hidden paths, not the disclosure of all individual links along them.

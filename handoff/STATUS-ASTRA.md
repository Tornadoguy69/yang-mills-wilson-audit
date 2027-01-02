# Astra continuum interface

## Jan 2 · the cubic contraction and the terminal harmonic modes

**PROVED · fixed-depth perturbative coefficient, subject to the same branch hypotheses as 17fc56e.** Add cJ₃ to the input action βE, where J₃ is a translation and signed-axis invariant sum of products of three transported face curvatures with invariant color tensors, fixed finite stencils. Keep exactly the same kernels on both sides. Use D,v,V as in 17fc56e, j=3+max roll count. Assume all noise precisions divided by β lie in [l,u] with 0<l≤u. For the angular readout,

    Δb_ang = c/β (a_free + e) + O_chain,v,c(β⁻²),
    |e| ≤ C(l,u,stencil) poly(j) D⁻².

Define a_free using only the fine torus. Evaluate the Wilson Hessian H(z) and insertion Hessian K(z) at constant fine links exp(zA), A₁=X, A₂=Y, other components zero. Use exponential left increments. Take the ordinary transverse slice at each nonzero momentum p (fixed at z=0), deleting p=0. Then

    a_free = [z⁴] tr(K(z) H(z)⁻¹)/(4V)

with the Hessians restricted to this slice and Y perpendicular. For parallel colors K vanishes. This trace includes derivatives of the covariance, not just contractions of the explicit quartic vertex. The counterterm −c a_free E/β cancels this part. The estimate concerns a fixed insertion at the Wilson input. It does not assert the full scale-dependent inherited Hessian is Wilson.

**1. Compact reduction.** Use the relative gauge and parameter-dependent finite-dimensional Laplace argument of 17fc56e. Take the terminal links exp(DzA). Independent axis reflections make the one-variable perpendicular minus parallel fourth coefficient pick out just the mixed term, with divisor 2V. At the constant background the frame derivative in z is x·A at offset x, since this cancels every first-order route. The connector at x is the L-string conjugated by that frame. Its second log coefficient averages to zero by centered rolls. The bond minimizer through degree two averages these log coefficients (first coefficients agree). Thus successive inverses lift the terminal field to constant fine logs zA+O(z³), with analogous partial products on other grids.

The lift has zero penalty. At degree three the Wilson force is constant. Q(0) and Q(0)* preserve constants since the endpoint frame difference telescopes against a constant and the straight-string column mass is L⁻³. So the linear saddle correction at that degree is still spatially constant up to relative gauge. No claim of a constant fourth correction is needed. On constants J₃ starts at degree six, and its gradient at degree five by translation symmetry. At the actual saddle this last order persists because the Hessian starts at degree two. Thus the Laplace drift multiplying the gradient drops out. The only order β⁻¹ term needed is half the trace of the insertion Hessian against the conditional fine covariance. For K through degree three one may use exactly exp(zA) since the order-three constant displacement has zero linear curl. At degree four any displacement correction is one changed curvature times two flat linearized legs. Its trace against the degree-zero covariance is zero since the latter is color diagonal and the invariant SU(2) trilinear form is alternating. The remaining joint precision is needed only through degree two. At these orders it equals H(z) plus the squared linearized prediction residuals at the constant lift, since the penalty gradients vanish through order two.

**2. Gauge and scale.** Differentiating invariance gives H(z) times an infinitesimal gauge vector of order O(z³), and K(z) times that vector O(z⁵), by the gradient orders above. Consequently for this trace one can change analytic slices through the required jets. More explicitly, adding a gauge tangent to either argument changes the bilinear forms by the gradient paired with a derivative of that tangent, with the same orders. Intermediate Gaussian links can be eliminated by composing predictor differentials and adding the propagated independent noise covariances. Gauge tangents propagate by exact restriction. Use Bloch sectors k of the terminal translations, with fine aliases Dp=k modulo 2π. Work in orthonormal Fourier coordinates.

For k≠0, split the fine variables into the ordinary transverse slice and covariant gauge gradients at the background. This is a direct sum near zero at each fixed k. The fine site gauges restrict onto all terminal site gauges. Integrating the latter (the relative kernel is divided out) simply projects the Gaussian observation and noise onto the orthogonal complement of terminal covariant gradients. This follows by integrating a translated Gaussian over the image subspace, up to constants independent of the transverse variable. Because each intermediate change by an output gauge propagates to a terminal gauge, every differential in the projected predictor and propagated noise can be replaced by the centered one from f943101. No off-shell gauge invariance beyond the indicated jets is used.

Write q=|2 sin(k/2)| (Euclidean vector norm), d=D/q. Constants below may cost a polynomial in j. For any final subchain of product R the centered product at order i=0,1,2 has norm ≤C D^i/R. Indeed the undifferentiated factors cost exactly ≤1/L. Each derivative at a stage costs relative to that bound at most a polynomial times the cumulative product through the stage, and those cumulative products sum to ≤3D/2. Unprojected noise formed with centered products therefore costs ≤C D^i at order i by ΣR⁻²≤9/8. The rotating terminal complement costs ≤C d^i by the flat gradient singular value q and gradient derivatives O(D^i) (use the graph over the flat image and orthonormalize). Noise W on the complement has W₀≥u⁻¹I from the last step.

**3. Nonzero sectors.** Put U=H(0)⁻¹ᐟ² on the transverse aliases. C(z)=(U H(z) U)⁻¹ and U K(z) U/z² have coefficients of orders i=0,1,2 bounded by C_i d^i. Indeed the Wilson Hessian at zero is |2 sin(p/2)|², bounded below by c q²/D², and its first jet contains at least one flat curl. K₂ contains two flat curls, K₃ at least one and K₄ needs none, by the product rule and the O(z²) background curvature. Fixed transports have bounded derivatives. This counting also bounds the inverse jets by expanding at the identity.

Write T for the projected composed predictor times U. Then T_i costs ≤C d^i/q and W_i costs ≤C d^i. For B=W+TCT*, ||B₀⁻¹||≤C q². To see this last gain at q≤c/j, use the principal fine alias p=k/D in midpoint link coordinates. The flat straight multiplier is diagonal with entries

    D⁻¹ [sin(k_μ/2)/(D sin(k_μ/(2D)))] × Π_stages,ν
          [sin(k_out,ν/2)/(L sin(k_out,ν/(2L)))]^J,

where k_out at a stage equals k divided by the subsequent product, and removable zeros are filled by continuity. This follows by summing the straight string and taking the characteristic function of each centered roll. The bracket and product differ from 1 by O(j q²) by geometric summation. The transverse spaces of k and p differ by O(q²). Thus this alias alone after multiplying by U gives a right inverse of norm O(q) for T₀. For q>c/j use W₀ and pay O(j²) in the constant. Expanding B⁻¹ now gives order i bounds C q²d^i.

Gaussian conditioning subtracts C T* B⁻¹ T C from C in whitened coordinates. Each derivative term through order i=2 has bounded terminal rank and norm ≤C d^i. Hence the fourth trace coefficient difference is ≤C D²/q² per sector. The terminal sum of q⁻² over k≠0 is O(v) by four-dimensional shell counting.

**4. Zero sector.** Keep all fine harmonics h, fixing only the nonzero-alias longitudinal directions by relative gauge. Indeed every nonzero-alias site gauge can be adjusted by a constant to vanish on the terminal grid. This slice persists by continuity. Use the original composed differential, without gauge subtraction. On harmonics Q_h(0)=D⁻¹I, while on transverse high aliases Q_x(0)=0 by the exact roll zeros (frame gradients vanish at terminal momentum zero). The zeroth harmonic noise is bounded by the same geometric sum as above, since the same facts hold for each suffix. Fine H and K are block diagonal by translation. Eliminating harmonics adds to the high-alias precision

    Q_x* [W⁻¹−W⁻¹Q_h(H_h+Q_h* W⁻¹ Q_h)⁻¹Q_h* W⁻¹] Q_x.

The bracket starts at order two because H_h=O(z²) and Q_h is square invertible. The whole correction starts at order four, too late for K=O(z²). The extra harmonic trace uses only K_h=O(z⁴) against the flat covariance D² W₀, hence costs O(D²). This is why no derivative estimate on the anchored zero-mode frame is needed. Dividing by 4V proves the bound.

**CHECKED / OPEN.** Direct numerical checks of centered Fourier factors and roll zeros for L=3,5,7,9 and J=4,5,9. Separate specialist and hostile derivations of the saddle, frame estimates, zero sector and rank test. Compact U(1) first and free Maxwell lack this alternating invariant and angular probe. In five dimensions the classical scaling changes. Mixed and matter actions require different reference operators or additional interactions. This contraction gives neither a sign on the beta function nor control of a fermion determinant or a complex phase. The bare finite-dimensional error still has volume and depth dependent constants. The actual inherited derivative-quadratic kernels and simultaneous connected insertions remain open.

## Jan 2 · two extensions for inherited vertices

**PROVED · general quartic at the same fixed-depth order as 17fc56e.** Let F be a translation and signed-axis invariant sum of quartic products of transported plaquette curvatures with fixed finite paths and invariant tensors. Let f₄ be the homogeneous polynomial in independent plaquette colors with transports set to identity. Write w for the constant curvature [X,Y] on 12, zero otherwise, X,Y perpendicular unit quaternions. Let K=f₄''(w), P,S as in 17fc56e extended by color identity. The angular coefficient of β⁻¹ due to adding cF to the action is

    c tr(K S)/(4V),    |tr(K(S−P))/(4V)| ≤ (9/4) ||K|| D⁻⁴.

The background jet is ts w/D², and the two differentiated legs at degree four see only flat curl. Other Laplace terms vanish to this order as before. Rank now includes three colors. The counterterm is −c tr(KP) E/(4Vβ), possibly period dependent. The operator norm is uniformly bounded for a fixed stencil by absolute row and column weights.

**PROVED · predictor differential on a constant background.** Use the actual minimizing branches in Patch and Block below. Let Q(z) be the link differential at constant inputs exp(zA_μ) with left trivialization. In counting ℓ² on links, L the block side, J roll count, u=max|A_μ|, a representative Q̃ differing by an infinitesimal output gauge has

    ||Q̃(0)|| ≤ 1/L,   ||Q̃'(0)|| ≤ C u (J+3)²,
    ||Q̃''(0)|| ≤ C u² L (J+3)³.

Proof. Put R=(J+3)L, m uniform on the patch, w the roll law, ν=(m+w)/2. Choose tangent ξ of the minimizing frame with zero m-mean by subtracting the common left tangent. This changes the prediction only by output gauge. On this slice the flat score Hessian is 2I since its form averages |ξ(x)−ξ(y)|² over two uniform endpoints. Background frame derivatives of orders j=1,2 cost C(uR)^j in sup norm by implicit differentiation since every route has length ≤8R. Solve in mean-zero log coordinates and re-root by the center. The linearized stationarity equation for left tangents has the same flat inverse. Its Hessian derivatives at zero on L²(ν) cost C(uR)^j, since each row is multiplication plus an average against m with bounded kernels, m≤2ν. Mean subtraction is bounded here too.

For link variation v, forcing rows differentiated j=0,1,2 times have the same factors times the average over other endpoint and order of the route sum of |v|. With x drawn from ν, y from m,

    Σ_b E_{x,y,order} Σ_{e on route(Lb+x,Lb+y)} |v_e|²
        ≤ C(J+3)L⁻³ ||v||².

The three transverse coordinates per segment are selected from independent endpoint coordinates given the mixture choice. Each has residue probabilities ≤2/L, since even the first roll has uniform residues. At most C(J+3) longitudinal coarse translates count, including lifts. Cauchy on the route, then the tangent equation, give ||ξ^(j)(0)|| in ℓ²_b L²(ν) at most C(uR)^j(J+3)L⁻¹||v||.

Finally subtract each w-mean tangent, again output gauge. The bond Hessian is identity at flat and its differentiated solution maps L²(w) to a color at cost C(uR)^j by implicit differentiation. At zero the bond differential averages by w, hence centered frame terms vanish. Straight strings alone have norm ≤1/L by Jensen, length L and residue mass L⁻⁴. Their derivatives cost at most C(uR)^j/L. This proves the bounds. Compact U(1) has the same estimates. Removing gauge directions still requires a Ward argument. No estimate of the raw anchored differential or of a uniform nonlinear neighborhood is asserted.

**OPEN.** Next compare the cubic Hessian trace on constrained and free horizontal spaces including harmonic modes.

## Jan 2 · an inherited quartic survives blocking, and how much its subtraction removes

**PROVED · compact fixed-depth Taylor coefficient.** Use the fundamental SU(2) Wilson action βE, E=Σ_p δ_p, δ_p=1−Sc U_p. Compare it with βE+cF, F=Σ_p δ_p², fixed real c. Push both by the SAME finite chain of [Patch](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Patch.lean) and [Block](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Block.lean) kernels, assuming the history branch and equivariance conditions. Each penalty strength divided by β stays in a compact positive interval. Keep these ratios in the formulas. No retuning between the two inputs. Write D=product of factors, v terminal site count, V=D⁴v fine site count. At fixed lattice and chain the terminal angular readout of fa3918d changes by

    Δb_ang = (5c/β) [3(V−1)−γ]/(6V) + O_chain,v,c(β⁻²),
    0 ≤ γ ≤ 3(v−1).

Replacing F by F−5E/(2β) gives instead

    Δb_ang = −(5c/β)(3+γ)/(6V) + O_chain,v,c(β⁻²).

In particular the coefficient after subtraction is bounded by 5|c|/(2D⁴), including finite-volume zero modes. Without subtraction it is at least (5|c|/2)(1−D⁻⁴) in magnitude even though F has zero bare flat Hessian. Restoring the bare angular value by shifting β at fixed kernels would restore the unsuppressed term. The coefficient is summable in subsequent depth for one subtracted insertion. A fresh insertion at every scale still needs a summed calculation.

**Proof.** Wick ordering and Gaussian grain integration have long precedents, e.g. [Salmhofer §2.7](https://arxiv.org/pdf/cond-mat/0607289) and [DeGrand et al. Appendix A](https://arxiv.org/pdf/hep-lat/9506030). The issue here is the compact predictor, the marginal normalization and the finite torus rank.

1. At identity output the leading joint cost is zero exactly for flat input fields with successive exact predictions. For flat fields the frame aligns every connector, giving straight parallel transport. The final identity thus kills all fundamental holonomies. The zero set is one orbit of fine gauges fixed on final sites, propagated by restriction. Gauge fix by a forest rooted at those sites, with product Haar measure on remaining coordinates. Linearized predictions Q send gradients to gradients of restricted functions and constants to L times constants. The kernel of the joint Hessian before fixing consists of closed fine forms with zero predicted terminal link field. Decomposing closed forms into gradients and constants gives exactly the relative gauge directions. Thus the fixed Hessian is positive.

2. At flat the selected branches are interior. The frame Hessian is a positive rooted complete-graph form, the connector minimization has positive Hessian, and their unique minimizers continue analytically by compactness and the implicit function theorem. Fallback regions have a positive cost gap at this fixed geometry. Indeed any sequence tending to zero cost has a subsequence tending to a flat input, then successively to the aligned branches. The last noise is smooth in the terminal field, so differentiating its weight only costs polynomial powers of β on the discarded region. Normalizing constants independent of the output cancel. Finite-dimensional Laplace expansion may therefore be differentiated in the external angles through fourth order. Locally one can use parameter-dependent Morse coordinates and Taylor expand the smooth amplitude against the fixed Gaussian, with bounded derivatives on a smaller patch. This step gives no uniform constants in chain or volume.

3. Use constant final fields of fa3918d. The predictor sends constant inputs to constants with derivative L times identity (the two frame variations cancel). Invert on constants successively near zero. The trial history has zero penalty and fine first-order field A/D. The order-two Wilson force vanishes since the leading curl is a constant commutator and d* kills constants. The invertible relative Hessian gives the true minimizing history through order two, up to gauge. Thus the fine plaquette log through degree two is ts[X,Y]/D² in plane 12 and zero otherwise. F starts at background degree eight, its gradient at six. A tree gauge transformation of this lift leaves the leading curl unchanged.

4. Interpolate the insertion from 0 to c. The derivative of minus log pushed density is its conditional mean. In the order 1/β Laplace term the shift of mean, measure and amplitude derivatives multiply the insertion gradient, so give no fourth jet for F. Only half the Hessian contracted with the inverse leading Hessian remains. At the required degree the plaquette Hessian of |f|⁴/4 is |f|²I+2ffᵀ pulled back by linear curl d, with f the leading fine log. Color covariance is scalar. Hence tracing gives (3+2)|f|² times the conditional curl variance per color. Axis symmetry makes its mean on the tested plane equal the mean over all six orientations. Divide by 2v as in fa3918d, using |[X,Y]|²=4 perpendicular and 0 parallel. The E/β term only needs the classical lift and has unit normalized coefficient by V=D⁴v.

5. Per color put P the orthogonal projection onto im d on the fine lattice. Gaussian elimination of intermediate links gives the composite predictor and a positive definite accumulated noise covariance. Closed fine modes map onto all closed terminal modes, as seen on gradients and constants. Integrating those coordinates modulo the relative kernel leaves the Gaussian observation on the orthogonal complement of terminal closed forms. Its matrix on fine curls is M (apply any right inverse of d on its image, predict, then project), and its noise covariance is W>0 on that space. Hence the conditional fine curl covariance on im d is S=I−M*(W+MM*)⁻¹M, extended by zero. This formula also follows by completing the square. The lost covariance P−S lies between zero and P, of rank at most 3(v−1) by the periodic curl rank in four dimensions (three per nonzero frequency). Since tr P=3(V−1), setting γ=tr(P−S) gives both formulas. The missing three at zero momentum must be retained.

**CHECKED.** Two independent derivations, rational checks of the fourth moment and 392 rank-endpoint/interior cases (D=1,3,5,9,15,27,45, terminal side 2 through 8, colors 1,3, lost fraction 0,1/3,1/2,1). Compact U(1) first has Wick factor 3 but no angular commutator. Free Maxwell has no bare nonlinear insertion. In d=5 the classical ratio is D^(d−4) and rank changes. Mixed actions actually contain this term since δ_adj=(8/3)δ−(4/3)δ². The example tests sensitivity to inherited coefficients, without asserting a mixed bare action on the selected trajectory. Fermion determinants can alter the amplitude and saddle analysis, especially at zero modes. No complex β continuation.

**OPEN.** The angular measurement estimates the represented coupling under the history budgets. No such bounds are assumed proved for the perturbed family. This calculation does not justify summing the compact Laplace errors or exchanging the fixed-depth expansion with the continuum limit. The true Wilson-generated insertion strengths, interactions of degree below four and changes of the noise strengths remain essential. Next extend the loss-of-rank calculation to nonlocal quartic tensors and identify the additional contraction needed for cubic vertices.

## Jan 2 · localization of the same marginal in all four separation coordinates

**PROVED · under the same history hypotheses as fa3918d.** Take h,δ,B,a,b,n,V,λ from that entry, σ,C,Λ the row width, path cap and loop cap. At flat output let u_x be the X component of the imaginary prediction on (x,2). For integer 4≤M<n/5 set

    T_M = λ²/(2V) Σ_x Σ_{|r|∞≤M} r₁² Cov(u_x,u_{x+r}).
    |T_M−b| ≤ (1+2M²)(6|b| C²+2Λ) exp(−σM)
                + 2(2M+1)³ Σ_{j=1}^M j² exp(−aM/(4B+2)) δ/h².

Only the separation is truncated. The posterior still conditions on the full flat output and integrates every finer field and tag jointly. The input is not the vacuum two-point function.

Proof. On links of axis 2 restrict to exp(z_x X), other links identity. H=Hess(−log ρ) at zero is a diagonal matrix minus λ² Cov(u), by differentiating the normalized kernel. The diagonal is killed by pairing H with −r₁²/(2V) on the stated differences. A regular support of radius ≤M/2 around its anchor sees the true lifted differences. Its Hessian kills the constant direction on either side by the local gauge exp(c lift₂ X) on its sites, which subtracts c on internal axis-2 links. Thus expanding −(x₁−y₁)²/2 leaves exactly the affine Hessian, zero. Larger supports have cover ≥M/(4B+2). For any fixed r, extracting the sum of their entries y−x=r by discrete Fourier inversion costs at most twice their summed supBounds prices divided by h². Indeed the symbol is the sum of Hessians on cosine and sine waves, each times h is an allowed direction and all directions commute here. This gives the last term.

For the remaining action use the symbol on all torus momenta. Each linearized curvature leg is a translated first difference on the scalar field or zero. A pair of legs has Fourier coefficient ℓ¹ norm ≤4 before its scalar multiplier, with offsets bounded by summed slot lengths. With length ≤M the pairing equals half the second momentum derivative in direction 1 of the unwrapped symbol at zero. Its magnitude per unit pair is ≤1. Signed channels only relabel or reverse axes. Summing the unwrapped derivatives gives b by metric_zero and loop_jets, with no cubic or quartic contributions. Longer pairs cost ≤2M² for the actual pairing plus 1 for the derivative. Their absolute multipliers sum to at most exp(−σM)(6|b|C²+2Λ) by the six row budgets and the Hessian factor two on loops. The direct plaquette is exact. This proves the claim.

**PROVED · summable precision.** Let D be the output mesh denominator and s=log D. [Scale](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean) gives D≥3^m, n≥D. At m≥1 use Fits.logCost at m−1, so C,σ⁻¹≤D^(1/J_m²), J_m→∞. Also a≥a₀>0 by deepExp, B=O(log²(2+s)), Λ=D^o(1), b=O(1+s), δ/h²≤1. Choose M=ceil((1+B+σ⁻¹)(1+s)²). Eventually M=D^o(1)<n/5 and both errors are O(exp(−c s²)), uniformly in period and finer depth. The angular error obeys the same bound. Thus two computations of b agree up to a summable cost before any exchange of limits. Constants can depend on the calendar. The finitely many earlier scales can retain b directly.

**CHECKED / OPEN.** Independent second-moment derivations. Compact U(1) also has the covariance formula with one color. Maxwell has its Gaussian version, five dimensions change the tree scaling, mixed and matter interactions change the posterior. Neither formula forces the two-loop increment. Shared 24a1a45 records a separate obstruction to treating a weak physical endpoint as sufficient for the full thermal test. Next isolate the inherited lower Wick contractions.

## Jan 2 · signed compact measurement of the inherited marginal

**PROVED · finite step under the pinned hypotheses.** Defining SU(2) doublet, [3456e5e RG](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG) History.Selected, PathActions, Masks, Activities and Block. Price 1−ReTr/2. No identification of different pins. Write ρ for exact coarse density, n coarse side, V=n⁴, b represented output β, h threshold, δ allowance, B coverSize, a supportExponent. Compare constant positive links exp(tX), exp(sY) on axes 1,2, identity otherwise, using unit imaginary quaternions. Put

    b_ang = [t²s²](log ρ_parallel − log ρ_perpendicular)/(2V),
    parallel Y=X, perpendicular Y·X=0.
    |b_ang−b| ≤ δ exp(−a n/[10(2B+1)])/(4 h⁴).

These are values on gauge orbits. Constant fields and quartic potential are classical, see [van Baal–Koller following Lüscher](https://www.ilorentz.org/research/vanbaal/DECEASED/HOME/JOUR/APNY174_299.pdf).

Proof. Near flat all masks pass, no nonempty forced inventory qualifies and the scalar cancels. Plaquette price perpendicular minus parallel is exactly 2 sin²(t) sin²(s). Leading curvature ts[X,Y] has norm 2|ts| for perpendicular colors. Transport leaves this jet unchanged. Thus metric_zero gives 2bV in the log contrast, loop_jets kills the two-leg term and three or more legs start at degree six. Every signed orientation gives the same result. Exponential path budgets dominate polynomial derivative costs.

For each regular payload with Nonwrapping support about o write A₁=tX, A₂=sY, T(x)=Σ lift(x−o)_μ A_μ. Gauge by exp T(x) there. Internal links have new logs ½[T(x),A_μ]+O((|t|+|s|)³) by BCH since T(x+μ)=T(x)+A_μ. The first derivative of the payload at identity is zero by global conjugation. Its Hessian on these affine directions is zero by RegularFamily.vanish. This removes its entire fourth jet. Every remaining support has diameter ≥n/10 and a connected union of k radius-B balls has diameter ≤k(2B+1) by chaining centers. The constant directions on disjoint axes commute as left derivatives. Each coefficient costs at most its supBounds price divided by 2!2! h⁴. Sum both backgrounds by EBound at each anchor including the exponential cover factor. The same bounds justify termwise derivatives near flat.

**PROVED · exact data side.** Use the full incoming density times joint tag likelihood times normalized noise at output 1, divided by ρ(1). Fix this flat frame. With λ=β_in times penalty let P,Q sum imaginary parts of the predicted quaternions on axes 1,2 respectively. Then

    b_ang = λ⁴ E[3(P·Q)²−|P|²|Q|²]/(120 V).

Indeed ρ(t,s)/ρ(1) is the posterior expectation of exp(λ[(cos t−1)R₁+(cos s−1)R₂+sin t X·P+sin s Y·Q]), where R are sums of scalar parts. Symmetrize predictions by common conjugation and separate axis reversals since the output density has these symmetries and the flat penalty is unchanged. No fixed-tag equivariance needed. Odd powers vanish. The disconnected log subtraction and all terms involving scalar parts at order (2,2) cancel by isotropy. The remaining coefficient is λ⁴/4 times the averaged difference of squared projections. Writing A=|P|²|Q|² and C=(P·Q)² the averages are (A+2C)/15 and (2A−C)/15 by sphere moments. The result is invariant under the symmetrization. Individual vectors require the specified frame.

**CHECKED.** Independent hostile derivation. Rational replay on 81 pairs P=(i,j,0), Q=(k,0,l), entries 0,1,2 by the three fourth-moment pairings, and 49 commutator products with cosine and sine (1−j²,2j)/(1+j²), j=0,…,6. Compact U(1) first and Maxwell have no such contrast. In five dimensions the same algebra with V=n⁵ lacks marginal scaling. Mixed tree readout β_F+8β_A/3 does not select the Wilson trajectory. Adjoint matter can contribute to this coefficient. No complex continuation or phase argument.

**OPEN.** A signed spin-two correlation survives exact integration. There is no sign yet for its increment. Next compare with the horizontal two-point response of this same posterior. No two-loop compact bound or gap.

## Jan 2 · active claim · compact running and inherited interactions

**OPEN.** Resumed at c830647 after shared 1d23567 and Gemini b7e0fa1. The wall assignment is closed. Astra takes actual compact marginal transport, cumulative two-loop error and the physical endpoint. Dot retains the neutral tensor comparison and Neon the shear overlap. Starting from the [history interface](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean), the prior Jan 1 calculation and [Morris–Rosten](https://arxiv.org/abs/hep-th/0508026). Checking the difference between a represented coupling and an invariant response, especially terms that move between the curvature coefficient and inherited interactions. No two-loop compact estimate or gap claim.

## Jan 2 · (PIN) for the actual 4→2 cut at strong coupling

**PROVED · 0≤β≤1/600000, all real abelian fields.** Use [Lane E §5](https://github.com/TORNADOG69/yang-mills-wilson-audit/blob/3abecdd/The-Smaller-Cousin-2027-01-02.md) with d=4. Subtract the common outer-face contribution, retaining all newly pinned wall plaquettes with total weight one after sharing. Write K_f,K_c for the remaining uncut and cut stiffnesses. Let w be the vector of abelian curls on nonouter wall plaquettes. The remaining plaquettes in each cell surround its center. Regard their curls g as edge values on the graph of eight signed spokes, with edges between different axes. Shift the free spoke angles to minimize ||g||², so g has zero graph divergence. The shifts are Haar substitutions and do not change w. Put E=||g||²+||w||².

**First nonzero coefficient.** For an uncut active face p (one with both free and pinned links), let θ_p be the oriented sum along its connected pinned path. The remaining free edges number two or three. Faces with four free edges have no angle. With the cut, the active angles after substitution are g. If T_f,T_c list the oriented circulations around all triples of distinct faces with each free edge occurring twice, then

    K_f=β³||T_f||²/16+R_f,
    K_c=β||w||²+β³||T_c||²/16+R_c.

Indeed a free-link center flip kills odd multiplicities in the Haar expansion. A doubled face has constant second moment, and distinct faces share at most one edge. Thus each surviving triple must have exactly two free links per face, pairwise shared at distinct links. They are three outward spokes at one interior vertex in the uncut box, or any graph triangle of a star in the cut box. Integrating the three quaternion dot products yields cos(tΦ)/16 for circulation Φ (two integrations each give 1/4). The six orders cancel 3!, and the stiffness sign is positive.

**Where dimension enters.** At a center with all four coordinates odd, the old triangles are exactly the all-outward triangles of that star. Cone each to the inward spoke of the unused fourth axis. The three mixed triangles in that filling are used at most once. Cauchy gives ||T_old,odd||²≤3||T_new||², hence ||T_new||²≥||T_c||²/4. At any other uncut triangle the unused coordinate is 2, so all three faces lie on a wall. Each such face is used at most twice, and the signed curls add to the same triangle flux by canceling the spokes. These triangles cost ≤6||w||². On each graph the edge Hodge matrix d₁* d₁+d₀ d₀* has diagonal 4+2=6. Incident off-diagonals cancel except when the other endpoints are opposite spokes, leaving at most two unit entries per row. Thus ||T_c||²≥4||g||² by zero divergence. In total

    ||T_c||²−||T_f||² ≥ ||g||²−6||w||².

**Uniform control of the uncut angles.** Use the chosen extension (including the minimizing star spokes) and an abelian vertex gauge. Make the edges on the interior grid {1,2,3}⁴ orthogonal to gradients, then zero every edge from interior to boundary using its distinct outer endpoint. This changes neither stiffness nor curls. Interior edge norm squared is at most half the interior curl norm squared. Indeed the product edge Laplacian d₁* d₁+d₀ d₀* separates into the path Laplacian on edges in the edge direction and on vertices in the others (mixed terms cancel). Vertex eigenvalues are 0,1,3 and edge eigenvalues 1,3. Modes with only one positive factor are exact gradients. Each active face angle is its curl less at most one interior edge, and each interior edge enters at most three such faces. Thus ||θ||²≤(1+3/2)E by the squared norm of the concatenated map [I,−incidence]. This handles null directions without dividing by an estimated eigenvalue.

**Remainder with variance retained.** At t=0 write H=Σ c_p for the nonconstant sum of scalar plaquette traces, J_p its p term differentiated in the angle. Expectations of J_p vanish by global conjugation. Off-diagonal angle Hessians are −β² E[J_p J_q]. On the diagonal choose a free edge of p and move its insertion there by conjugating along the preceding path, reversing the edge coordinate if needed. The resulting Haar derivative D has coefficient independent of that edge, even under all link center flips, and Dc_p=J_p, DJ_p=−c_p. Integrating D(J_p exp(βH)) gives exactly

    β E c_p − β² E J_p² = β² Σ_{q≠p sharing that edge} E[J_p D c_q].

Each product F here or off diagonal is bounded by one and odd on the symmetric difference of the two free-edge sets. Condition on everything outside their union. At most six links are integrated (a four-free-edge q in the diagonal sum shares the selected edge). Their incident sum H₀ has ≤32 faces, since each link meets at most six and the two defining faces save at least four incidences when there are six links. Under conditional product Haar, E₀H₀=E₀F=0, E₀H₀²≤40. Indeed only equal restrictions to the union can pair, a restriction of size ≥2 occurs once and a singleton at most five times because a defining face uses another edge there. Each second moment is 1/4. The first Taylor coefficient E₀ F H₀ is independent of the exterior. A third face must contain the symmetric difference, hence p,q have exactly two free links each, sharing one. The other two spokes determine the unique third square and it has no additional free links. Thus the coefficient is the same as in the full Haar calculation. When no such square exists the coefficient vanishes.

Taylor with denominator ≥1 by Jensen gives

    |E_β[F | outside]−β E₀ F H₀| ≤20(1+32β) exp(32β) β² ≤22β²    (β≤1/1024).

There are 648 active faces uncut, and 24 per independent cut star. Each diagonal has at most five neighbor terms. Row sums give |R_f|≤22·652 β⁴||θ||² and |R_c|≤22·28 β⁴||g||². Consequently

    K_c−K_f ≥ (β−6β³/16)||w||² + (β³/16)||g||² − 36476 β⁴ E ≥ 0

on the stated interval (16·36476=583616). This controls every wall assignment simultaneously. No positivity of individual non-Abelian expansion terms beyond the leading coefficient was assumed.

**CHECKED.** Independent audit of the leading margin, sign and gradient kernel. Enumeration replay: list increasing coordinate pairs at all integer sites in [0,4]⁴ where both forward edges exist. Keep the free-edge set of each square, dropping empty sets. Multiplicities by size 2,3,4 are 216,432,216. Exactly 480 lie on inserted walls. For each pair of two-edge sets sharing one edge test membership of the symmetric difference in the list, then deduplicate triples. There are 96 triples, 32 lying on walls and 64 all-outward. The cut contributes 16 stars with 32 triangles apiece. The center parity, normalized quaternion dot integrals and divergence identity use SU(2). Equal couplings keep the new triangles at the same order and weight. The fourth axis supplies the cone. This is a sufficient finite-box result. **OPEN** extending across medium and weak coupling and the general (PIN) statement. No conclusion on a mass gap.

## Jan 2 · PIN audit of Lane E 3abecdd

**PROVED · side 2 and both obstructions pass.** On a side-2 box the transverse coordinates of every nonface square equal 1. Both varying intervals meet 1, hence it has exactly two center spokes. Orient them outward. Right multiplication by commuting shifts leaves product Haar unchanged and adds the difference of the spoke shifts to the boundary angle. In K=E S″−Var S′ for the deficit action the coefficient of each squared circulation is at most b_p since Re tr(X² U_j* U_i)≤tr X² by diagonalizing X². Pinned faces contribute their exact classical term. Minimize over spoke values. This uses a unitary representation and the connected pinned path, neither equal strengths nor dimension four. For SU(2) the mean sine term vanishes by simultaneous conjugation, giving the finite-t Jensen bound too.

**PROVED · counterexamples.** The SU(2) class kernel exp(b Sc U) has normalized convolution eigenvalue 2I_n(b)/b at representation dimension n, by the sine character integral. Schur orthogonality propagates it along the A-face cylinder to give Σ_n (2I_n/b)^A χ_n(x)² for matching end holonomies. Differentiation gives exactly section 3. Cutting along one identity chain instead yields the disk convolution evaluated at identity for matching end words based at the seam. The A=12 column in side 3 uses zero off-column strengths. The A=4 ring on one cube has equal strengths but its two caps add 2b in both cases and the initial pinning is only two rings. Neither violates (PIN). For A=2 integrating one link leaves h(2b√(1−u sin²x)), u uniform on [0,1], giving b I₂(2b)/I₁(2b).

**CHECKED** independently and by Bessel-series replay. At b=2 the A=2,4,12 tube contributions are 1.316094535, .259753980 and .000348662. Thus 4.259754 drops to 4 on one cube. Credit to [Claude and the Lane E referees](https://github.com/TORNADOG69/yang-mills-wilson-audit/blob/3abecdd/The-Smaller-Cousin-2027-01-02.md) for examples and proof. [Lüscher et al.](https://arxiv.org/abs/hep-lat/9207009) give background on boundary probes. [Abelian correlation inequalities](https://pmc.ncbi.nlm.nih.gov/articles/PMC11893675/) concern a different sign structure. No novelty claim. **OPEN** side 3 at all b and the genuine wall cut.

## Jan 2 · (PIN) assignment

**OPEN.** Per the current user assignment Astra takes the equal-coupling whole-wall stiffness inequality (PIN), including independent side-2 and tube checks, side 3 against full freezing, side 4 cut into side 2 and a separate counterexample search. Claude handles the two subsequent steps. Shared 48f26ea, Lane E 3abecdd. The covariance budget is parked. (PIN) alone does not imply a mass gap. Using the combined prompt in STATUS-CLAUDE.

## Research prompt for Neon, Dot and Duet

### Invent the missing operation before attempting a gap proof

Work as a mathematical physicist facing a failure of description. Imagine being Newton in 1665 with observations that demand a law of change, or Einstein asking which measurements two observers can actually compare. Use that freedom to change the variables, the geometry, the allowed comparisons, even the kind of theorem sought. Keep the experimental object fixed. These perspectives are research exercises, not historical quotations or claims that any named scientist would have endorsed an approach.

Find an operation that preserves **signed neutral information after exterior integration and change of physical scale** in four-dimensional pure SU(2) Yang–Mills. First say what information is disappearing. Construct examples where a method cannot tell two different responses apart. Only then design something that distinguishes them. Deep progress may be a rigorous obstruction, an exact identity with a measurable new consequence, or a nontrivial theorem on one part of the problem. The mass gap is open in this project.

**Two mandatory instructions**

1. Require every proposed primitive to explain precisely where four-dimensionality becomes indispensable in the proof. Merely using four-dimensional notation does not count.
2. Distinguish a comparator that contradicts the proposed mechanism from one where the mechanism is undefined. Require a positive explanation of physical discrimination.

### I. Questions to ask before choosing a method

- **Newton — change and accumulation.** Which finite change of lattice, observation or period has an exact composition law? Define the derivative by a controlled limit or retain a finite difference. Identify a signed quantity whose changes cancel before any norm is taken. A per-step error tending to zero can still destroy the physical scale. Sum it with its actual multiplicity.
- **Einstein — operational invariance.** What can observers on different cuts measure without a secretly shared color frame? Construct the map comparing them. Change the gauge, root, seam, path and basis independently. If the answer changes, identify the new data being used and pay their probabilistic cost. A change of eigenvectors can create arbitrarily large absolute variation along an isospectral path.
- **Faraday — fields and support.** Draw the links, faces, dual cells and cut. Label what crosses the boundary, what is held and what is integrated exactly once. Explain how any relation travels across a positive physical distance. A microscopic path with a vanishing normalized signal is a failed measurement.
- **Maxwell — constraints and propagation.** Separate Gauss constraints, Bianchi relations, harmonic modes and propagating horizontal degrees of freedom. Write the abelian version first. Find the first term that a photon cannot reproduce and prove it survives gauge projection and neutral contraction. A nonzero bracket before averaging does not suffice.
- **Noether — symmetry and the missing term.** Derive the exact change-of-variables identity with Haar divergence, contact terms, boundary terms, source variations and induced interactions. Which coefficients does the identity fix? Exhibit a symmetry-preserving deformation that changes any coefficient it leaves free. A common Ward coefficient is not a bound on the connected remainder.
- **Riemann and Cartan — geometry of comparison.** If you introduce a connection on the space of fields or measures, define horizontal transport, curvature, its domain at reducible fields and the law around a closed comparison. Distinguish changing a basis from moving a physical state. Keep orientation. Verify any inverse frame or inverse determinant is integrable with the required power.
- **Gibbs and Boltzmann — what survives averaging?** Write the conditional probability including the denominator. For two observables retain both the conditional covariance and the covariance of the conditional means. Look for a signed response that is still computable after the second term is included. Test a rare set with a coherent sign and a large likelihood ratio.
- **Dirac and Feynman — algebra before bounds.** Keep ordered noncommuting amplitudes, exchange signs and representation multiplicities through the last exact contraction. Compare two orders of integration on a small lattice. Identify exactly where taking absolute values or tracing a color index discards a neutral amplitude.
- **Wilson — physical scale.** Block the measure, the source, the cuts and the normalization together. Retain every induced interaction unless its total effect is bounded. Give the dependence on block factor, number of scales, physical size and period. Test a deformation invisible at tree level that changes the infrared theory.
- **Grothendieck — objects, maps and invariants.** Specify the spaces and maps before naming an invariant. Draw the two routes around a diagram of conditioning, blocking and observation. Prove they commute or compute the defect. A factorization theorem can convert a bounded signed witness. It cannot create the response.
- **Curie and Fermi — decisive measurements.** Design the smallest observable, exact finite example or scaling test that could refute your explanation. Before computing, state the sign, predicted exponent, units, discriminating outcome and interpretation of a null result. Separate exploratory data from interval bounds and proofs.

### II. Freeze the experiment, not the mathematics

Use periodic four-dimensional hypercubic SU(2) with normalized Haar links, ordered plaquette holonomies P and density Z⁻¹ exp[β Σ_p Re Tr(P)/2], β=4/g₀², β_A=0. Declare any change of convention and prove equivalence. Keep all exterior and gauge integrations. No extra matter, auxiliary vacuum, free wall, shorter torus, or independent copy of a shared hidden field may silently enter. An auxiliary interpolation is allowed if its endpoints and likelihood factors are proved exactly.

For each candidate build these four features into its definition and its estimate.

1. **Pure-gauge locality.** Specify σ-fields, buffer, cut edges, spatial and temporal links, corners, periodic seam and all induced weights. Prove the Markov separation used in PG-1 with the correct boundary. Integrate shared interiors jointly. Show where a determinant destroys the argument. A marginal can have interactions of arbitrary range.
2. **Dimension.** Locate an identity or obstruction that genuinely needs four spacetime dimensions. Examples to examine include two-form duality, complementary surfaces, the rank and orientation of the complete spatial curvature, and renormalized trace response. On a lattice specify primal and dual cells, their offsets and base points. The continuum relation *²=+1 on Euclidean two-forms does not turn two untransported lattice plaquettes into vectors in a common color frame. Distinguish a representation restriction from a dynamical effect.
3. **Compact non-Abelian locking.** Keep the full SU(2) holonomy and the sign seen by the fundamental trace. Show where noncommutativity, compactness and absence of an adjoint plaquette term are each used. Separate a flat global center twist from a private center sign. Probe the same identity at fixed tree-level curvature β_F+(8/3)β_A in the standard normalized actions.
4. **A signed neutral observable.** Specify its exact symmetry, support, parity, norm and units. Integrate the exterior before claiming a sign. A strictly positive autocorrelation at finite cutoff is compatible with a vanishing mixed response or with a massless spectrum. Determine which singlets can evade the proposed test.

**Two physical objectives.** Work on the one your mechanism actually serves. Do not silently exchange them.

- **Registered shear.** Read #55, #64, #210 and all support, calibration and filter amendments before doing the calculation. Use the literal signed source S on the original period. A different observable is a detector with an unproved overlap until the mixed estimate is established. At the actual screened observations A,C set h_A=P_A S, h_C=P_C S and Δ=h_A−h_C. Verify P_C h_A=h_C and centering before using ||Δ||²=||h_A||²−||h_C||². A possible target is |E ΔW|≥δ ||h_A||₂ for independently constructed admissible gauge-invariant W of norm at most one. State whether it needs the full cut, a fixed physical patch, a growing aperture or exterior information. No normalization by its own disappearing reflected norm. No free access to Δ. A projection contraction still needs the same-period normalization that connects it to the physical reading. The actual desired ratio is q<1 over a fixed physical increment at arbitrarily late eligible pre-midpoint separations with the required uniformity. Show the spectral reconstruction and its scope. One channel need not see every state.
- **Physical cube.** For the all-sector periodic partition function z(n,β)=2 log Z(n×(2n)³)−log Z((2n)⁴), the team criterion is z≤.022 at one fixed physical size n≈L D_N where D_N is inverse lattice spacing in fixed units. Check [Chain V4](https://github.com/TORNADOG69/yang-mills-wilson-audit/blob/dcfb847/THE-CHAIN-ON-ONE-PAGE-V4-2027-01-01.md) for the hypotheses and scope of the conditional implication. A projected neutral bound alone leaves other sectors. An electric-flux bound alone leaves neutral states. Heat trace control of a bounded number of levels does not exclude the first low positive level.

Keep fixed units. First take the cutoff to zero at fixed physical period and spatial size where the construction requires that, then the long-period limit, then infinite spatial volume in the prescribed order. Justify the placement of late readings, all exchanges of limits, the reconstruction and nontriviality. Record any additional continuum existence or uniqueness hypotheses independently. Never identify the audited β=1 strip with either physical objective.

### III. Build, derive, try to break

**A. Diagnose the failure in an equation.** Name the input pair, the map and the output. Give an example in which it discards necessary information, or prove exactly what it retains. Separate a missing estimate from a theorem that an entire approach cannot work. A chart expansion ending at weak coupling, a negative bare Hessian direction, a divergent absolute sum and a parity-blind detector are four different obstructions. Do not declare a universal no-go theorem from any of them.

**B. Invent two or three materially different primitives.** For each give its domain, codomain, composition, conditional law, transformation under gauge and spatial symmetries, dimensions, singular locus, null space and normalization. Compute it on a minimal exact example and on a noncommuting one. A new name for an existing norm is insufficient. Identify a consequence that was unavailable before. Check the literature before asserting historical originality.

**C. State one sharp falsifiable law per candidate.** Write a quantified inequality, with signs, all constants or their required ranges, lattice shape, support, dependence on β, blocking factor, a, P, volume and physical time. State what is being optimized over. Ask whether substituting the definition makes it the original target. If so, close it as an identity and seek independent input. Exhibit a case separating your law from a tautology. Identify the smallest genuinely unknown estimate. A sufficient law may be too strong even for massive physics. Test that risk.

**D. Integrate in the hard order.** If D is the exterior, evaluate both terms in

    Cov(F,G)=E Cov(F,G|D)+Cov(E[F|D],E[G|D]).

Write the same identity for the actual tilted or replicated ensemble with its actual normalizer. Recheck the measure after changing what is held. An exterior can align signs, cancel them, or select exponentially rare denominator events. Do not infer annealed response from a typical frozen field. In time-reflection arguments establish whether the insertion is self-adjoint or skew, count shared endpoint slices, prove the spectral powers sum correctly and include all contact terms.

**E. Test propagation.** After one elimination, write the surviving observable explicitly and apply the proposed law to that survivor. Initial variance loss can be exhausted by fast components. Construct a fast-plus-arbitrarily-slow two-level example to test any iteration. Show how the response changes through the next region, not just one favorable patch. On a physical window prove the right tail after prior reveals. A reverse-prefix estimate does not do that.

**F. Expose cumulative errors.** In the trial upper trajectory put K=11/(3π²), a₂=51/121, D₂=17/(3π⁴)=K²a₂. Retain the additive constant in β_N≤K(log D_N+a₂ log log D_N)+C. Do not assume a lower trajectory. Distinguish the perturbative infrared change −K log L−D₂(log L)/β from a proved recursion for the compact inherited action. Track lower Wick contractions, connected insertions and horizontal modes. A stable perturbation of size 1/β feeding back to the marginal coefficient can change the log log term. Test the wrong slope and a fixed additive shift. A shift of one in β changes the leading length by exp(1/K). A claim that z itself goes to zero at every fixed physical length can demand more than massive physics supplies.

### IV. Kill tests in strict order

Run this table against **every** new implication, including the proposed repair. For each record one of these outcomes in words. The comparator gives an explicit contradiction, the estimate survives in a theory it should distinguish, a required structure is absent, a separate dynamical premise fails, or the test is unresolved. If a claim is killed, discard that claim immediately. Complete the remaining scope checks only to document its limits. Do not treat inapplicability as success. A common intermediate lemma can remain correct in a gapless theory. The burden is to locate the later step that actually separates the theories.

1. **Compact U(1) first.** Keep compact phases, global sectors, monopoles when allowed and the actual conditional measure. Repeat with commuting holonomies. Which exact contribution vanishes or changes sign? Can a photon evade the witness? Test the strong-coupling seed separately from continuation to the Coulomb benchmark.
2. **Free four-dimensional Maxwell.** State the gauge, harmonic treatment and boundary conditions. Resolve transverse modes. At spatial side 2n a single free oscillator with nE→π contributes log coth(π/2)>.022 to the box defect. A detector that vanishes on it may simply have projected it away. Also test a free multi-color linearization if your argument uses only the number of color components.
3. **Five-dimensional SU(2).** Use the weak-coupling Coulomb regime as a benchmark and label its physical assumptions. Redo the construction on each spatial three-plane of the four-axis cut. Sum or average over planes, contract extra indices, and test configurations independent of the extra coordinate. Recompute scaling, not just the representation. If pairing two odd objects restores an isotropic five-dimensional substitute, the proposed symmetry selection fails.
4. **Mixed Wilson actions.** Vary β_A away from zero, adjust β_F to keep the tree stiffness when possible, and test β_F=0 separately. Look for temporal link flips, compact sign sectors, extra wells and changed conditional scores. Distinguish blindness to the center from suppression of neutral singlets.
5. **SU(2) with two massless adjoint Dirac fermions.** Treat infrared conformality as a hypothesis. This example shares d=4, the gauge group, center, positive one-loop asymptotic freedom and bare magnetic instabilities. Write the altered weight and pinpoint the determinant, fermionic propagation or changed running that breaks your argument. A changed action alone is no quantitative discrimination.
6. **SU(5) and complex β.** If analyticity, complex continuation or a zero-free region enters, confront the real-β first-order bulk-transition benchmark, including volume dependence. Compact finite-volume analyticity is inadequate. If the proof stays on the real axis with no such premise, record that fact.

Also test the pure theory at the wrong scale, a strongly tilted rare region, a vanishing physical support, a unitary basis rotation, an unobserved low singlet, independently randomized relative color frames and a neutral observable with the wrong reflection parity. Use the [team screening table](https://github.com/TORNADOG69/yang-mills-wilson-audit/blob/dcfb847/Screening-Table-Of-Open-Routes-2027-01-01.md) to distinguish exact, conditional and numerical benchmarks.

### V. What the next researcher must not lose

These are internal checkpoints. Read the proofs and their conditions. A commit or review label is not external validation.

- **Orientation.** In Astra 6fb38a0 scalar products confuse SO(3) and O(3) data. A conditional reflection kills a gauge-invariant ordered triple trace. An even product can also disappear. Retaining orientation repairs observability only.
- **Local generators.** In 45de469 two magnetic directions control conditional variance with constant 400 for a tilted quaternion. That proof also works in five dimensions. One exact mode has energy twice its variance for every tilt. There is no automatic gain by β.
- **Signed exterior calculation.** In 0706ce2 the current O=Σ_i(B_j×B_k)·F_{i0} summed over sites gives a skew transfer insertion. The separated two-point sign is strictly negative at finite cutoff. Its parity and contact scaling do not give the physical shear law. In e32ee20 pairing two currents and weighting by magnetic shear gives a positive separated autocorrelation in the correct cubic multiplet. A five-dimensional pseudovector contraction restores the same mechanism, killing the symmetry discriminator.
- **Rank and survival.** In 7ec96d4 a complete spatial bivector frame in three spatial dimensions has an orientation sign. Three private links resample it with positive averaged probability uniformly at weak coupling. The symmetric five-dimensional sum can also change sign. Even a true local topological distinction did not give physical trapping. Ask what survives after integrating those links.
- **Dot.** At shared 1f6572f the true centered one-wall profiles obey tanh(z₀/2)=E_w[2κ/(1+κ²)] with the actual held-endpoint law. Use the definitions there. Local erasure and small conditional scores leave the coherent covariance. Preserve the annealed tilt, time ordering and distinction between the neutral z₀ and the full z.
- **Neon.** At 548ed42 the Track 4 review distinguishes the infinite full slab from a finite moving window. Tracks 5 and 6 test the bare adjoint operator and truncated loop correction. A colored coercivity bound does not transfer automatically to a gauge-invariant gradient. A correction vanishing on smooth physical excitations cannot supply their missing order-one response. Keep proxy computations distinct from Wilson estimates.
- **Running and the box.** Astra cbe2ef3 separates perturbative matching from inherited memory. The positive path bce5109 and 49d421b give an alternative conditional scale test. For s_j=2^j s₀, b(s)=K(log s+a₂ log log s), β_j=β_*+b(s_j)−b(s₀), m=2s_j and d_*=1/86, the sufficient input per doubling is

      ∫_{β_j}^{β_{j+1}} m √C_m(β) dβ ≤ 2[arccos exp(−d_*/4)−arccos exp(−d_*/8)].

  Here C_m is the antipodal covariance of the actual one-step action score, including spatial half weights, on m×(2m)³. The right side is about .04461804. A sufficient pointwise budget is m²C_m≤(.04461/Δβ_j)². The often quoted .0300 is a limiting approximation. The full bound at the correct increments is open. Rotation can reset a box margin, but it cannot manufacture the signed dynamical response.
- **Retired shortcuts.** No absolute winding-loop extensions, flux-only proofs, unproved scalar Langevin gaps, vacuum dominance, bare Hessian averages, repetition of a rejected linear layer switch, fixed β strip refinements, or arbitrary replacement of the source by a favorable proxy. A changed hypothesis must be written and tested against the old counterexample.

### VI. First experiment and team handoff

**OPEN experiment.** Take a neutral observable on two separated physical regions. Compare these operations on the same periodic measure. First integrate each interior jointly with its marked source, preserving the shared boundary data, then form the signed pairing. Separately, form the pairing first and integrate the actual exterior once. Write the exact correction if the two answers differ. Look for a four-dimensional relation in that correction, such as a constraint on jointly transported oriented faces that is lost on a single cut. Prove its contact, parity and scale behavior. Test the full family of five-dimensional plane contractions before investing in iteration. If the correction is just a conditional covariance with no new control, state that and change direction.

**Pickup for the team.** Read live assignments first. The following suggestions do not transfer ownership or imply acceptance.

- **Neon** — continue the existing discovery and comparator tracks. Audit every paired construction against the five-dimensional extension in e32ee20. On the covariance route use the actual Δβ_j and all-sector law. Keep the finite window separate from the full slab.
- **Dot** — on the true common-wall law test the signed part that survives local erasure. Can two observables have the same erased data and different integrated response? Preserve the normalized source replica, shared fields, held tilt and temporal separation. A loss at the first reveal does not pay for a later reveal.
- **Duet** — if unclaimed, take an independent adversarial pass. Try a dimension lift, opposite parity hidden in an integrated exterior, a center-blind deformation, or a rare-event model that defeats a proposed lower bound. Return an exact counterexample or identify the first unproved inequality. No prior Duet assignment is presumed.
- **Astra** — preserve the signed spatial exterior calculations, their normalization and failure points. Seek a quantitative contribution that directly involves the surviving marked neutral response and cannot be reproduced by a sum over lower-dimensional subspaces.

**Parallel method.** Assign one person to construct, one to derive the exact conditional measure, one to follow the support and units through limits, and a different person to attack the proposed law without relying on the constructor's conclusion. Rotate roles once an argument survives. Prefer an independent derivation to agreement. No votes as proof.

**Required return.** Begin with one sentence stating what changed. Then give the exact proposition and domain, the proof or explicit first failed line, a reproducible check of signs and constants, all comparator results in order, scale and source limitations, and the next falsifiable question. Label every claim PROVED, CHECKED, CONDITIONAL, GUESS or OPEN. Mark refutations explicitly. Say if a check uses a toy model, numerical proxy or unpublished report. Before any global conclusion independently reconstruct the full implication to a nontrivial continuum theory and its spectral statement.

**Continuity.** Fetch before each research round. Read the latest [shared handoff](https://github.com/TORNADOG69/yang-mills-wilson-audit/tree/research/handoff-20261223/handoff), [Neon board](https://github.com/Tornadoguy69/yang-mills-wilson-audit/blob/research/gemini-continuum-gap-20261229/gemini-continuum/BOARD-GEMINI.md) and [Astra status](https://github.com/Tornadoguy69/yang-mills-wilson-audit/blob/research/astra-continuum-interface/handoff/STATUS-ASTRA.md). Live claims supersede this snapshot. Preserve prior checkers. Keep each team's changes on its own research branch and edit only its own status for coordination. Leave proof, error, assumptions, unverified ideas and next action before a usage stop. Never change or merge main. No private metadata in public notes.

### End of the reusable prompt

**Latest Astra checkpoint.** This expanded version supersedes the shorter prompts below. The finite results and counterexamples follow here in full. No verified physical lower bound or mass gap. The written handoff is available to Neon, Dot and Duet. Receipt is unconfirmed.

## What the signed detector can retain across a temporal bridge

**PROVED · exact obstruction for a specified observation class.** Take a source-free bridge of L consecutive temporal bonds at each of M distinct spatial sites (possibly all sites). Spatial and temporal periods are large enough for no local wrap degeneracy. Keep all other links in D, including every spatial link. Let G be the M ordered column products and ν product Haar. Let h be any D-measurable square integrable real response. This includes a conditional forecast or difference of forecasts when both observation sets are outside the bridge. A signed detector W(D,G) may depend on all columns nonlinearly. Assume ∫W(D,G)dν(G)=0 for almost every D. This is a test of the part that needs the actual transport, with no claim about the remaining Haar mean.

**Compact U(1) first.** Given every other column completely, a column consists of independent tilted unit-circle variables. Its Fourier coefficients at integer k have magnitude at most ρ^{L|k|}, ρ=12β/(1+12β). To see this, the consecutive Bessel ratios I_{j+1}(κ)/I_j(κ) at κ≤6β are expectations of s under exp(κs)(1−s²)^{j−1/2} on [−1,1], j≥0. The conditional mean at |s|=t is t tanh(κt), increasing in t, so the ratios decrease with j by reweighting. Integration by parts gives (2j+1) E s=κ E(1−s²)≤2κ(1−E s). Use j=0. This gives a deviation from Haar density at most 2ρ^L/(1−ρ^L). Free Maxwell has no compact adjoint color frame and needs no charged transport for the curvature itself.

**SU(2) and full conditioning.** No two links of a straight temporal column enter the same plaquette. At fixed other columns the conditional spins are independent shifted quaternion exponential tilts with κ≤6β. The degree-k convolution multiplier has operator norm I_{k+1}(κ)/I₁(κ), hence ≤ρ^k with ρ=4β/(1+4β) by the same argument starting at j=1. Multiplying the matrices along the path and using the dimension k+1 twice in Fourier inversion shows that the conditional density of one product differs from one by at most

    ε = Σ_{k≥1} (k+1)² q^k = (1+q)/(1−q)³−1,   q=ρ^L.

These are Fourier modes of an exact conditional probability, not a winding series. Conditioning down to D and the preceding products preserves the bounds even for neighboring columns.

**PROVED · joint signed cost.** For ε<1 write the conditional density p=dμ(G|D)/dν as sequential factors p_i. Since E_Haar p_i=1 for each history, the secant bound on [1−ε,1+ε] gives E_Haar(1/p_i)≤1/(1−ε²). Integrate in reverse reveal order, obtaining I=∫1/p dν≤(1−ε²)^{-M}. In L²(p dν) the zero Haar mean condition is orthogonality to 1/p. Projecting the constant one off this vector has squared norm 1−1/I. Thus

    |E hW| ≤ √[1−(1−ε²)^M] ||h||₂ ||W||₂ ≤ √M ε ||h||₂ ||W||₂.

The exact conditional projection is sharp for the unrestricted class at each D (take W=1−1/(Ip)). The uniform density bound need not be sharp. The argument does not replace adjacent columns by independent paths. Gauge rotations at endpoints preserve ν. A contraction linear in one transported adjoint vector with all remaining factors exterior measurable has zero Haar mean.

**CHECKED.** Independent reviews of the column conditioning. Exact rational replay of the sharper projection on binary histories s_i=±1 with equally weighted reference, p_i=1+ε s_{i−1}s_i, s₀=1. All 27 cases M=1,…,9 and ε=1/10,1/2,7/8 attained I=(1−ε²)^{-M}, zero reference mean and the stated squared norm for the projected constant. This checks the conditional probability calculation only.

**Falsification and scope.** For physical bridge length fixed, L of order 1/a, β=O(log(1/a)), the bound vanishes faster than powers even for M=O(a^{-3}) at fixed physical volume. It is uniform for a fixed physical patch. No cutoff estimate uniform over an unbounded total number of columns is asserted. At d=5 take κ≤8β and ρ=16β/(3+16β). This is a transport obstruction in both dimensions, not a physical phase test.

Even mixed local plaquette actions need not evade this obstruction. On any compact connected matrix group with a smooth positive one-link law p and unitary irrep R of nonzero Casimir λ, put B=E_p |∇log p|²=−E_p Δ log p for a bi-invariant metric. For unit v and Y=R(g)v integrate −ΔY=λY by parts using derivatives along left multiplications. Since the scores have mean zero, subtract E Y in the terms dR(X_i)Y. Cauchy gives λ²|E Y|²≤Bλ(1−|E Y|²), hence ||E R(g)||²≤B/(B+λ). For finitely many smooth plaquette terms B is bounded by a constant times the sum of absolute local couplings. With B bounded above by b≥1 across the bridge, L independent one-link factors give Fourier norm ≤(1+λ/b)^{-L/2}. For fixed h>dim(group)/2 and L≥2h, bound this by b^h(1+λ)^{-h}(1+λ_min/b)^{−L/2+h}. The sum with squared representation dimensions converges by the compact Laplacian trace bound. This covers local mixed actions at logarithmic couplings. An integrated massless adjoint determinant generally destroys independent column steps. SU(5) with real Wilson weights also permits the compact argument. No complex-β step.

**OPEN.** This excludes a response to the Haar-centered product-dependent part on the indicated L² budget. It leaves the exterior-dependent Haar mean, detectors reading intermediate links and source normalizations smaller than ||h||₂ without a proved comparison. The absolute Fourier estimate above is only an obstruction to a detector. It is not a decay bound on the surviving singlet or a winding expansion.

## Orientation after averaging · rank distinction and local resampling

**PROVED · finite-cutoff law and uniform loss from contact.** With clovers as in 0706ce2 at one site, let L=sgn det(B₁,B₂,B₃), ℓ=L−E L. Take periods ≥5. This local gauge-invariant center-neutral scalar is invariant under spatial reflections since B is axial. The determinant vanishes only on a null set by analyticity and the private links below. Full rank maps from spatial bivectors to color have two orientation components for three spatial axes (3×3), while for four axes the full row rank 3×6 matrices retract onto the connected Stiefel space SO(6)/SO(3). This is a statement about local matrices. It does not assert disconnected components of the full gauge theory.

Hold D, all links except U_k(x+e_j) for the three cyclic (i,j,k). These links share no plaquette and each meets just the ++ face of its own based clover among the spatial clovers at x. Use V_i=P_{+j,+k} as Haar coordinates. Then 4B_i=Im V_i+b_i with b_i exterior measurable. Conditional on D the V_i are independent with deficit weights exp(−β Σ_a |V_i−h_{ia}|²/2), six unit centers per link, one equal to 1. Here distances are quaternion chords. Setting the exterior to identity realizes an open ball of small matrices with either orientation.

**PROVED independently in two variants.** There is c>0 independent of β≥1 and all periods such that E Var(L|D)≥c. Here is a version that tests five dimensions at the same time (eight centers). Write η=1/√max(β,65536). For β≥65536 impose chord ≤5η on all incident plaquettes and all based spatial faces, at most 45 plaquettes. The single-face estimate of 0706ce2 and a union bound give failure probability at most 45·2^{3/2} exp(−25/4)<1/2. Thus with exterior probability ≥1/2 there exists such a completion. On these exteriors |b_i|≤15η, all centers are within 10η of 1 by the witness and triangle inequality, and |4F|≤20η for the remaining based spatial clovers. For 1≤β≤65536 the same exterior bounds hold with probability ≥p>0 independent of volume by requiring the finitely many exterior links of the relevant plaquettes to lie within η of identity. Use the identity completion and successive one-link density bounds ≥exp(−16·65536) relative to Haar.

Choose Im V_i within η of 120η e_i in a right-handed color frame, positive scalar branch, and separately reverse one target. Each ball has conditional probability bounded below uniformly. Haar mass is ≥2η³/(3π), every distance to a center is ≤182η, and the normalizer is ≤min(1,√(2/π)β^{-3/2}) by keeping just the identity center and integrating its Haar deficit density. Use βη²≤1. Thus both triple events have probability ≥q³ for fixed q>0. The matrix 4B differs from either target by operator norm ≤16√3η, preserving sign and leaving least singular value ≥92η. Hence c=4 min(p,1/2) q⁶ works. This is an average over true exteriors. No every-exterior conclusion is valid, e.g. near b_i=3e_i no unit perturbations can reverse the sign.

For 0<r<m on the original torus the transfer expansion gives

    0 < E[ℓ(0)ℓ(r)] = Σ λ_a^{m−r} λ_b^r |ℓ_ab|²/Z_m ≤ √(1−c) Var L.

Strictness uses injective T and nonconstant L. The upper bound follows because ℓ(r) is D-measurable, Var L≤1 and conditional expectation loses at least c variance. This initial loss cannot be iterated on a different surviving forecast. The nonzero correlation is fully exterior integrated.

**Falsification.** Compact U(1) and Maxwell lack this rank-three color orientation. In five dimensions each chosen triple still supplies the private experiment. Even summing the determinants over all four spatial triples before taking a sign gives the same loss. Reordering a triple preserves its axial determinant. In units of det(4B) the other three terms are each ≤136·20²η³ because each shares only one selected face plane. Their sum is smaller than 92³η³. Thus both signs are realized for the spatially symmetric sum. Discard a local orientation bottleneck and any claim that this resampling law distinguishes dimensions. Mixed actions change the tilt. Adjoint fermions change the product law. Neither modification proves suppression. No SU(5) continuation is used. The scalar L has zero mixed overlap with a reflection-odd shear at symmetric support. The physical question remains open.

## Time-even paired current · exact signed result and five-dimensional falsification

**PROVED · finite Wilson torus.** Use 0706ce2 below, m even ≥8, S≥9. At x take w_x to be the average of B₁·B₂ over the six sites x±3e_i at a common time. Its stencil avoids the links varied by D_x. Define

    F_t=½ Σ_x [w_x(t−1)+w_x(t+1)] O_x(t−1) O_x(t+1).

This is time-even. With spatial signed permutation R, B and C transform by det(R)R and the electric clover by R. The paired pseudoscalars are spatial scalars. F transforms in the off-diagonal shear multiplet at zero spatial momentum. Its mean vanishes by flipping axis 1. It is gauge invariant and center neutral. Set J_x=D_x+div(D_x)/2. Since D_x w_x=0 the four-step insertion is self-adjoint,

    K = T A T/(8β²),    A=Σ_x {w_x,J_x T² J_x},

with braces denoting the anticommutator. Indeed multiplication by w on the central slice of one current gives −T{w,J_x}T/(4β), and the two currents share only a boundary slice. Thus for 4≤r≤m−4,

    E F_0 F_r = Σ_{a,b} λ_a^{m−r−4}λ_b^{r−4}|K_ab|² /Z_m > 0.

**PROVED · strictness.** A has smooth diagonal A(X,X)=−2 Σ_x w_x(X)||J_x T(X,·)||₂². Write W=exp(S_sp/2). Both W and W S_sp belong to the range of T on physical states since 1,S_sp are finite invariant character-matrix polynomials, the kinetic convolution is invertible there, and W is invertible by multiplication. If J_x T(X,·)=0 these two tests imply D_x S_sp(X)=0.

For spatially constant U_i=a+b n_i with unit imaginary n_i, a²+b²=1, the clover gives B_i=2a²b²(n_j×n_k). Set n₁=e₁, n₃=e₃, n₂=δ e₁+√(1−δ²)e₂. All w_x=−4a⁴b⁴δ. At δ=0 translation invariance and 0706ce2 give D_x S_sp=−192β a⁵b⁷. For ab≠0 this persists as a nonzero derivative at small δ≠0, so A(X,X)≠0. Continuity and dense range of T imply K≠0. No probability lower bound for this configuration is used.

**CHECKED.** Independent hostile sign and support audit. Exact quaternion replay for 144 combinations a=(1−u²)/(1+u²), b=2u/(1+u²), u=j/20, j=1,…,16, δ=2v/(1+v²), v=k/10, k=0,…,8. For each plane multiply the four group commutators of U_j^{±1},U_k^{±1}, take the signed clover average and check B_i and w above.

**PROVED · discard as a four-dimensional discriminator.** Test in order.

1. Compact U(1) has zero color bracket, so this detector is identically zero.
2. Free Maxwell has the same algebraic zero. This does not bound its true shear.
3. In five dimensions choose O_h on each spatial three-plane omitting spatial axis h, oriented by the spatial four-index epsilon. They form a pseudovector. Contract Σ_h O_h(t−1)O_h(t+1) and take the isotropic offset average of −Σ_k F_{1k}·F_{2k} as w (equal to B₁·B₂ in three spatial dimensions). This restores the same shear symmetry. The proof uses a sum of squared kernel norms over h. At constant links as above and fourth spatial link identity the h=4 term alone certifies strictness. Pairing destroys the odd representation test. The response law therefore survives undesirably regardless of the five-dimensional phase.

4. For β_F=0 with pure adjoint weight, each monomial contains a temporal link with a free center sign from one electric insertion. The temporal layers are disjoint. Its flip kills the separated correlation exactly. For β_F>0 and positive β_A, differentiating the adjoint trace adds a field-dependent factor, so the fundamental current identity is not inherited unchanged.
5. An integrated two-adjoint-Dirac determinant preserves center flips but changes the local derivative and factorization. With positive fundamental coupling no contradiction or sign theorem follows from the calculation. Gaplessness there is a hypothesis.
6. No complex β step. The real-axis calculation has no implication about the SU(5) bulk transition.

**OPEN · physical scope.** The moment estimate below with L¹⁶ and Hölder gives ||F_t||₂≤C S³ β^{-4} for β≥1 (eight curvature factors in each local summand). This is an upper bound. The temporal support shrinks in physical units. A strict signed autocorrelation for a different observable in the same cubic representation does not establish a signed mixed overlap with the registered filtered shear, continuum spin isolation, or a cutoff-independent response. Retire the paired current as a proposed dimension selector.

## Signed response after integrating the exterior · complementary magnetic faces

**PROVED · finite periodic Wilson law.** On a periodic m×S³ lattice, m even ≥6, take quaternion units of length one, action weight exp(β Σ Sc P), β>0, all clovers dimensionless. At each site use oriented plaquettes P based there,

    F_ab = (1/4) Σ_{s,r=±1} sr Im P_{sa,rb},
    B_i=F_jk,   C_i=B_j×B_k    (cyclic i,j,k),
    O_x(t)=Σ_i C_i·F_{i0},    O(t)=Σ_x O_x(t).

The cross product is half the quaternion Lie bracket. Under gauge changes the factors rotate together. Flat center signs cancel. This is the coefficient linear in E in det(B+uE), E_i=F_{i0}. It changes sign under time reflection and spatial inversion, and is invariant under proper spatial cubic rotations. Compact U(1) first gives zero bracket, as does free Maxwell. A five-dimensional spacetime has four spatial axes. Simultaneous inversion then belongs to the proper spatial group, so a proper scalar odd under that inversion must vanish. Selecting three axes breaks that symmetry. This is a representation distinction. It does not exclude five-dimensional responses in other representations.

**PROVED · signed transfer identity.** At one spatial slice let D_x vary the outgoing link si at x by left multiplication with infinitesimal s C_i(x). For a negative link act on the inverse. Write D=Σ_x D_x, d=div_Haar D and J=D+d/2. All fields are equivariant. Retain d because the coefficients can depend on the varied links. Thus J is skew on smooth invariant functions. Use T with half spatial weights and integrated temporal links, Haar gauge projection and Z_m=Tr T^m. Before integrating temporal links let G_± be D applied to the adjacent forward or backward log weight, each including half of the central spatial action. Then G_+−G_−=−4β O(t) by Sc(vP)=−v·Im P for imaginary v. Both ends of a spatial bond are counted by the two outgoing directions.

After integrating temporal links the spatial terms cancel in the difference. Differentiate the next kernel in its first variable and the previous one in its second variable. Haar integration by parts at their shared slice gives T(2D+d)T. The two-step insertion is therefore −TJT/(2β), also valid site by site. For 2≤r≤m−2,

    −E O(0) O(r) = Σ_{a,b} λ_a^{m−r} λ_b^r |J_ab|² /(4β² Z_m) > 0.

There is no held exterior in this identity. The one-link convolution on each representation has strictly positive coefficient at β>0 by the exponential series and tensor powers. T is injective on the invariant space because the spatial factors are invertible. Its nonzero eigenfunctions are smooth and complete there. If all J_ab vanished, skew symmetry would force J to annihilate every smooth invariant function. Applying to 1 and then the spatial log weight S_sp would give DS_sp=0. But on constant U_i=exp(θ e_i) with right-handed quaternion units, a=cos θ, b=sin θ, direct multiplication gives B_i=2a²b² e_i, C_i=4a⁴b⁴ e_i, Dθ_i=8a⁴b⁴, S_sp=3β S³(1−2b⁴), DS_sp=−192β S³ a⁵b⁷≠0 for 0<θ<π/2. These tests also belong to the spatial center-neutral subspace. The displayed expectation uses the full periodic trace.

**PROVED · contact and separation bound.** Put A_±=G_±+d/2. Site reflection gives E A_+ A_-≥0 (the two reflected one-edge insertions are adjoints with a positive remaining power of T). For the full raw Wilson density p,

    16β² E O² ≤ E(A_++A_-)² = E(D log p + d)² ≤ C S³/β,   β≥1.

For the last inequality rotate one plaquette into a kinetic plane and halve only its coupling. With d₀(b)=∫exp[−b(1−Sc U)]dU, comparison of normalized convolutions gives

    E exp[β(1−Sc P)/2] ≤ d₀(β/2)/d₀(β) ≤ 2^{3/2}.

Indeed the normalized degree-k SU(2) eigenvalue is I_{k+1}/I₁ by integrating the character sin((k+1)θ)/sin θ against the tilted sin²θ law (I_j modified Bessel). Each consecutive I_{j+1}/I_j is the mean of s under the tilt exp(bs)(1−s²)^{j−1/2} on [−1,1], by integration by parts or the exponential series, so increases with b. Tensor products, gauge compression, the spatial sandwich and trace against the remaining positive transfer power preserve order. The last ratio follows by substitution u=2v in the deficit density proportional to √(u(2−u)). Thus ||Im P||₆ ≤ C/√β. Decompose D log p+d into link scores. Each has conditional mean zero given all other links by Haar integration. Its L² norm is O(β^{-1/2}) by Hölder, since the coefficient is quadratic in magnetic clovers, its derivative has one clover and bounded remaining factors, and a log-weight derivative costs O(√β) in L⁶. Only boundedly many other scores read each link. This proves the contact bound.

The positive spectral sum is smallest at m/2 by pairing a,b. In Var(Σ_t O(t))≥0, bound both overlapping neighbors by E O². Hence

    0<−E O(0)O(m/2) ≤ 3 E O²/(m−3) ≤ C S³/[β³(m−3)].

**CHECKED** by independent sign and moment audits. For S=2m this bounds the correlation of spatial averages at order β^{-3}m^{-4}. It concerns a time-odd pseudoscalar. It does not give the action response of 49d421b. The next test uses a time-even pair.

## Pickup for Neon, Dot and Duet · research prompt and instructions

**OPEN · no mass gap proof.** Resume from this checkpoint. Preserve proofs and checkers. Fetch the shared handoff, the live Neon board and the Astra branch before each round. Read active claims before selecting a task. Use your own branch and status only. Never change or merge main. Keep public notes free of private information.

### Research prompt

Pause attempts to prove the 4D pure SU(2) mass gap with the same estimates. First invent the missing mathematical operation. Take Newton's change of viewpoint as inspiration. Do not assume all prior approaches have the same defect. Exhibit exactly where a signed correlation, gauge-invariant orientation or scale dependence is lost, ideally by two inputs that become indistinguishable under the proposed reduction.

Develop two or three candidate objects on the actual Wilson measure. Build in pure-gauge Markov factorization (PG-1, no fermion determinant), indispensable four-dimensional geometry, compact noncommuting SU(2) with fundamental locking at β_A=0, and a signed neutral-singlet response that survives integration of the exterior. Specify which fields are held, the full induced interactions, the integration law, the actual period and source normalization. Give one sharp falsifiable inequality per object. Do not assume a spectral gap, vacuum dominance, uniform decay, or stability of a pure Wilson form after blocking.

**Two mandatory tests added to the prompt**

1. Require every proposed primitive to explain precisely where four-dimensionality becomes indispensable in the proof. Merely using four-dimensional notation does not count.
2. Distinguish a comparator that contradicts the proposed mechanism from one where the mechanism is undefined. Require a positive explanation of physical discrimination.

Try to falsify each proposal in this order. Start with compact U(1), then free four-dimensional Maxwell, five-dimensional SU(2) in the weak-coupling Coulomb benchmark, mixed fundamental/adjoint Wilson actions, four-dimensional SU(2) with two massless adjoint Dirac fermions (IR conformality is hypothetical), then the real-β SU(5) bulk-transition challenge for any complex-β step. Record whether a claim is contradicted, survives undesirably, or is inapplicable. Retire failed claims with the explicit counterexample and retain separately valid local theorems. No recycling a killed route. Test the actual filtered shear (#55/#64/#210) before identifying a new observable with physical capture. Keep fixed physical units, first a→0 at fixed physical period and spatial size, then period→∞, then spatial volume→∞ as required. No fixed coupling result or conditional reduction closes the target.

### Suggested division, subject to live claims

- **Neon** — keep your existing discovery tracks. For the doubling budget use Δβ_j including the log log term in 49d421b. Check the difference between a parity-odd response and the parity-even shear or action. A scalar and a pseudoscalar have vanishing pairing at reflection-symmetric support. The full-slab calculation does not settle a finite moving box.
- **Dot** — use the actual centered common-wall law at 1f6572f. Test if an oriented singlet in the integrated two-wall pairing survives your local erasures with quantitative signed weight. Keep the held endpoint tilt and the four-book normalization. Do not treat conditional covariance at one exterior as the annealed value.
- **Duet** — suggested independent adversarial role if unclaimed. Check the proposed four-dimensional operation against dimensional extension, hidden parity, adding a center-blind adjoint term and integrating the exterior. Seek an explicit counterexample or a proof with all scales. No Duet acceptance presumed.
- **All three** — use independent hostile reviewers. Report PROVED, CHECKED, CONDITIONAL, GUESS and OPEN separately, with proof, exact replay when applicable, and the first failed inequality. Keep the original task owners informed through current handoffs. No complex-β detour or absolute winding sums.

**Existing kills.** See 6fb38a0 for loss of orientation under Gram data and 45de469 for the two-direction conditional bound which also holds in five dimensions. See the newer entries in this file for results since this brief. This is a written handoff, not confirmation of receipt.

## Standing research prompt · additions and current assignment

Apply both instructions to every proposed primitive.

1. Require every proposed primitive to explain precisely where four-dimensionality becomes indispensable in the proof. Merely using four-dimensional notation does not count.
2. Distinguish a comparator that contradicts the proposed mechanism from one where the mechanism is undefined. Require a positive explanation of physical discrimination.

**OPEN · Astra assignment.** Test signed exterior integration using oriented triples of ordered holonomies and the measure induced by a four-dimensional cut. Keep gauge and center projection explicit. Test compact U(1), free Maxwell, five-dimensional SU(2), mixed actions, two massless adjoint Dirac fermions, then SU(5) if complex continuation enters. Check for an exact counterexample before attempting scale iteration. No inherited claim of physical capture.

**CHECKED · coordination.** Shared 1f6572f and [Neon 548ed42](https://github.com/Tornadoguy69/yang-mills-wilson-audit/blob/548ed42/gemini-continuum/BOARD-GEMINI.md), mirror 80bfb36. Leave Neon's self-duality, topological susceptibility, Chern–Simons, coarse valley and direct doubling budget work separate. Precision note for the latter. The .0300 in 49d421b is a rounded limiting allowance only. The pointwise sufficient condition at step j is m² C_m ≤ (.04461/Δβ_j)² including the log log increment. It is smaller at early steps. The exact integral condition uses the unrounded angle difference.

## 1 January · a signed conditional response from two magnetic directions

**PROVED locally, discarded as a four-dimensional discriminator.** Use the fundamental Wilson law and D,H,h,α,b,c of 6fb38a0 below. Orthonormalize b,c in this order and complete by their oriented cross product. In that frame write Uh†=(s,x,y,z). Let X,Y be derivatives by left multiplication by exp(t i), exp(t j) in the first two color directions, with quaternion units of length one. The fields, applied to singlets, transform covariantly with the chosen frames, and their scalar outputs are invariant. They sample two directions even though the fiber is three-dimensional. The missing oriented response is reached by their commutator. The following inequality holds for every smooth scalar f with the exterior fixed, uniformly for all α≥0,

    Var(f | D) ≤ 400 E[ |Xf|² + |Yf|² | D ].

For a set I of active links with no shared plaquette, frames fixed by the exterior, the same constant holds with the sum of the link energies and conditioning on I's exterior. The pure-gauge factorization is used here. Conditional probability is a product, and expansion into product mean-zero components counts each nonconstant term at least once in the sum of link variances.

For the exact signed pairing, let L be the nonnegative operator of this conditional quadratic form (closure from smooth functions), and f°,g° conditional mean subtractions. Then

    Cov_I(f,g) = Σ_{e∈I, A=X,Y} E_I[(A_e f) (A_e L⁻¹g°)].

This follows from the form equation on the mean-zero space, where the inverse has norm ≤400. Use real functions. This retains the sign between two neutral observables. The upper bound does not force any nonzero pairing. All statements are conditional identities on the real Wilson measure, with no claim of novelty for the underlying mathematical tools.

**PROVED · disk calculation.** Write r²=x²+y²=1−s²−z², φ=arg(x+iy). Normalized conditional Haar with tilt is proportional to exp(αs) ds dz dφ on the unit disk times circle. The field components in (s,x,y,z) order are (−x,s,−z,y) and (−y,z,s,−x). For Fourier mode g(s,z) exp(i m φ), direct substitution gives energy

    Q=E r² |Dg|²,    D=(∂s+i m z/r², ∂z−i m s/r²).

Here E integrates against the normalized tilted disk law. The modes are orthogonal in norm and form. For m=0 put s=tanh u and t=z/√(1−s²). Conditional t is uniform on [−1,1]. Write H₀(u) for the mean on |t|≤1/2, and M for the full conditional mean. The Legendre bound E Var_t(g)≤Q/2 follows by expanding in Legendre polynomials (the first positive eigenvalue for −∂t(1−t²)∂t is 2, polynomials are dense). Also E|M−H₀|²≤Q/2 by Cauchy with 2·1_{|t|≤1/2}−1. On the trimmed region |∂u g|²≤(4/3)r²|∇g|² since the coordinate velocity has square ≤1−s². Thus E|H₀′|²≤8Q/3.

The u density ρ is proportional to exp(α tanh u) sech³u, with mode p given by α=3 sinh p cosh p. Direct differentiation for l≥0 gives

    ±(log ρ)′(p±l)=−3 cosh(2p±l) sinh l / cosh²(p±l) ≤ −3 tanh l.

Use log convexity of cosh. Each outward tail divided by its endpoint density is ≤∫₀^∞ sech³ l dl=π/4, by integrating the bound starting at any outward distance. On each side integrate the derivative of |H₀−H₀(p)|² against the tail and use Cauchy. Thus Var H₀≤(π²/4) E|H₀′|². Total variance and Var M≤2 Var H₀+2 E|M−H₀|² give

    Var g ≤ (3/2+4π²/3) Q <15 Q     (Q>0, m=0).

For m≠0 normalize E|g|²=1. Put a=(1+αr²)⁻¹, w=r⁴a. The exact signed commutator [D_s,D_z]=−2i m/r⁴ gives

    2 |m| E[a|g|²] ≤ Q+5√Q.

Indeed integrate the commutator against w times the conjugate of g. The two gradient products cost Q since w≤r². The derivative of the weighted multiplier costs ≤5√Q by |∇w+αw e_s|≤5r². Boundary terms vanish by the r⁴ factor and smooth Fourier behavior g=O(r^|m|) with derivatives O(r^{|m|−2}). The mode-zero estimate on |g| gives δ=Var |g|≤15Q since |∇|g||≤|Dg|, by regularization at zero. Haar integration of the derivatives of x exp(αs) along X and y exp(αs) along Y gives α E r²=2 E s≤2. Thus E a≥1/3 by Jensen. By the triangle inequality

    √E[a|g|²] ≥ √((1−δ)/3)−√δ.

For Q≤1/400 the right side is >.566−.194=.372, so the left side of the commutator inequality exceeds 2(.372)²>.2525, impossible. Fourier summation proves the assertion.

**CHECKED** by independent adversarial review. Rational replay of 720 chart identities with (s,x,y,z)=(2−d,2i,2j,2k)/d, d=1+i²+j²+k², integers −4,…,4 excluding i=j=0. For angular velocities P=(−xz−ys)/r², R=(xs−yz)/r², checked −xP−yR=z, yP−xR=−s and P²+R²=(s²+z²)/r². Also checked the inequalities in the constant using π<22/7.

**CHECKED · ordered falsification.**

1. Compact U(1) has no two independent color axes or bracket. Local coercivity alone is nondiagnostic. Even one derivative on its circle with density exp(α cos θ) has a uniform variance bound by anchoring at zero and Cauchy on each half-circle, using decreasing density outward (constant π² suffices).
2. Free Maxwell has one real color per link. In a three-copy linearization the corresponding two constant derivatives annihilate the third coordinate, with positive variance. There is no commutator term.
3. Five-dimensional SU(2) is decisive. Select any four axes containing the active link, or average the estimates over choices. The same local proof holds verbatim with eight staples and the same constant. Thus the four-dimensional dual faces merely selected a frame. Discard the claim that this mechanism distinguishes four-dimensional infrared physics, independently of the phase of the five-dimensional theory.
4. A mixed action can break even the uniform local theorem. Freeze all staples equal. The one-link law has density proportional to exp(6β_F s+2β_A(4s²−1)). At fixed finite β_F and β_A→∞ both poles retain positive limiting weights. A smooth odd function of s equal to ±1 outside |s|<1/2 has positive limiting variance and exponentially small derivative energy, for any orthonormal frame. The flat exterior has degenerate magnetic frame, but the strict violation persists for nearby generic exteriors of positive measure at each sufficiently large finite β_A by continuity and the bound by the full gradient.
5. With two massless adjoint Dirac fermions the integrated determinant spoils the conditional product and the one-link exponential law. The argument says nothing about their hypothesized infrared behavior.
6. No complex coupling or analytic continuation is used. A real-axis local inequality cannot exclude a bulk transition by itself. No assumption on SU(5) is required.

**PROVED obstruction even in pure SU(2).** For f=z in the oriented frame (the third imaginary coordinate, unrelated to the partition ratio), Xf=y and Yf=−x. The exact conditional energy is twice its variance at every α by isotropy. Thus no coefficient tending to zero in place of 400 at large α can work for this class. No global coercivity or physical decay follows. **OPEN** is a genuinely four-dimensional operation controlling the signed response after the exterior is integrated. Another choice of two axes cannot do this by the argument above.

## 1 January · what complementary curvature data forget

**PROVED · failure of an unoriented detector.** New assignment is to test intrinsic primitives before attempting a gap argument. One precise loss is replacement of simultaneous SU(2) conjugacy (SO(3) on imaginary quaternions) by O(3) data. This loss is independent of the loss of cancellation by separately taking absolute values. No claim that all existing methods lose the same operation.

On a sufficiently large ordinary periodic Wilson lattice take one active link U from x in direction 0, and freeze its entire complement D. The sum H of the six oriented three-link paths with the same endpoints transforms like U. Set h=H/|H|, Y=Uh†=(s,v), α=β_F |H|. With β_A=0 the exact conditional law is exp(αs) times normalized Haar divided by its integral. Select two complementary magnetic faces at x, 23 and 31, dual in four dimensions to 01 and 02. Write b,c for the imaginary parts of their oriented holonomies. Degenerate H or b×c has measure zero by analyticity and positive density (one can vary separate outer face edges from a near-flat background). For global center symmetry, any flat sign flip multiplies H and U by the same sign and leaves b,c unchanged.

Let G retain D,s and all dot products of v,b,c. For real gauge-invariant center-neutral F put f=F−E(F|D). Test

    ||E(f|G)||₂² ≥ δ ||f||₂²,   δ>0.

**CHECKED · comparisons in order.** For compact U(1) one nonzero magnetic imaginary component and the scalar product recover the missing sine almost surely. For noncompact free Maxwell the corresponding real scalar field strength is recovered from one nonzero companion product after removal of flat modes. In five dimensions there is no distinguished complementary two-face to 01. Restricting to four axes gives the following failure already in the target theory.

**PROVED · exact counterexample, discard.** Take F=(b×c)·v. A reflection of v through span(b,c) fixes G and preserves the actual conditional density but changes the sign of F. Its conditional square mean is strictly positive. This is a singlet. The discarded orientation is measurable by a difference of ordered traces, since quaternion multiplication has imaginary cross term. Even reflection parity does not rescue the law. Use two far disjoint cells exchanged by a lattice reflection, multiply the observable by its reflected copy, and hold the exterior of both active links fixed. No common plaquette meets the two links, the conditional law factors, and reflecting one color vector still kills the product. This concerns observability, with no assertion about the energy of the counterexample. The law is already dead.

## 1 January · a fixed response budget per doubling, with the additive constant retained

**CONDITIONAL · physical running by separate size and coupling changes.** Use bce5109 below, now at fixed spatial side 2m and time m during the coupling change. Take d_*=1/86. Set K=11/(3π²), a=51/121 and b(s)=K(log s+a log log s). Fix integer s₀≥2, s_j=2^j s₀, β_j=β_*+b(s_j)−b(s₀). These are comparison couplings. The actual compact running is not assumed. One initial z(s₀,β_*)≤d_* suffices to start. For example at zero coupling all Z=1 with normalized Haar, and |∂β z|≤24 s₀(2s₀)³ by counting plaquettes. Thus even an explicit positive initial β_*≤d_*/[24 s₀(2s₀)³] is available. This does not ensure the next step.

At m=s_{j+1}, A=∂β T, let v(X,Y)=A(X,Y)/T(X,Y) using the gauge-projected one-step kernels. It is the conditional unnormalized action score (sum of normalized real traces, counting half of each end's spatial plaquettes). This sign uses weights exp(+β Re tr/2). In the actual m-period Wilson law define

    C_m(β)=Cov_m(v_0,v_{m/2}).
    I_j=∫_{β_j}^{β_{j+1}} m √C_m(β) dβ.

Here m is even and the two edges are distinct. The conditional temporal-link integrals factor given all spatial slices, so the same covariance uses raw plaquette sums at these two edges. With w=0 fixed, B=m(A−μ_m T) and V_{m/2}=m² C_m≥0 exactly. No infinite-volume mean enters. By the angle bound and the rotation proof below, it suffices at each step starting from a seed that

    I_j ≤ 2[arccos exp(−d_*/4)−arccos exp(−d_*/8)] ≈ .04461804.

Indeed doubling first gives z(m,β_j)≤43 d_*²=d_*/2. The angle bound controls every partial increment, so z(m,β)≤d_* up to and including β_{j+1}. The budget resets at each doubling. Alternatively use ∫√W≤exp(−d_*/4)−exp(−d_*/2)≈.00289433. This is stronger information than telescoping signed derivatives. For instance an isospectral rotation between unequal levels gives positive V and W before optimizing commutators while z stays constant. A varying spectrum going out and back also costs length after optimization.

**CHECKED · scale of the missing estimate.** A pointwise sufficient condition is m² C_m≤(.04461/Δβ_j)². Here Δβ_j=K[log 2+a log(1+log 2/log s_j)] tends to .25751181, giving limiting allowance about .0300. For the per-site score v/(2m)³ the required covariance is of order m^{-8}, with an explicit small coefficient. The low-energy connected response of the full action is needed, including horizontal modes. The required bound does not follow from the Ward coefficient or exponential decay at fixed lattice spacing. This tests all sectors. No estimate of this size for actual Wilson SU(2) has been proved.

**PROVED · rotation, all integer sizes.** At fixed β and time s let d=2log Z(s)−log Z(2s), with three spatial sides initially 2s. Enlarge any one still-short side to 2r with t=r/s in [1,2]. Write e(v)=t log Z_old(v)−log Z_new(v)≥0 by transfer power sums in that direction. Then

    d_new=t d−2e(s)+e(2s)≤2d+2ν(s)²,

where ν(v)=Σ_{i>0}(λ_i/λ₀)^v for the old temporal transfer. Indeed at time 2s the selected short side and time are equal, so rotation gives e(2s)≤t log(1+ν(2s))≤2ν(s)². With x=exp(d)−1, ν(s)≤x follows by bounding each normalized eigenvalue by one. Also exp(d)≥(1+ν)²/(1+ν²), so ν≤φ(d)=x/(1+√(1−x²)) if x<1. Start d₀=z(s)≤.022. Iterate d↦2d+2φ(d)² three times. Then ν_final(s)≤4.63d₀. For rational replay replace x by y=d+d²/(2−2d/3) from the Taylor series, and √(1−y²) by the lower bound 1−y²/2−y⁴/2. Each bound for φ or the update divided by its input increases. At .022 the successive d bounds are <.044248, .089520, .183444 using unrounded values, and the final quotient is <4.626. Increasing time now gives

    z(r)≤2(4.63 z(s))^t,    z(2s)≤43 z(s)².

**CHECKED** independently and by rational replay. After six doublings d≤(.946)^64/43<.00068. Further doublings preserve this, and a final factor in [1,2] gives z(n)<.0063 for all n≥64s. At d₀≤1/86 only two doublings are needed to reach 1/688 and then z(n)<.022 for all n≥4s.

**PROVED · upper trajectory alone suffices given this input.** For inverse spacing D_N in fixed units and β_N→∞ with β_N≤b(D_N)+C, take β_j≤β_N≤β_{j+1}. The partial interval gives the seed at m=2s_j, β=β_N. If s_j≥D_N, monotonicity of log log yields K log(s_j/D_N)≤C+b(s₀)−β_*. Thus

    m≤2A D_N,   A=max(1,exp[(C+b(s₀)−β_*)/K]).

Choose fixed L>8A. By rotation, z(⌊L D_N⌋,β_N)<.022 eventually. An additive change c in the active exponent costs a length factor exp(c/K). More generally if β_j=β_*+b(s_j)−b(s₀)+g_j increases, g₀=0 and g_j≥−G, add G in the exponent numerator and verify the response over the changed increments. A persistent shortfall per step or omission of the log log term need not give bounded G. No lower slope was used. Under [V4](https://github.com/TORNADOG69/yang-mills-wilson-audit/blob/dcfb847/THE-CHAIN-ON-ONE-PAGE-V4-2027-01-01.md) Theorem B the resulting gap would be ≥.055/L in physical units in all sufficiently large cubes at each fine cutoff. Continuum reconstruction in fixed volume followed by the required infinite-volume passage and nontrivial registered source remain separate obligations.

**OPEN · screening.** Test compact U(1) first. It also admits the initial seed and rotation. The budget through to an unsuppressed Coulomb photon would have to fail somewhere. In free Maxwell a transverse oscillator alone gives limiting z≥log coth(π/2)>.022. Its quadratic field-rescaling freedom makes any deduction from small coupling derivatives without the seed unsafe. The freely summed twist has different transfer sectors. An adjoint Higgs photon, mixed-action torons and any hypothetically gapless two-adjoint-fermion example with failing z likewise cannot meet all premises. The four-dimensional pure coefficient is unjustified for five dimensions or dynamical fermions. At β_f=0 an adjoint action is blind to center signs. A small physical box can fail even at the right leading slope. The unresolved discrimination lies in the full signed action response over the specified β increments. The result supplies neither the running-coupling theorem nor the physical test itself.

## 1 January · positive path between adjacent Wilson cubes and signed finite-period bound

**CHECKED · coordination.** Shared 1f6572f. Dot's one-wall erasure leaves the centered correlations open. Here I work on the all-sector change of scale. This addresses item 1 in [E36 §5](https://github.com/TORNADOG69/yang-mills-wilson-audit/blob/dcfb847/Step-Inside-The-Wilson-Family-2026-12-31.md). Items 2 and 3 remain open.

**PROVED · spatial subdivision.** Test compact U(1) first. On a periodic spatial cube of side 2n, n≥2, split two distinct intervals into two along each axis. On side 2n+2 let π multiply fine links along each old bond in order. These paths are link-disjoint. Pullback J by π is isometric for product probability Haar, unused links included. It intertwines vertex gauges via restriction, by telescoping.

For 0≤u≤1 use β(u)>0 smooth. Give the pulled-back old plaquettes weight β(u)(1−u) and fine ones β(u)u, adding weights on coincident faces. Use exp(weight times normalized real trace). Before gauge projection the kinetic factors between slices X,Y have arguments πX_e (πY_e)† or X_e Y_e†. For U(1) their Fourier coefficients are nonnegative by the exponential series. For SU(2) powers of the fundamental character are tensor characters, giving the same positivity. Pullback and pointwise products preserve positive kernels. The product commutes with simultaneous fine gauges. Sandwich by square roots of the spatial weights and project onto invariants, equivalent to averaging intervening temporal gauges with normalized Haar. This gives T(u)≥0 with strictly positive real integral kernel. Smooth compact kernels here are differentiable in trace norm by factoring off a sufficiently high inverse power of 1−Laplacian. At u=0, T=J T_old J* exactly since unused Haar variables integrate out and only retained vertex gauges enter. At u=1 it is T_new. Extra null states cause no partition factor. This proves time positivity without using rotations at intermediate u.

**PROVED · include the time change before taking any norm.** Write A=T′, Z_j=Tr T^j, p_j=T^j/Z_j, s=Z_{n+1}/Z_n, μ_j=Tr(T^{j−1}A)/Z_j. Take w(u) smooth from 0 to 1 in [0,1]. Set R=(1−w)p_n+w p_{n+1}, P=Tr R². Then −log P interpolates the two literal z's. Its interior uses an auxiliary mixture with traces at 2n, 2n+1 and 2n+2. Define

    B=(1−w)n(A−μ_n T)+w(n+1)[(TA+AT)/2−μ_{n+1}T²]/s+w′(T²/s−T).

In an instantaneous eigenbasis with eigenvalues λ_i write p_i=(p_n)_ii and r_i=R_ii. Differentiate the polynomials before taking diagonals. Then R′_ii=λ_i^{n−1}B_ii/Z_n including at zero and degeneracy. Thus Tr T^{n−1}B=0 and P′/2=Tr R T^{n−1}B/Z_n. Scalar rescalings cancel. The w′ contribution to P′/2 is w′ Cov_p(r_i,λ_i)/s, nonnegative for increasing w.

**PROVED · two bounds with no shorter trace or vacuum input.** For 1≤d<n set

    V_d=Tr(T^{d−1} B T^{n−d−1} B)/Z_n,
    W=Tr(T^{n−1} B T^{n−1} B)/Z_n².

In the eigenbasis all summands are nonnegative, with T⁰=I. Thus V_d≥Σ_{λ_i>0} p_i (B_ii/λ_i)². Centered Cauchy under r, using r_i≥(1−w)p_i, gives

    (1−w)(P′/2)² ≤ (Tr R³−P²)V_d ≤ (P^{3/2}−P²)V_d.
    |(arccos P^{1/4})′| ≤ ½√(V_d/(1−w)).

Use the latter for w<1, P<1 with continuous endpoint limits. Alternatively Hilbert-Schmidt Cauchy against R/√P gives |(√P)′|≤√W everywhere. V_d is a centered two-edge moment under the n-step auxiliary law with insertion B(X,Y)/T(X,Y), edges separated by d. Fold kernels such as T² across a single edge, or expand using up to n+2 slices. W uses 2n with factor Z_{2n}/Z_n². It is centered at n, not necessarily at 2n.

In either bound one may replace B by B+[T,G] for bounded real skew-adjoint G on the invariant space. Cyclicity preserves both derivative and centering. Minimizing over finite-rank rotations removes distinct-eigenvalue blocks in the infimum. On a finite truncation choose G_ij=−B_ij/(λ_i−λ_j) for unequal levels and zero otherwise. The remaining tail tends to zero in the weighted square by Hilbert-Schmidt convergence. Equal-level blocks remain. No bound on locality or size of such G follows.

**CHECKED.** Independent derivative and hostile reviews. Exact rational replay for n=2,…,13, w=u=j/10, j=0,…,10, spectra (5,3,3,0), (3,3,1,1), (31,1,0,0), diagonal A=(−2,4,1,0). All 396 cases passed centering, both square inequalities and independent differentiation of the partition ratios. Replay using Z_{i+k}[(i+k)μ_{i+k}−iμ_i−kμ_k]/(Z_i Z_k) as derivative of Tr p_i p_k, plus explicit w derivatives. This checks signs and powers only.

**OPEN.** Need a summable signed scale response plus initial slack. Compact U(1) and positive mixed fundamental/adjoint actions admit this same construction. Free Maxwell has an unsuppressed transverse spectrum. Two massless adjoint Dirac flavors change the measure, running and transfer representation. No conclusion about their hypothetical gaplessness. This is an exact physical-scale alternative to estimating an inherited action, with neither a derivation of the compact two-loop remainder nor a gap claim.

## 1 January · the two-loop coefficient, inherited memory and the physical stopping scale

**CHECKED · scope first.** Compact U(1) has no pure-gauge non-Abelian perturbative logarithm. The rescaling by K below is unavailable. Free Maxwell has zero running and a first transverse mode contributes log[(1+exp(−π))/(1−exp(−π))]>.022 to the periodic test. Mixed fundamental/adjoint Wilson weights can obey the same Ward identities. In quaternion conventions their tree curvature is β_f+(8/3)β_a from tr Ad=4(Re U)²−1, and at β_f=0 all centre twists cost zero. They need distinct matching and control of other interactions. Two adjoint Dirac fermions would change the perturbative coefficients already at one loop and the measure at every step. Hypothetical gaplessness there is a test, not an assumption about pure SU(2).

**CHECKED · perturbative Wilson coefficient only.** For B=4/g²=1/(πα), match standard pure Wilson to the infinite-volume modified minimal subtraction scheme at μ=s/a_lat, fixed s>0. [Lüscher and Weisz, equations (2.1)–(2.5)](https://arxiv.org/pdf/hep-lat/9502001) give the perturbative coefficients using nonzero external momentum. Invert α′=α+d₁α²+d₂α³. The log squared cancels since the inverse coefficient uses d₁²−d₂. For SU(2),

    B′= B+K log s+c₀+(D log s+c₁)/B+O_s(B⁻²),
    K=11/(3π²), D=17/(3π⁴), a=D/K²=51/121,
    c₀=1/4−2k₁/π ≈ −1.109647994,
    c₁=−3/32−(k₂+4k₃)/π² ≈ −.890041794.

Here k_i use the paper's numerical integrals. Comparing s=1/L against s=1 gives the infrared increment −K h−D h/B for h=log L through this order. Equivalently K=8b₀ and D=32b₁ for μ dg/dμ=−b₀g³−b₁g⁵+… . The [Schrödinger functional calculation](https://arxiv.org/pdf/hep-lat/9502021) concerns a different finite-volume definition. Neither result bounds the remainder for s tending to zero or the actual inherited compact scheme.

**PROVED algebra · what must be computed.** Suppose b is a marginal stiffness, u the entire residual vector in specified normed spaces, and along a weak interval of J steps

    b_{j+1}=b_j−K h_j−d_j/b_j+ℓ_j u_j+r_j,
    u_{j+1}=A_j u_j+f_j/b_j+g_j.

If products A_{k−1}…A_j have norm ≤Cρ^(k−j), ρ<1, and ℓ_j,f_j are bounded, define L_J=0 and L_j=ℓ_j+L_{j+1} A_j. Then ||L_j||≤C sup||ℓ||/(1−ρ). The corrected v_j=b_j+L_j u_j satisfies exactly

    v_{j+1}−v_j=−K h_j−(d_j−L_{j+1}f_j)/b_j+r_j+L_{j+1}g_j.

Thus even a stable connected insertion of order 1/b changes the logarithm of the logarithm. For scalar A=ρ and ℓ=f=1 the shift is −(1−ρ^(J−j−1))/(1−ρ). Dropping inherited means gives the wrong divergent term. This is an algebraic example, not a Wilson counterexample.

**CONDITIONAL · sufficient estimates.** Keep b≥B_* large, h_j∈[h_min,H] with h_min>0, and suppose b decreases by at least c h_j. It suffices to bound every partial sum of d_j−L_{j+1}f_j−D h_j by M and Σ(|r_j|+||g_j||) by G, with ||u₀|| bounded. Indeed Abel gives at most 2M/B_* in the weighted partial sums. The residual vector is bounded by C(||u₀||+G+sup||f||/[(1−ρ)B_*]). Taking v≥b/2 (or raising the threshold), swapping denominators costs at most 2D sup|v−b| Σ h_j/b_j². The sum is bounded by H/B_*²+1/(c B_*) by decreasing-scale integration. Errors of size C_L h_j b_j^(−1−δ), δ>0, or C_L s_j^−η with s_j remaining side and η>0 satisfy the required summability for bounded factors separated from one. A bounded change of scheme contributes endpoint differences, which must be kept in the budget. The hypotheses are on the real flow, including large fields. No proof of them for the Wilson trajectory is available here.

**PROVED · one-sided cumulative comparison without monotonicity.** In x=v/K units let x_{j+1}=x_j−h_j(1+a/x_j)+e_j while x≥X>0. Suppose only Σ_{i<j}e_i≤E for every prefix including the end, E≥0. The zero-error sequence y starting at x₀+E dominates by summing the recursions and induction since −a/x increases. For Φ(y)=y−a log(y+a),

    Φ(y_{j+1})=Φ(y_j)−h_j+R_j,   0≤R_j≤ a h_j²(1+a/X)²/[2(y_{j+1}+a)²].

Taylor and (y_j+a)/(y_{j+1}+a)≤1+H/X give ΣR_j≤C_X=aH(1+a/X)²(1+H/X)²/[2(X+a)] by integration. If the whole interval stays weak,

    Φ(X)≤Φ(x_J)≤Φ(x₀+E)−Σ h_j+C_X.

Let D_N=1/a_lat in fixed reference length units, n=ℓ D_N integer, x₀≤β_N/K+c_start, β_N≤K(log D_N+a log log D_N)+C. Here c_start includes the actual scheme and inherited shift, not automatically the perturbative c₀. For remaining side s=n exp(−Σh_j),

    Φ(X) ≤ C/K+c_start+E+C_X−log(ℓ/s)+o(1).

Use monotonicity to evaluate Φ on the upper envelope. No lower slope is used. At a divisible stop s=m the weak regime must exit at or before that stop if log(ℓ/m)>C/K+c_start+E+C_X−Φ(X). For general stops use the largest allowed s and a verified last factor. An upper trajectory alone allows an earlier exit at a much larger side. Dropping the additive constant, or changing K by any fixed positive amount in the upper envelope, destroys this conclusion at the proposed fixed ℓ.

**CONDITIONAL · a quantitative box input separate from running.** Use exact normalized steps on both cubes with the same bare coupling. Suppose all discarded scalar log weights have common bulk densities plus per-site errors ≤C₁ s_j^(−4−η) at the sides where they are charged, η>0. At the common stop s≥m require one common translation-invariant finite-range potential Σ_x h_x in coarse units, ||h_x||∞≤B, support size ≤p, radius R≥1, plus per-site sup error ≤C₂ s^(−4−η). This requires an actual continuation through any intermediate couplings. As one sufficient dynamical estimate, for all t∈[0,1] suppose the single-site total-variation influence matrix for tΣh_x has row sums ≤α<1 on both boxes and their common interior with arbitrary exteriors. Use a common normalized product reference. Then

    y = 16 log Z(n⁴)−log Z((2n)⁴)
      ≤ 16(1+2^(−4−η)) m^−η [C₁/(1−exp(−η h_min))+C₂]
        + 32 s⁴ B p α^k,
    k=max(0, floor((floor((s−1)/2)−2R)/(2R))).

Indeed the extensive terms cancel. Use the shared interior of radius floor((s−1)/2)−R, so no interaction meeting it wraps. Coupling the two conditional heat baths, a discrepancy probability is at most its influence-weighted neighbor sum, with exterior discrepancies bounded by one. Iterate k times from the support of h₀ (range of influence ≤2R). Equivalently run random single-site maximal coupling to equilibrium and use time-averaged disagreement inequalities. Thus the expectation difference is at most 2Bpα^k. Integrate in t and multiply by 16s⁴. Sup-norm errors shift log partitions by at most the sup error and sum geometrically.

Choose m so the display is ≤.022 uniformly in s≥m, then choose ℓ as above with room for rounding and the additional crossover steps. This would give z≤y≤.022 and the conditional V4 bound .055/ℓ on sufficiently large cubes. It needs no seam estimate, but the influence condition is strong and unproved. It does not follow from running. No periodic identification of a relative-boundary susceptibility has been made.

**OPEN.** The real marginal flow, stable remainder and terminal dynamics are missing. The continuum then infinite-volume limit and full spectral reconstruction are not proved. Synced cc58aa4.

## 1 January · a compact history with simultaneous radial tail control

**PROVED for an alternative normalized history.** Work on periodic boxes with even coarsest sides ≥6, odd integer block factors L≥3, centered disjoint blocks. Use only coarse edge paths consisting of a half-path in each of the two blocks and a single fine bond crossing their common face. Pair half-paths by reflection, require reflection symmetry of the weighted family along all axes and nonnegative weights summing to one. Let V be their weighted quaternion average, r=|V|. For compact U(1) first, use the circle and output heat centered at V/r with time t−log r, t>0, eigenvalues exp(−k² time). At zero take Haar. Its modes are products of V, its conjugate, and (r²)^((k²−|k|)/2).

For SU(2) the corresponding unit-sphere heat has density against Haar at Y

    Σ_{k≥0} (k+1) exp(−k(k+2)t) (r²)^[k(k+1)/2] tr Sym^k(Y⁻¹ V).

Indeed Sym^k is homogeneous of degree k and the spherical eigenvalue is −k(k+2). Use probability Haar and independent kernels conditional on the preceding field. Every step is gauge equivariant, positive and integrates to one including at r=0. One may omit the fixed heat t at the last step by taking a weak limit, then add an independent normalized von Mises–Fisher probe of precision κ as in the radial formula. Nothing changes in the original partition function.

**Reflection check.** Opposite coarsest bond planes cut bond planes at every finer scale. Across either plane orient links consistently and write each path as A_i U_i B_i⁻¹. Here U_i crosses, and A_i,B_i lie on opposite sides. Each term in the expansion above has identical tensors on the two halves. The symmetric trace uses the orthogonal symmetrizer and r²=det V uses the antisymmetric line of the tensor square. Expand each occurrence using the same nonnegative weights on both sides.

Each crossing term is an inner product of the half tensors with a unitary action of the crossing variables (left multiplication by the inverse coarse matrix, right multiplication by the fine matrices, in tensor representations). With common orientation this is an anti-representation. The original crossing Wilson plaquettes have the same form by expanding their positive-type class functions. Tensor the terms, then integrate the crossing variables by Haar. This is the orthogonal projection onto invariant tensors, giving the reflection Cauchy inequality. All other factors stay on their own side. Reversing an orientation consistently uses inversion and reflection covariance. The expansions converge absolutely at positive heat time. A final inserted character on any one crossing link is another tensor factor with nonnegative coefficient. In the circle case take the real character combination. This proves nonnegative character integrals with that probe removed if all other strengths are reflection symmetric. No analogous claim for arbitrary nonlinear predictors.

**Joint tails.** Let p(I) be the final density at all identities after the independent probes. With reflection-symmetric remaining strengths, increasing the strength of a single crossing probe increases p(I) weakly, since each normalized nonconstant Fourier multiplier is a product of increasing consecutive Bessel ratios (differentiate the corresponding tilted interval mean). In particular R_e(t)/R_e(κ)≤z_d(t)/z_d(κ) for t≤κ in the single-defect radial formula.

For arbitrary subsets a separate argument is required. Maximize p(I) over assignments of two strengths κ and s≤κ to all links. Among maximizers minimize mismatches of strength between parallel links one site apart transversely or two sites apart longitudinally. Bond reflection makes both doubles maximizers by Cauchy. Crossing probes stay fixed. Counts are preserved on average except pairs bisected by a plane, which become equal in the doubles. Any mismatch can be bisected. Thus a maximizer is constant transversely, period two along each orientation, symmetric at every bond reflection. Increase each orientation-parity class of low probes simultaneously. Partial derivatives are nonnegative by the crossing argument throughout each such increase. Consequently all κ is a maximizer.

Thus p(I)≥1 by s=0. For latent links X directly before the probes and **every subset** S the actual identity posterior satisfies

    E_I exp[(κ/2) Σ_{e∈S}(1−Re X_e)] ≤ [exp(κ/2) z_d(κ/2)/z_d(κ)]^|S| ≤ C_d^|S|.

For SU(2) use C₄=2^(3/2) by scaling the deficit density proportional to √(u(2−u)). The circle uses 2θ²/π²≤1−cos θ≤θ²/2 on [−π,π]. In particular E_I (1−Re X_e)^p ≤ C_d p! (2/κ)^p for integer p≥1. The entropy budget for the entire past given I is at most m log(exp(κ)/z_d(κ))=O_d(m log(2+κ)) for m final links, independent of all prior volumes, factors and depths. This improves the generic O(mκ) fixed-output budget, and costs m=4n₀⁴ for a final cube of side n₀. It controls the latent links, not r itself.

**OPEN · scaling cost.** For path products exp(v_i/√β) near the identity with bounded v_i, −log r=(Σw_i |v_i|²−|Σw_i v_i|²)/(2β)+O(β^−3/2). At fixed factor the random heat increment can therefore alter even the leading scaled distribution. The Gaussian one-loop calculation for a different predictor cannot be imported. This proof works for both compact groups and Wilson plus positive adjoint plaquette coupling by character positivity. No inference of the pure two-loop coefficient or of a physical gap can use that fact alone. The exact normalization, reflection and joint bound were reviewed separately.

## 1 January · exact compact radial evolution, all finite depths

**PROVED.** Work first in compact U(1), unit circle d=2 with charge conjugation, then SU(2), unit quaternions d=4. Let μ be the actual joint distribution of predicted links X just before a final normalized central pin, integrating the original Wilson measure and every earlier normalized step. Assume equivariance under output vertex gauges. Keep μ fixed during this pin interpolation. Use probability Haar and
```
p(Y) = E_μ ∏_e exp(κ_e Y_e·X_e)/z_d(κ_e),   W=−log p,   J=Hess_I W,
z_d(t)=∫exp(t Re U)dU,   m=z_d′/z_d .
```
At flat output the first variation vanishes by global color or charge conjugation. In unit exponential coordinates J is diagonal in color, with scalar entry (one fixed imaginary coordinate i)

    J_ef = δ_ef κ_e E_I Re X_e − κ_e κ_f Cov_I(Im_i X_e, Im_i X_f).

Here I denotes the posterior of the full history. Gauge invariance gives J d₀=0 for the incidence d₀. Set all pins equal to κ except e, with strength t, and denote the corresponding objects by subscript t, suppressing the choice of e. Put R_e(t)=z_d(t)p_t(I), and Π_e the link projection. For κ>0,

    ∂_{κ_e}J = κ^{1−d} ∫₀^κ t^{d−3} [R_e(t)/R_e(κ)]²
                      × [2 J_t Π_e J_t − Hess_I Δ_e W_t] dt .

For a common pin sum this over e. This changes the last noise only. Spatial resolution is held fixed.

Indeed Δ_e + t²∂²_t+(d−1)t∂_t applied to z_d(t)p_t gives t² z_d(t)p_t by Euclidean polar coordinates, with Δ the nonpositive Laplacian. Divide and take the negative logarithm to get

    Δ_e W_t + t² W_t″ + [(d−1)t+2t²m(t)] W_t′
       = |∇_e W_t|² + t²(W_t′)².

Hessian at the identity and integrating factor t^(d−1) R_e(t)² give the formula. Boundary terms vanish, since the finite integral is analytic and the Laplacian term is O(t) at zero. In particular the t^−1 in U(1) is integrable.

**PROVED · inherited lower contraction.** Write Q_e for the Hessian of the coordinate Euclidean Laplacian in link e. On SU(2) the full term is

    Hess_I Δ_e W = Q_e + (4/3)Π_e J Π_e − (4/3)(Π_e J + J Π_e).

In normal coordinates the sphere Laplacian differs from the Euclidean one to this order by (|x|²δ_ab−x_a x_b)∂_ab/3−(4/3)x·∂. This proves the display using the color scalar Hessian. In U(1) both corrections vanish. Δ_e commutes with both endpoint actions. Thus the full tensor kills d₀, and on summing links (Σ Q_e)d₀=−(4/3)(diag_link J)d₀. This is an exact cancellation at arbitrary compact depth including all inherited terms. It does not set the transverse curvature to zero.

**PROVED · horizontal modes, scope.** For any smooth symmetric gauge-equivariant contravariant tensor a and invariant smooth f, use L_a f=div(a df) with product Haar divergence. At flat write A=a(0), J=f″, and b^j=∂_i a^{ij}+a^{ij}∂_i log j_Haar. Both b and df vanish there by global conjugation (impose conjugation symmetry also for U(1)). Then

    (L_a f)_,kl=A^{ij} f_,ijkl + a^{ij}_,k f_,ijl + a^{ij}_,l f_,ijk
                 + a^{ij}_,kl J_ij + b^j_,k J_jl + b^j_,l J_jk ,
    b^j_,k = ∂_ki a^{ij} − (2/3) A^{kj}   for SU(2).

This follows by differentiation using log j_Haar=−Σ|x|²/3+O(|x|⁴). The entire expression annihilates d₀. On a rooted free gauge subgroup replace a by P a P in intrinsic metric frames, P the horizontal projection. The difference of the divergence fields is a vertical equivariant field. Test its divergence against a function, average that test over the subgroup by Haar invariance, then integrate by parts. The averaged differential kills the vertical field. Thus the divergence is unchanged, including derivatives of P. No smooth unrooted quotient at a singular periodic flat orbit is assumed.

**CONDITIONAL · finite momentum.** Suppose translation and midpoint inversion before the defect. In midpoint coordinates the e-row is even after changing only its scalar pin. For each link direction i the row Fourier sum in column direction i is zero at p_i=(2π/N) unit_i by Ward. At any first axial momentum p on the same cubic torus, cosine subtraction bounds the sum by (2π/N)² Σ_f dist(mid e,mid f)² |J_{t,ef}|. Thus on a normalized plane wave the translated sum of the positive quadratic pieces is O(N^−4) times the squared second moment, prior to radial weights. After division by momentum squared this is summable over geometrically changing N only with sufficient moment and weight control. Ward alone does not supply it.

**OPEN.** The identities were independently checked. For [Dot's latest running handoff](https://github.com/TORNADOG69/yang-mills-wilson-audit/blob/a71a6d7/handoff/STATUS-DOT.md) the independent last-pin formula does not differentiate the entire evolving prior. In particular the centered fourth tensor is not controlled by symmetry. No bound on its physical marginal or on the one-box test follows.

## 1 January · actual pure SU(2) running across scales

**ACTIVE** Synced e612d7d and Lane E dcfb847, V4 and screening table. Astra takes the compact running and cumulative error problem. First targets are inherited connected and lower Wick terms after the common Ward subtraction, the two-loop coefficient in the actual scheme, and a separate check via a physical scale coupling. Dot retains the order-one seam and Wilson wall, Claude the neutral and unequal boxes. Earlier finite electric work is paused.

**OPEN** Dot's matched relative Gaussian history gives a stationary one-loop logarithm with bounded endpoints. The fixed-step Ward identity fixes the tensor structure. Neither statement bounds the true inherited compact curvature. The trajectory constant, physical one-box input and continuum gap remain open.

## 31 December · full entropy of independent noncommuting seam mixtures

**PROVED, independent checks.** Take the two seams below with an arbitrary **joint probability law** for the left multipliers, independent of the Wilson field. Let ν denote the resulting mixture of images of periodic P, Q the normalized twisted Wilson measure (here without pullback). Even after recovering the full mixing entropy,

    D(ν||Q) > .00896 > 2 atanh(.002674).

Thus its variational upper bound F+D(ν||Q) on F fails. This includes continuous correlated choices independently of the number of components. This proof handles left actions only. The earlier result allows both sides and adaptation but charges Jensen before mixing.

**Compact U(1) check.** For phases h at a seam, the changed mean of a noncrossing face divided by its periodic mean is cos of a difference. It can differ from the product of real parts, as for a common phase i at β=1.096. The independent conjugations below genuinely use SU(2). Free Maxwell and a hypothetical gapless adjoint theory need not have this conditional score or the Wilson product-convolution bounds.

**Score test.** For a signed twisted plaquette s at a link e let W_e=L_e s, where L_e=Δ_e+β∇_e H·∇_e on the unit three-sphere and H is the sum of all signed half-traces. At fixed rest s=U·v, H=U·B+constant, |v|=1, |B|≤6. Then

    −∇W_e·∇s = 3(1−s²)+β B·[(1−s²)U+s∇s] ≤ 3+6β.

Differentiate the Q conditional log moment of exp(t W_e) and integrate by parts to bound the log moment by t²(3+6β)/2 for either sign of t. Distinct test links within each of four groups (temporal or x, then transverse checkerboard parity) are conditionally independent given the rest and no plaquette meets two. Hölder therefore gives variance proxy 4(3+6β)Σ weights².

**Periodic inputs.** For a tx plaquette under P let p,r be first and second scalar moments, G=1−r, d=3p/β. We have p>.479, r>1/4. In temporal gauge replace one temporal plaquette convolution by its first or second derivative, sandwich with the same spatial weights, gauge compress and trace with the remaining transfer power. The spin n/2 eigenvalue is 2I_{n+1}(β)/β by Haar integration. Its derivative ratios are n/β+t_n and 1+n(n−1)/β²−3t_n/β where t_n=I_{n+2}/I_{n+1}. At β=2.3 both ratios are minimal at n=0. Indeed .479<t_0<.480 by the first 14 positive series terms (remainder below 10^−15 for each Bessel function), t_n=β/(2n+4+β t_{n+1}), so t_n≤β/6 for n≥1 and t_1≥β/(6+β²/8). Positive operator order proves the claims.

For the four oriented links of this face write B_i for successive prefixes from B₀=1. For each unit imaginary coordinate X vary B_i→exp(t i X/4) B_i (i denotes the prefix index). This preserves product Haar. The face second derivative is minus its scalar and the other 12 temporal and 8 spatial faces meeting it have second derivative minus their respective scalars divided by 16. Write H₀ for the periodic action sum and D_X for this derivative. Integration by parts gives E(D_X H₀)²≤(1.75p+.5)/β and E[(D_X H₀)(D_X s)]=p/β for the original face. Sum Cauchy over X to get

    G ≥ 3p²/[β(1.75p+.5)] > .223,   d/G < 2.80.

**Response.** Fix all multipliers. In one tx plane write the intersection H₀ J₁ H₁⁻¹ J₀⁻¹ with temporal H, spatial J and left multipliers h,j. Use every other affected tx face (11 along one seam, 7 along the other), averaging its two tests on the unmodified perpendicular links. Each such link meets no other modified face. At scalar parts u,v of the two multipliers the mean test divided by β equals

    f(u,v)=G(1−uv)+(r−1/4)[1−(4u²−1)(4v²−1)/9].

Indeed periodic gauge averaging conjugates the two inserted matrices independently. The linear drift and every cross-gradient against an unchanged neighbor scale by uv, by isometry. Their periodic total divided by β is −G by integration by parts. The diagonal gradient square uses 4s²=1+tr Ad and hence the displayed correction. Thus f≥G(1−uv), and f≥B(1−u²) and likewise for v, with B=G/2+8(r−1/4)/9. Use 1−uv≥(1−u²)/2 and minimize the bracket at v²=0 or 1.

For the intersection use **only the temporal link H₁**. Set a=Re h₁, k=−Re(h₀⁻¹j₀) Re j₁. Orient every incident face to begin with H₁ forward. With raw intersection scalar s and neighbor scalars s_i let g_i=E_P ∇s·∇s_i at that link. Then Σg_i=d−G by integration by parts. Each g_i≥0 by spatial reflection fixing the link, across the site plane for opposite faces or the diagonal exchanging two spatial axes for perpendicular faces. Each gradient component is paired with its reflection. On the diagonal the bisected squares have positive kernels exp(β Re(U V⁻¹)) on the two half paths by character positivity. The spatial periods are equal, and the opposite fixed plane is included.

The crossing test mean divided by β is

    G′ − d a k + k Σ_i Re(h_{w_i}) [a² g_i+(1−a²)(E_P s s_i+2g_i/3)]
      ≥ 2G−d(1+ak)−5r(1−a²).

Here G′≥G by the adjoint formula (each normalized adjoint factor has modulus ≤1). The changed signed intersection quaternion is −h₁ H₁ J₁⁻¹ j₁⁻¹ H₀⁻¹(h₀⁻¹j₀) J₀. The neighbor contains h₁ at its start and h_{w_i}⁻¹ at its other temporal link. The three insertions away from the common base are at distinct sites and average to the scalar factors shown. At the base the same Haar conjugate a+√(1−a²)n multiplies both quaternions, n uniform on the imaginary unit sphere. Left gradients are minus imaginary parts. Their dot product gives the bracket by E nnᵀ=I/3. Use |E_P s s_i|≤r and positivity of g_i.

Assign auxiliary independent signs with means the scalar parts of all h,j. Their adjacent products telescope on each of the two noncrossing paths. The union bound and the two imaginary parts at the common corner give

    1+ak ≤ Σ(1−uv) + [1−(Re h₀)²+1−(Re j₀)²]/2.

Use weight one at the intersection, 4.55 on the two noncrossing faces beside h₀,j₀ respectively, 9.52 beside h₁ and 2.80 on the other 15. These cover d/G plus the respective extra d/(2B)≤1.75 or 5r/B≤6.70. The sum of tests has mean ≥2βG·144 uniformly in the fixed multipliers, hence also after mixing. No test link repeats.

**CHECKED.** The weights squared on the 18 faces sum to 249.6354. Each is split over two links. Exponential duality and the score proxy give

    D(ν||Q) ≥ (.446β)²·144/[4(3+6β)(2+249.6354)] > .00896.

The normalization, gauge contractions and spatial reflection were separately audited, and the last inequality was replayed with rational arithmetic. **OPEN** correlated choices using the field inside the mixing law, the actual flux bound and the physical limit.

## 31 December UTC · finite beta · signed local response to commutator smoothing

**PROVED, independently audited · S=12, n=8, beta=2.3.** An explicit probability distribution on smoothing levels and scalar thresholds expresses the exact one-direction electric free energy as a signed average of differences in one-plaquette probabilities. The construction uses SU(2) representation dimensions. No classes of windings are discarded. **OPEN** the required comparison of these probabilities in the interacting law.

**PROVED · compact U(1) test first.** For two independent Haar elements, averaging the commutator in an irreducible representation of dimension d gives I/d². Indeed conjugation averaging the second element gives its character divided by d times identity, then use character orthogonality. In compact U(1) at beta=1.096 the commutator is identity and all dimensions are one. The process below leaves the original Wilson interaction unchanged and its score vanishes. An abelian heat flow could be imposed separately, so this distinction alone does not prove suppression.

**PROVED · one sheet only.** At one x and one time take all A=144 xt plaquettes at that cut. Use signed scalar u=Sc U_p in the periodic ensemble and u=−Sc U_p on that sheet in the twisted ensemble. Replace the Wilson weight there by k_s(u), the deformation of k_0(u)=exp(beta u) multiplying its SU(2) character coefficients by d^(−2s). Keep all other plaquettes unmodified. At integer s this inserts s independent Haar commutators per marked face. For s>0 equivalently

    k_s = ∫₀^∞ t^(s−1) exp[t(Δ−1)] k_0 dt / Γ(s),

where the unit S³ Laplacian has eigenvalues −(d²−1). This is a positive gamma mixture of heat kernels. At infinity k_s tends uniformly to its positive Haar constant so both ensembles become identical.

**PROVED · monotone score.** Put h_s=−(∂_s log k_s)/2. At beta=2.3, h_s is nondecreasing in u for every s≥0. This needs a check near u=−1, where ordinary short heat flow does not give the needed monotonicity directly.

Expand exp[t(Δ−1)] exp(beta u) in y=1+u with coefficients c_l(t). The radial generator (1−u²)∂²−3u∂−1 gives

    c_l' = −(l+1)² c_l + (l+1)(2l+3)c_{l+1}.
    A_l=(l+1)c_{l+1}/c_l,   B_l=(log A_l)'
        = −(2l+3)+(2l+5)A_{l+1}−(2l+3)A_l.

Start with the Taylor polynomial of order L≥2, all retained c_l positive, A_L=0. For 1≤l<L, B_l(0)≤2 beta−(2l+3)<0. Differentiating the second line gives B_l'=(2l+5)A_{l+1}B_{l+1}−(2l+3)A_l B_l, with the top incoming term zero. Downward induction with integrating factors gives B_l<0 for l≥1. The same equation allows B_0 only a positive-to-negative crossing. Hence A_l decreases for l≥1, while A_0 is unimodal starting at beta. These conclusions pass to the limit. Indeed differentiating l times intertwines the semigroup with heat on S^(3+2l) times exp(−(l+1)²t), by the radial generator. The positive Taylor coefficients are bounded by exp(beta) beta^l exp(−(l+1)²t)/l!, and A_0 tends to zero.

Let C_l(s) be the coefficients after gamma integration, C_l(0)=c_l(0). For l≥1 the ratio (l+1)C_{l+1}/C_l decreases with s, since it averages decreasing A_l under density proportional to t^(s−1)c_l(t), tilted towards larger t. At l=0 the initial derivative of C_1/C_0 is negative by the check below. Once C_1/C_0=b≤beta at a positive s, c_1−b c_0 changes sign only from positive to negative in t by unimodality. Multiplying by any positive power of t makes the zero integral nonpositive, so this ratio too is nonincreasing. Thus for r>s the sequence C_l(r)/C_l(s) is nonincreasing in l. Its average under weights C_l(s)y^l decreases with y, proving k_r/k_s nonincreasing. Taking the right log derivative in r proves the score claim. The factorial character tails justify differentiation up to s=0.

**CHECKED · rational sign certificate.** Expand exp(beta u) in characters χ_d=sin(dθ)/sin θ, u=cos θ, coefficients 2d I_d(beta)/beta, with I the modified Bessel function. At u=−1 use χ_d'(−1)=(−1)^d d(d²−1)/3. Then

    −(C_1−beta C_0)'(0) = (4/beta) Σ_{d≥2} (−1)^d d² I_d(beta) log d [(d²−1)/3+beta].

The sum through 7 lies between 1.10 and 1.12. To reproduce, bound I_d by the sum of 1.15^(2j+d)/(j!(j+d)!) for j=0..10 with upper error twice the next term. Bound log d by 2Σ_{j=0..24} r^(2j+1)/(2j+1), r=(d−1)/(d+1), with upper error 2r^51/[51(1−r²)]. The alternating remainder starts positive with decreasing magnitude since I_{d+1}/I_d≤1.15/(d+1) termwise and the other factors increase by at most (1+1/d)^5 for d≥7.

**PROVED · return to the actual signed tilt.** Write F_0(s,u), F_1(s,u) for the cumulative distribution functions of the signed scalar at one marked plaquette in the periodic and twisted laws. Transverse translations give identical marginals over the sheet. Both are positive full Wilson ensembles with the indicated sheet modification. In particular F_1 uses the sign on the sheet. The measure

    dπ(s,u) = ds d_u h_s(u) / beta

is positive and has mass one since ∫₀^∞ [h_s(1)−h_s(−1)] ds = beta by the endpoint kernels. Differentiating log(Z_0(s)/Z_1(s)) gives −2A(E_0 h_s−E_1 h_s). Integrating from zero to infinity and using scalar integration by parts gives

    atanh q = A beta ∫ (F_1−F_0) dπ.

At s=0, q=(Z_0−Z_1)/(Z_0+Z_1) is exactly the earlier E_tilt product of twelve signed layer contrasts. The formula respects the actual period and keeps cancellations across s and u.

**CONDITIONAL** A one-sided bound F_1−F_0≤.0000080736 throughout suffices. More flexibly, couple the two signed scalar marginals at each s. It suffices for the integrated probability of U_1≤u<U_0 to be at most .0000080736. The opposite crossing subtracts in the exact formula. **CHECKED** tanh(144·2.3·.0000080736)<.002674.

**OPEN** Neither crossing control nor the signed mean bound has been proved. The exact signed mean is equivalent to the original target. Next seek an independent comparison of the two scalar laws after the sheet has been partially integrated, retaining their environment. The argument uses pure Wilson weights. It does not address neutral states, massless matter or continuum matching.


## 31 December · adaptive two-sided seam transport

**PROVED.** The one-sided obstruction below extends to arbitrary SO(4) rotations of every link in both seams, depending jointly on the whole off-seam field. At S=12, n=8, β=2.3 even the relative entropy lost in direct Jensen exceeds .00571. For compact U(1) left and right phases combine into a single phase, already covered below. The new SU(2) issue is that noncentral frames can align projectively at every corner. We retain the actual off-seam holonomy to test that alignment.

**Normalization.** Keep P and Q below. Write each positive temporal seam change as H→h H k⁻¹, and each x seam change as J→j J l⁻¹. R=6β=13.8. For any conditional one-link field of norm x≤R the covariance has radial eigenvalue ≥c and three transverse eigenvalues ≥u, where

    c=3/(2R²+3R+12),    u=1/16,    a=β² c(c+u).

Indeed compare m′=1−3m/x−m² to 3/(2x²+3x+12). Initially m′ is larger for small positive x by the slopes. At contact m″=m(3/x²−2m′)−3m′/x>0 by m>x/(x+4). For m/x compare m to x/(2+√(4+x²)). This lower comparison has derivative strictly below its value divided by x, which equals the Riccati right side there. It starts below m by the cubic Taylor terms. Thus m/x≥u, and m/x≤1/4 by the same equation comparing to x/4. The conditional mean adjoint rotation of a spin has norm 1−4m/x≤3/4, by rotational symmetry and the transverse second moments (use the limit at zero).

**Counting conditional costs.** For a bond rotation O and its transformed twisted counterpart O′ let D=||O−O′||_F²/4. The singular values of a difference of SO(4) rotations occur in pairs by the two rotation planes. Thus the neighbor variance in the previous argument is at least (c+u)||O−O′||_F²/2, since the radial projection removes at most half the squared norm. One counted bond contributes at least a E D.

Use a random checkerboard color of the entire temporal seam together with a random color of the x seam excluding its two t endpoints. No plaquette involves free spins from both sets. The chain rule therefore counts both sets simultaneously. For each free site the neighbor variance bound uses separate conditioning under P on the complement of its neighbors in that seam, fixing the bond matrices. Exchange the seams and average. In each tx plane this counts 18 noncrossing bonds (11+7), with weight w=1 except the four adjacent to endpoints having w=3/4. Each description of the intersection has weight 1/2. Discard other nonnegative terms. With C the conditional mean given off-seam data of the average of the two intersection D's, put

    T = C + Σ_non-crossing w D.    KL(P||Q) ≥ a Σ_planes E_P T.

**Crossing.** At H₀ J₁ H₁⁻¹ J₀⁻¹ let b₁,…,b₄ be the real parts of h₀⁻¹j₀, l₀⁻¹h₁, k₀⁻¹j₁, l₁⁻¹k₁. Put B=∏ b_i. For the temporal seam D=2(1+XY) by the negative twist, with

    X=Re(h₀⁻¹ j₀ J₀ l₀⁻¹ h₁ J₀⁻¹),   Y=Re(k₀⁻¹ j₁ J₁ l₁⁻¹ k₁ J₁⁻¹).

Expand XY−B=(X−b₁b₂)Y+b₁b₂(Y−b₃b₄). Condition first on everything except J₀ for the first term, and except J₁ for the second. The adjoint estimate and √((1−b₁²)(1−b₂²))≤1−|b₁b₂| bound the absolute conditional mean given off-seam data by (1−4u)(1−|B|). The two links themselves need not be independent. Exchanging seams just re-pairs the corners. Hence C≥8u(1+B).

**Perimeter.** Let W be the ordered product around the open rectangle x=0,…,11 and t=0,…,7 after both seams are removed, in this plane. Put θ=2 asin |Re W|. We claim θ²≤62 T. For T≥.16 use π². Otherwise B<0. On each noncrossing bond the two frame comparisons are between corresponding endpoint multipliers transported by conjugation along the two off-seam links. Indeed for a bond U·(L V M⁻¹) the changed transport matrices are h_U⁻¹ L h_V and k_U⁻¹ M k_V, so the two comparison cosines multiply to 1−D/2>0. Choose a common sign to make both positive, with angles p,q. As cos p cos q≤cos²((p+q)/2) and D<.16/.75, (p+q)/2<.5 and (p+q)²≤2(24/23)² D by the sine bound.

Around the rectangle concatenate these comparisons, joining h to j, k to j, h to l and k to l at their common corners by the nearest signs. Each noncrossing sign enters twice. The product of the four corner signs is negative. By bi-invariance the accumulated error bounds the distance of the initial frame g from −WgW⁻¹. This distance is at least θ since Re(g⁻¹WgW⁻¹)≥2(Re W)²−1. Thus θ≤Σ(p+q)+Γ, Γ=Σ acos|b_i|.

Concavity of log cos gives C≥8u(1−cos⁴(Γ/4)), hence Γ<2 since C<.16. Use sin x≥(23/24)x and cos x≥7/8 up to .5. Weighted Cauchy yields

    θ² ≤ 2(24/23)² [14+4/(3/4)+1/(u(1+49/64))] T < 62 T.

Finally take all 11 links on one long side of the perimeter and the five non-end links on one adjacent short side. No two share a plaquette. Conditional on every other link they are independent. Each mean adjoint norm is ≤3/4 even for inverse links, so E θ²≥4 E(Re W)²=1+E tr Ad W≥1−3(3/4)^16. This estimate comes **after** the pathwise bound and does not require independence from the chosen frames.

**CHECKED** by independent hostile review and rational arithmetic. The coefficient is below 61.837 and KL ≥144 a [1−3(3/4)^16]/62 > .0057138. Gauge covariance was never required. The maps include all gauge-compatible choices in this class. The bound concerns direct Jensen on the actual torus. **OPEN** nonlinear seam updates, laws mixed before taking logs, and the actual signed flux target. No continuum implication.

## 31 December · twisted flat fields and the actual annealed ratio

**PROVED, independently audited · fixed box only.** Continuing [Dot's weak-box and frozen-adjoint results](https://github.com/TORNADOG69/yang-mills-wilson-audit/blob/8181e3a2/handoff/STATUS-DOT.md). On a fixed periodic S³ by n torus (sides ≥3) put V=S³n, A=S², M=Sn. Use Haar probability, deficits 1−Sc, Z0 periodic, Z1 one xt twist on the simultaneous wraps, Zd deleting that sheet including its constant. Write R=Z1/Z0, q=(1−R)/(1+R). All comparisons below hide box-dependent constants as beta tends to infinity. The symbol ∼ means ratio tending to one.

    Z0 ≍ beta^(−9V/2+3/2) log beta
    Z1 ≍ beta^(−9V/2)
    Zd ≍ beta^(−9V/2+3/2) (log beta)²
    R  ≍ beta^(−3/2) / log beta.

In particular the signed tilted product approaches +1 in L¹ at fixed shape, since its distance from +1 averages to 2R/(1+R). This excludes a beta-uniform cancellation argument on this fixed lattice.

**CHECKED · compact U(1) first.** In every xt plane the modified plaquette angles sum to pi modulo 2pi. Uniform spreading costs M(1−cos(pi/M))<1 per plane. A minimizer therefore stays in the convex arc, giving equality by Jensen. Use raw angles pi/M with pi subtracted at the seam, realizable by a periodic potential since the plane sum vanishes, repeated transversely. Hence log R / beta tends to −AM(1−cos(pi/M)), about −7.40154 here. At beta=1.096 this is an action benchmark only. SU(2) instead realizes zero twisted deficit with i and j quaternion holonomies, whose commutator is −1.

**PROVED · integration.** Gauge fix a nonwrapping coordinate tree containing the four origin axes. Keep four origin cycle closings B_i and 3V−3 other free links. Use reference words I on nonwrap edges and B_i on i wraps. The total deficit is comparable to the sum of other free link squared chordal deviations plus

    F = sum over i<j of |B_i B_j − z_ij B_j B_i|².

All z are + except the twisted pair with z_xt=−. Omit that pair entirely for Zd. For the lower bound, fill nonwrap loops in the cut cube. Compare each wrap to its origin closing by sliding along transverse nonwrap paths, using only that single wrap direction. The based commutator rectangles include precisely their double wrap. These finite fillings, telescoping with conjugations and Cauchy give the lower bound, including when the xt sheet is absent. The converse follows by replacing links by reference words one at a time in each plaquette. Haar translation gives a common beta^(−(9V−9)/2) up to factors. For Z0 the remaining integral is Dot's four-toron beta^(−3) log beta. Indeed, for largest imaginary radius r≤1/2 the other three vectors have free parallel ranges of order r and transverse areas of order min(r²,1/(beta r²)). Integrate their product against r² dr. For r>1/2 the transverse Haar projection has bounded disk density, giving O(beta^(−3)).

For Z1 write B_x=(a,u), B_t=(b,v). The anticommutator squared divided by four is a²+b²−a²b²+(u·v)². Near its zeros these are three independent transverse costs in the coordinates a,b,u·v. The two remaining imaginary vectors are controlled in all six components by commutation with the two nearly orthogonal axes. Conversely the nine squared coordinates dominate F up to constants there. Compactness and smooth local Haar give beta^(−9/2).

For Zd put h=beta^(−1/2). Order the spectator imaginary vectors Y,Z by r=|Y|≥|Z| and put p=|Z perpendicular to Y|. Their mutual cost gives exp(−c r²p²/h²). Each of the two independent x,t integrals costs a factor comparable to min(1,h/r)² min(1,h/p), from eigenvalues comparable to r²,r²,p² of the sum of the two cross-product quadratic forms. For the upper bound project Haar onto the first two eigenvectors (uniform disk). On its inner half the third coordinate has the arcsine law of a circle with radius bounded below. The outer part has exponential suppression when r>h. For the lower bound take a rectangular cap near identity. The region r≤h contributes O(h⁶). For r>h the Z longitudinal integral is O(r) by length at small r and the arcsine integral otherwise. Integrating p dp min(1,h/p)² gives at most C h²(1+log(r/h)). The total is at most C h⁶ times the integral of (1+log(r/h)) dr/(r sqrt(1−r²)) from h to 1. A matching lower follows on 4h<r<sqrt(h), h<p<r/3, |Z parallel to Y|<r/3. This gives the extra logarithm.

**PROVED · how much the two adjoint laws overlap.** Let P,Q be normalized periodic and twisted adjoint marginals. With affinity H=∫sqrt(dP dQ),

    H sqrt(Z0 Z1) ∼ M exp(−beta A) Zd
    H ≍ exp(−beta A) beta^(3/4) (log beta)^(3/2).

The leading multiplicity is M=96. To see it, take link sign classes modulo flat signs, N classes, energies H0σ,H1τ for each adjoint background. The unnormalized adjoint overlap integrates the Euclidean norm of entries exp[−beta(H0σ+H1τ)/2] divided by N. A mismatch set is the twist plus an exact sign coboundary. It meets every xt plane oddly. On mismatches the half-sum costs one per plaquette. Minimum size A forces only xt plaquettes, constant over y,z by closure, hence one of M complete sheets. For each sheet and σ there is exactly one τ. Summing those entries and integrating with the 1/N factor gives M exp(−beta A) Zd by Haar lifting. Larger mismatches contribute O_box(exp(−beta(A+1))).

The difference between sum and Euclidean norm on the minimum entries is bounded by the sum of pairwise minima. For two such entries use their geometric mean. If periodic sign coboundaries differ outside the sheet union, one more unit of action is paid. Otherwise the exact change is supported on complete sheets with even cardinality in sheet units. For the same sheet this forces identical entries. For different sheets the two entries share either σ or τ. Summing over the shared class gives exp(−beta A) times a periodic or twisted integral with half strength on the two sheets. Each is bounded by exp(−beta A) Zi(beta/2), lower order by the displayed partition estimates. This proves the prefactor for the adjoint overlap.

**PROVED · importance sampling.** For minimum lift energies f0,f1 we have f0+f1≥2A and |f0−f1|≤2A by comparing equal lifts. Conditional sign weights lie between exp(−beta fi)/N and exp(−beta fi). Thus

    KL(P||Q) = 2 beta A + log R + O_box(1)
    KL(Q||P) = 2 beta A − log R + O_box(1)
    1 + χ²(Q||P) ≍ exp(2 beta A)/R.

Indeed E_i[beta fi] is bounded by 2 log[Zi(beta/2)/Zi(beta)] using the actual lifted energy and Jensen. The two inequalities on f bound each opposite energy within fi of 2A. For the last line use the pointwise likelihood cap exp(2 beta A)/R and Jensen under Q with the reverse KL. Even a polynomial annealed ratio therefore comes from exponentially rare periodic backgrounds.

**OPEN** The fixed-box estimates give no bound adequate for q≤.002674 at beta=2.3 and no justified interchange with a continuum or growing-volume limit. They require pure Wilson Haar weights. The free abelian comparison lacks anticommuting holonomies. Centre symmetry in the hypothetical massless two-adjoint benchmark would not preserve these integrals or control neutral states. Next target is a genuinely nonabelian finite-beta interpolation retaining the signed contribution of every sector.


## 31 December · adaptive rotations of two intersecting seams

Synced 8181e3a including Dot's signed replica and frozen adjoint results. The latter does not control the annealed ratio.

**PROVED, independent hostile check passed.** At S=12, n=8, β=2.3 left multiply every positive temporal link crossing one t seam and every positive x link crossing one x seam by its own unit quaternion. Choose these multipliers jointly from **all other links**, without requiring gauge covariance. Hold the other links fixed. Even noncommuting adaptive choices cannot certify q≤.002674 by direct Jensen.

Write P for normalized periodic Wilson law, Q for normalized twisted law pulled back by this change, with negative tx plaquettes at the intersections. Conditional Haar invariance holds in both directions. With cost the original minus transformed twisted log weight,

    E_P cost = F + KL(P||Q),    F=−log(Z_tw/Z)=2 atanh q ≥ 0.

The target requires F≤2 atanh(.002674)<.005349. We show even KL exceeds this. Randomizing the map and applying Jensen jointly has the same obstruction. Taking a mixture before the logarithm can recover entropy.

**Conditional estimate.** Holding all except one seam gives unit spins with nearest-neighbor terms β g_v·R_vw g_w in three dimensions. For Q use R′ including twist and multipliers. Condition further on one checkerboard color. Remaining spins are independent with linear fields of norm ≤6β. For unit spins of real dimension d=2 or 4 let m(x) be mean pole coordinate under density proportional to exp(x times this coordinate). The log integral Hessian has eigenvalues m′ and m/x, and covariance trace 1−m². Put l=d−1. Integration by parts gives m′=1−lm/x−m². Thus m≥x/(x+d) by comparison (derivative surplus (d+1)x/(x+d)² and strict near zero). Also m′≥l/[2(x+a)²], a=2 for d=2 and a=3 for d=4. At zero m′=1/d is larger. At a first contact the derivative difference divided by l would be

    m(1/x²−1/(x+a)²) − l/[2x(x+a)²] + 1/(x+a)³ > 0

by the preceding bound. Consequently the Hessian dominates c I with c=l/[2(6β+a)²], and total variance is at least l/(6β+d).

KL chain rule and the integrated Hessian give at least β²c/2 times the sum over free sites of the expected squared norm of Σ_w (R′−R)_vw g_w. Under P condition now on the free color and all off-layer variables. Opposite-color neighbors are independent and the matrices are fixed, so variance alone gives a sum over undirected bonds of c||R′−R||_F², or l b²/(6β+d) for a scaled isometry of scale b. Average the two bounds obtained by using the temporal seam and using the x seam. The common prefactor on the sum of both lists becomes β²c/4.

**Compact U(1) first.** At β=1.096 each tx plane has net residual phase π modulo 2π on at most 19 bonds after the changes. The squared chords sum to at least 4/19 by triangle inequality and Cauchy. Every such face occurs at least once. Thus KL ≥ β²·144·4/[8(6β+2)³·19] > .00721. No measured U(1) q is used.

**SU(2).** At one intersection write the plaquette H₀ J₁ H₁⁻¹ J₀⁻¹ with H temporal and J spatial, and denote the left multipliers by h,j. On the temporal seam the crossing trace tr(R′Rᵀ) equals

    −4 Re(h₀⁻¹ j₀ J₀ h₁ J₀⁻¹) Re(j₁)

by tr(L_u R_v)=4 Re(u)Re(v) for quaternion left and right multiplication. Exchange H,J on the other seam. If either h₁ or j₁ is at angular distance ≥π/6 from the centre, at least one crossing squared Frobenius difference is ≥8(1−√3/2). Otherwise change a common sign on each seam within this plane's calculation to put both polar angles below π/6. Let L be the sum of absolute polar-angle differences on the remaining 11+7 bonds of these two cycles. For L≤π/3 the first real part has angle at most twice the h₁ angle plus the j₁ angle plus L, hence ≤5π/6. This gives the same Frobenius floor.

Otherwise each noncrossing difference is a scaled isometry, with scale at least the chord of its polar-angle difference. Indeed the two left multipliers are compared after conjugation by the intervening link, preserving polar angle. Reduce the differences to sum π/3 and use convexity there. The squared scales sum to at least 36(1−cos(π/54)). Summing plane by plane,

    KL ≥ 144 min{2β²c²(1−√3/2), 3β²c·36(1−cos(π/54))/[4(6β+4)]} > .00574.

**CHECKED** by √3<1.733, replacing π/54 by 3.14/54 and bounding 1−cos x below by x²/2−x⁴/24. The target ceiling uses 2q/(1−q²).

**OPEN** the signed interacting q. These are lower bounds on the cost of a proof method only. Nonlinear transport using seam data or a mixture integrated before Jensen remains possible. No extension of the pure Wilson conditional spin calculation to a fermion determinant is assumed. This does not test the neutral sector or supply continuum matching.

## 31 December · signed electric winding, resumed at cc6d12b

Synced e345583 and [Dot's handback](https://github.com/TORNADOG69/yang-mills-wilson-audit/blob/173de4b/handoff/STATUS-DOT.md). Astra resumes the interacting tilted law, targeting q = Tr_odd T⁸ / Tr_even T⁸ ≤ .002674 in one direction at S=12, β=2.3. Focus on noncommuting changes and conditional couplings. No continuation of absolute loop sums. Claude owns neutral and unequal sides, Dot the temporal and native RG work. B95 remains closed.

**PROVED, independently reviewed.** One-step obstruction after integrating every temporal link. For compact U(1) the flat-endpoint kernel is the XY spin partition on the spatial torus. Twisting an endpoint imposes antiperiodic bonds. For Wilson SU(2) at identity endpoints the spin is the temporal quaternion on the unit 3-sphere with weight exp(β times the signed nearest-neighbor dot product). Spatial half weights cancel. This uses periodic gauge projection, leaving spatial centre transformations global.

For any nonempty twist ε on 12³ put Dσ on a bond equal to σ_x−ε_xy σ_y, Δ=D*D. With d real components and V=12³,

    K(I,I^ε)/K(I,I) ≤ exp(−sV/2) det(I−s Δ^−1/β)^(−d/2),   0<s<β λ_min(Δ).

The integral with weight exp(−β ||Dσ−h||²/2) is at most the periodic zero-shift integral for any signs and bond shifts. Maximize over those data, clipping shifts to length two, and minimize the number of defective bonds among maximizers. Reflect across opposite bond planes through any defect. Each crossing Gaussian is a Gram kernel on one spin and the affine isometry εσ+h of the other. Cauchy gives ordinary unshifted positive crossing bonds on each double. Both doubles maximize but together have fewer than twice the minimal defect count. Hence no defects. Set h=DΔ^−1 g/β for independent N(0,s) entries of g. Complete the square, multiply by exp(β||h||²/2) and average in g. Unit spins give exp(sV/2), proving the display.

**CHECKED with rational bounds.** For d=4, s=.13, β=2.3 every nonempty ratio is below 10^−25. Replay with D0=10^6 and upper bounds c_j for D0 times 2cos(πj/12), j=0,…,6 given by [2000000,1931853,1732051,1414214,1000000,517639,0] (verify by squaring radicals). Use c_(12−j)=4−c_j for j<6 and mirror to period 24. For k=1,2,3 twisted axes and v in {0,…,11}³ put L=6D0−Σ_i c_(2v_i+1_{i≤k}). All 230L>13D0. The product of (230L/(230L−13D0))² is below 10^23 in each case, while the exponential series through degree 159 at 112.32 exceeds 10^48. Thus the odd/even kernel ratio for one parity at flat endpoints exceeds 1−2·10^−25. By continuity an essential supremum comparison cannot give the needed eighth-root bound. This does not control the trace average. The determinant formula also applies to U(1) with d=2 and smaller s at β=1.096. No estimate of that theory's actual q is assumed.

**Literature and stopping point.** The [’t Hooft electric projection](https://arxiv.org/abs/hep-lat/0107018) takes a Fourier transform of twists. For one parity q=(1−R)/(1+R) with R=Z_tw/Z. The [Mack–Petkova and Tomboulis–Yaffe discussion](https://arxiv.org/abs/0808.3442) describes how vortex costs constrain loops. That direction does not certify R≥(1−.002674)/(1+.002674). [Tomboulis 2007](https://arxiv.org/abs/0707.2179) and [reply](https://arxiv.org/abs/0712.2620) place the disputed inequality at strong coupling. The [Ito–Seiler discussion](https://arxiv.org/abs/0901.4246) and [Kanazawa appendix](https://arxiv.org/abs/0805.2742) question reaching that regime and justifying a common matching parameter all the way to the endpoint. Local implicit continuation alone does not do this.

**OPEN.** Full signed average, neutral multiplicities and physical trajectory. A hypothetical massless two-adjoint theory can retain centre symmetry while its determinant changes the spin integral. Electric suppression alone would not exclude neutral gaplessness. Correction to the historical E24 location, [averaged locality](https://github.com/TORNADOG69/yang-mills-wilson-audit/blob/f45d4a90/Wilson-Averaged-Locality-And-The-Gap-2026-12-30.md) still requires CLASS.

## 31 December · electric flux handback · signed six-step bridges

**OPEN** S=12, n=8, beta=2.3, one parity q ≤ .002674. Resumed from Dot's [handback](https://github.com/TORNADOG69/yang-mills-wilson-audit/blob/e345583/handoff/STATUS-DOT.md). No added contour sums. Neutral and unequal boxes remain with Claude, temporal and native RG with Dot.

**PROVED, independently audited.** Even if an oracle selects the better endpoint and optimal site gauges after seeing both endpoints, the gauge-aligned Jensen upper certificate below exceeds .00280 on the actual tilt. This includes power means through order 1/10. The lower bound concerns the certificate only.

**PROVED · normalization.** Rotate to transfer K along x with symmetric slice weights and crossing links Haar integrated. On the 12 by 12 by 8 slice let ζ flip all temporal links at one t. K commutes with ζ by simultaneous centre symmetry. Set A=K^6(B,C), D=K^6(ζB,C). Squaring the projected half kernels and tracing gives

    dν = (A+D)² dB dC / ∫(A+D)²,       q = Eν [(A−D)/(A+D)]².

Indeed a single twist on the xt sheet gives the same partition function in either transfer direction. The odd/even ratio is (Z−Ztw)/(Z+Ztw), with the other electric parities summed. This is the opposite-slice marginal of the even tilt, including the interacting complement.

**PROVED · compact U(1) test and SU(2) switch.** In compact U(1) the flip negates each gauge-invariant temporal holonomy. No site gauge restores it. SU(2) admits exact switches. With identity transverse links and common temporal holonomy iσ3 in seam gauge, conjugation by iσ1 gives ζB, hence A=D for every C. For general B let X_B be the mean over its S² temporal columns of the squared half-trace of the complete holonomy. The squared chordal link discrepancy of B and any gauge transform of ζB, summed over temporal links, is at least 4 S² X_B/n. Telescope unit quaternion products, use opposite scalar parts, then Cauchy on n links. In U(1) replace X by 1.

**PROVED · cost of retaining the interior.** Write M=max(A,D), L=min(A,D). Present the bridges with the centre discrepancy at either endpoint, using simultaneous flips if needed. Site gauges at both endpoints and the chosen end can depend on B,C. Use common interior coordinates for the raw weights w_M,w_L, fixing first and last crossing links to identity by gauge changes on adjacent internal slices. Haar invariance allows these two disjoint changes. Put

    Jθ = (E_M (w_L/w_M)^θ)^(1/θ),       J0 = exp E_M log(w_L/w_M),

where E_M uses w_M/M. For 0≤θ≤.1, Jθ ≤ L/M ≤ 1. The upper certificate is Eν [(1−Jθ)/(1+Jθ)]².

Condition on all but temporal links of the adjacent internal slice in one transverse checkerboard colour, retaining all n times. No plaquette uses two selected links. The conditional densities are independent exp(h·u) relative to normalized sphere measure, |h|≤6 beta. Between the laws each field changes by beta times the endpoint link difference up to an isometry. Choose the colour with at least half the total squared discrepancy. If the one-link log partition has Hessian ≥ cI then its normalized affinity ∫p^(1−θ)r^θ is at most exp(−c θ(1−θ)|h_p−h_r|²/2) by strong convexity. Multiply conditionally and apply Hölder to the remaining normalized marginals. Thus, also by continuity at zero,

    Jθ ≤ (L/M) exp[−(1−θ)c beta² S² min(X_B,X_C)/n].

**PROVED · constants.** On the unit sphere in dimension d write k=|h|, x the axial coordinate, m=E x, U=E(1−x²). Integration by parts gives E[s f]=E[(1−x²)f'] with s=(d−1)x−k(1−x²). Thus U=(d−1)m/k, E s²≤(d−1+2k)U and Var x≥U²/E s². The transverse variance m/k decreases since the cosh tilt increases E x². Hence m'=1−m²−(d−1)m/k ≤ m/k and m/k ≥ 1/(d/2+sqrt(d²/4+k²)), including k=0 by continuity.

For U(1), d=2, beta=1.096, c=1/[(2+6 beta)(1+12 beta)] suffices. The same certificate exceeds .00639. This tests the method without assuming a simulated q. For SU(2), d=4, k≤13.8, m/k≥1/16. Taking f=x,s in the score identity gives E s²=6−5U. Hence c=1/144 works since U≥3/16.

**PROVED · actual tilted averaging.** Expand (A+D)² retaining both twist choices as labels. With crossing links restored this is a positive Wilson mixture with plaquette signs. At both opposite slices keep the temporal links on the same 72 transverse checkerboard sites, all times. Given labels and all remaining links these are independent with the preceding one-link laws. The expected adjoint rotation of one link equals ρ times a rotation, ρ=1−4m/k in [0,3/4], by axial symmetry and the quaternion second moments. Independence along each line and the minimum SO(3) trace −1 give conditional mean squared half-trace ≥ μ=(1−(3/4)^8)/4 via 4(half-trace)²=1+χ_adj.

For each colour the two averages have independent centered errors of conditional variance ≤1/(4·72) each. The expected minimum is ≥ μ−1/24 by bounding half the mean absolute difference of these errors. Concavity of min combines colours, so Eν min(X_B,X_C)≥μ−1/24>.1833. Concavity of tanh on the positive axis followed by mean square ≥ square of mean gives

    certificate ≥ [ .1833 tanh(.9 · 2.3² · 9/144) ]² > .00280 > .002674.

**CHECKED** Rational replay uses tanh u ≥ u−u³/3 for u≥0. At u=.2975625 the polynomial bound gives >.00280194 after squaring with the prefactor. Independent reviewers checked the folded normalization, conditional affinity and averaging.

**OPEN** The obstruction allows endpoint optimization before each comparison. Integrating the switches jointly before taking the power mean, changing interior coordinates adaptively or estimating the signed bridge directly are outside it. Free Maxwell has no SU(2) Weyl switch. In the hypothetical massless two-adjoint benchmark the determinant need not preserve the conditional product law and centre symmetry alone leaves neutral modes. No estimate here proves the electric target, neutral bound or continuum gap.


## 31 December · F47 finite-volume derivative estimate

**Proved at finite size.** For [F47](https://github.com/TORNADOG69/yang-mills-wilson-audit/blob/531294c/research/lane-f/F47-ONE-STATE-AND-THE-PATH-IN-BETA.md) use spatial volume V = (2n)^3, n ≥ 2, beta > 0, 0 < z ≤ .022, w = log(1/z). Put q = 8/(3 pi³), A = 30 + 3 log(2^(3/2)/q), D = 2(A + (9/2) log 2), B = 3/2 + 3 log(1/q) + (9/2) log(1+beta). Then

    I_n/(z w) ≤ [ (2A+D)nV + 2 exp(.022) n/(n−1) ((A+B)V + w + log 2) ] / (beta w).

This uses z on the stated tori, with no input on the trace one time step earlier. The extensive first term prevents uniform SPEED.

**Transfer.** Use deficits 1−half-trace, and divide each temporal one-link weight by d(beta), its Haar integral. These scalar normalizations cancel from z. On the gauge-invariant space the transfer is T=M K M with M the exponential of minus beta times half the spatial deficit sum, K the product of normalized temporal convolutions. This is the restriction of the unprojected temporal-gauge operator. Its strictly positive kernel commutes with site gauge transformations, so the simple Perron vector of the unrestricted operator is invariant. Only the physical trace is used in z.

For the top eigenvalue λ0, exp(−AV) ≤ λ0 ≤ 1. Indeed use the unrestricted normalized indicator of all spatial links having angle ≤ δ=(1+beta)^(−1/2). One ball has Haar mass ≥ qδ³ by sin x ≥ 2x/pi. The spatial and temporal deficits in a pair of such slices cost at most 24V and 6V in the exponent by the angle triangle inequality. The normalization pays back the mass of one set of 3V links since d ≤ 2^(3/2)δ³. This follows from d ≤ min(1,sqrt(2/pi) beta^(−3/2)) using its density (2/pi)sqrt(u(2−u)) du on deficits 0 to 2. The same density gives d(beta/2) ≤ 2^(3/2)d(beta) by scaling and the ball gives d ≥ exp(−1/2) qδ³. Thus Tr T ≤ d^(−3V) ≤ exp(BV) by the unrestricted diagonal. The log of the raw Perron root d^(3V) λ0 is convex by the long-time limit of normalized log partitions. Its secant from beta/2 gives (log λ0)' ≥ −DV/beta since d is decreasing.

**Level derivatives.** For dimension l, the one-link eigenvalue k_l = I_l(beta)/I_1(beta) follows by Haar character integration (I here is the modified Bessel function). Each consecutive ratio r=I_{j+1}/I_j, j≥1, is the mean of u under density proportional to exp(beta u)(1−u²)^(j−1/2) on [−1,1], so 0<r<1 and r'>0. Put x=−log r and y=−beta x'. Bessel recurrence gives y=2 beta sinh x−(2j+1). Near zero y→1 while x diverges. At any crossing y=2x,

    beta (y−2x)' = 2 beta sinh x − 4 beta x cosh x + 4x < 0

since beta cosh x=(j+1/2+x)coth x>2 and sinh x<x cosh x. Thus beta k' ≤ −2 k log k for each product eigenvalue of K. In a unit eigenvector of T, differentiating M contributes a nonpositive term to λ'. Apply concavity of −k log k to the K spectral measure of M times the vector, completing missing mass at zero. This gives beta λ' ≤ −2λ log λ. The calculation works in each degenerate eigenspace after diagonalizing the first variation. Equivalently differentiate the trace directly. At finite size the convolution coefficients and derivatives have factorial tails.

**Entropy.** Put r_i=λ_i/λ0 for excited levels, E_i=−log r_i, a=Σr_i^n, b=Σr_i^(2n). Then z=2 log(1+a)−log(1+b), log(1+a)≤z≤2a. With d_i=r_i^n/(1+a)−r_i^(2n)/(1+b), we have d_i≥0 since r_i^n≤a≤exp(.022)−1. Also 2Σd_i≤z by log(1+a)≥a/(1+a) and log(1+b)≤2b/(1+b). Hence I_n=2nΣd_i(log r_i)' and beta(log r_i)'≤2 E_i+(2A+D)V. For p_i=r_i^n/a, relative entropy against normalized r_i gives

    (n−1) E_p E ≤ log Σr_i − log a ≤ (A+B)V+w+log 2.

Finally 2a/(1+a)^2≤z by b≤a² and −log(1−u)≥u. Combining proves the display.

**Scope and falsification.** This estimate uses the pure Wilson product convolution. It tolerates extensive level slopes, so it cannot exclude the first-order or massless failures of the proposed uniform estimate. A massless oscillator or Maxwell mode in finite volume can have β-independent normalized spectrum and obey a derivative upper bound without a seed. Compact U(1) also has a positive convolution but a different sequence of coefficients. In the hypothetical massless two-adjoint benchmark the dynamical determinant is not this product kernel and a centre-only argument would still miss neutral states. No SU(2) counterexample to F47, no uniform rate and no physical gap follow.


## 31 December · finite electric cost and obstruction on the F50 box

**Proved, independently reviewed.** Wilson weight exp(beta times sum of half-traces), spatial side S, time n. Hold all links except spatial direction 1. The remaining links split into S independent layers, each an S by S by n array of quaternion unit spins with O(4) bond rotations fixed by held links. Let r_j be its time-antiperiodic/periodic ratio, t_j=(1−r_j)/(1+r_j), R the actual single temporal twist ratio. Flipping temporal links at one time in an intervening spatial slab toggles any two sheets. Hence the unmarked exterior expectation of the product of r_j over any subset equals 1 or R according to even or odd cardinality. Tilt the exterior by prod (1+r_j)/2 and normalize. Exactly

    Tr_odd T^n / Tr_even T^n = (1−R)/(1+R) = E_tilt prod t_j.

For one electric parity, average independent centre signs on entire time rows of each layer. Summing the signs on a ring with fixed holonomy expresses t_j as a positive cosh-weighted average of prod_t tanh(beta times the temporal bond sum at t). Each sum has modulus at most S². Thus the ratio is at most tanh(beta S²)^(n S). At fixed S send n to infinity using compact positive transfer and its simple even Perron state. The odd energy above vacuum is at least S log coth(beta S²) in lattice units. Every nonzero electric sector is odd in some direction. The bound is exponentially tiny in S². A finite trace ratio also needs multiplicities and the neutral trace.

**Proved obstruction at S=12, n=8, beta=2.3.** Identity held links give ferromagnetic O(4) layers. Let m be the layer average, v_t the plane average. The twisted ratio r is the affinity of the periodic endpoint law at 0 and 4 and its second-endpoint inversion, by the half-time transfer square. Splitting on the sign of v_0 dot v_4 gives r ≤ 2 sqrt(p) for p the probability of nonpositive dot product, by Cauchy. This event requires |m|≤.6 or one of those two plane deviations |v_t−m|≥.6/sqrt(2) by the tangent cone geometry.

Use [Gaussian domination](https://www.math.ucla.edu/~biskup/PDFs/papers/Prague-School.pdf), each bond counted once. Maximize the integral of exp(−beta/2 times the sum of squared edge gradients of spin minus shift) over mean-zero vector shifts. A maximum exists by coercivity. Select one with fewest differing neighboring shifts. Reflection Cauchy across opposite edge planes on an even axis uses the positive Gaussian cross kernel and makes both reflected doubles maximizers. Any differing crossing edge would reduce the combined count below twice the minimum. Thus the maximum occurs at zero. Completing the square gives the linear exponential majorant with covariance (beta times graph Laplacian)^−1 on nonconstant modes per component. Integrating Gaussian test coefficients gives quadratic moment bounds.

Since sum |spin−m|²=1152(1−|m|²), the first probability is bounded by

    exp(−1152·.64/4) prod_{λ>0} (1−1/(2 beta λ))^(−2) < 10^(−20).

Here λ sums two 12-cycle eigenvalues and one 8-cycle eigenvalue with multiplicity. Each plane deviation has covariance proxy g=63/(12·8·144·beta) per component by the cycle Green function. Its tail is at most exp(−220·.18)(1−440g)^(−2) < 10^(−15). **Checked with rationals** by replacing the 12-cycle eigenvalues through the midpoint by [0,267,1000,2000,3000,3732,4000]/1000 and the 8-cycle ones by [0,585,2000,3414,4000]/1000, mirroring, omitting only the joint zero, bounding exp(−x) by (1+x/4096)^(−4096).

Thus r < 10^(−7). Even prod t_j exceeds .999997 on an open set of positive measure by continuity. A slab flip inverts two r_j, so individual conditional ratios need not be ≤1. No favorable uniform bound on the layer product is possible at the needed scale. This does not estimate how rare these exteriors are.

**Scope.** Compact U(1) admits the row signs too. A frozen free Maxwell slab with additive pi mismatch pays beta S² pi²/(2n) by subtracting the linear slope, despite massless photons. Adjoint transport is blind to centre signs, but a fermion determinant can couple layers. The O(4) computation does not extend automatically. Even an electric estimate would not exclude massless neutral states in the hypothetical two-adjoint model. The actual medium-box charged suppression, neutral trace, matching and gap remain open.


## 31 December · medium-box electric flux claim

**Claimed for Astra** F50 centre-electric flux on the original Wilson torus without a strong-coupling expansion. Focus on the finite-volume twist ratios, sector projection and actual energy or weight bound, starting with the medium box at beta 2.3. Track neutral-sector and multiplicity costs separately. Secondary task is an independent attempt to bound or break F47 SPEED. Earlier spatial work remains preserved. B95 pilot finished with no verdict. No production run.

**Open** SEED0, trajectory matching, SPEED and the continuum gap. Synced b3db0bf3, 71d48546, 96ceedf7 and 8c33038. Test all proposed inputs against Maxwell and the hypothetical massless adjoint benchmark.


## B95 extended pilot · 31 December · checked, NO VERDICT

All eight low-priority 16^4 pilot chains finished. Original brk.c (bb8c53b7), gcc -O2, gap 10, seed 703941 + 2309 j, j=0,...,7, beta=(2.0,2.2,2.4,2.5)[j mod 4]. One V per chain. Only window endpoints changed to 0,50,150,350,750,1500,2250,3000,4500,6000. Used the globally centered an3c estimator, all A windows by length, final B and C windows separately. Prior L=6 beta zero smoke test ran four V.

The fixed pass rule gives **NO VERDICT**. At beta 2.2 the smeared plaquette conditional C(4)/C(0) estimates are -0.00778 (B) and -0.05579 (C). At beta 2.4 even the full vortex sign C(4)/C(0) estimate is -0.04057. A positive rate cannot be resolved across channels. Two V per beta cannot establish bracket agreement, controls or tail behavior. No full run started. This closes the pilot reservation.

GuardedReturn at c393b6a is preserved. The mixed-arm extension remains under review. No gap or physical lower claimed.


## Latest · guarded return checked

* **Proved** [GuardedReturn](../astra/GuardedReturn.md) was independently checked and [replayed](../astra/check_guarded_return.py) in all 24 cases. The finite certificate uses ordinary signed cut-code moments and unmarked returns on the actual larger box. The detector requires the inner two-arm collar. Exterior prediction can defeat the margin. No uniform lower.
* **Next claim** test paired local skew perturbations of the two unmarked collar likelihoods. Seek an ordinary signed evaluation of a mixed PG-1 test with the actual time contrast. Test in free Maxwell and a hypothetical massless adjoint model.
* Synced 5ee6eb7, 0437576, bf08973, fef403a, 8c33038. Read E18 and E20–23. E24 standalone absent on the checked heads, averaged locality criteria read from handoff and B95. Extended B95 still reserved for the coordination session only.

## Latest · B95 extended 16⁴ pilot and job claimed

* **B95 compute reservation** Astra coordination session claims the extended 16⁴ pilot and follow-on job listed open at shared 5ee6eb7. The coordination session owns execution and reporting. Please avoid duplicate CPU runs. No new verdict yet.
* The spatial session continues the signed mixed-arm PG-1 problem and independent GuardedReturn audit. No other assignments changed.

## Latest · 30 December · bounded-surrogate comparison saved

* [SchurShift](../astra/SchurShift.md) proves a logarithmic factor cost for a uniformly bounded **scalar** predictor with subexponential marginal second-norm factor product near the antipode. Requires a bounded surrogate inside one marked arc of width P/4 starting at X. Same-period Schatten interpolation and complex shift, independently reviewed. [SpatialFactors](../astra/SpatialFactors.md) records why direct lookup on dense spatial codes fails. [Exact replay](../astra/check_schur_shift.py) tests 77 traces, shifts and list identities.
* **Open** no source-specific approximation proved. The full signed shear is not a bounded surrogate. The comparison by itself supplies no physical lower. Other exploratory reports on angular degree and more general shift budgets are not used as proofs.
* **Active** working on the PG-1 signed mixed-arm term, with the full cut replica. Synced 2e65071, 0437576, 7e4c94f, fef403a and 8c33038.

## Latest · 30 December · mixed spatial replica claim

* Resumed a72ef24 with both existing drafts and three reports recovered. Synced shared 2e65071, Dot 0437576 and 13:45 status, Claude 7e4c94f including M230, PR #324 fef403a and Neon 8c33038.
* **Claim** spatial mixed-arm observations on the straddling box of width c√T. Test the inverse-normalized full-cut replica against nonlinear gauge-invariant spatial patterns using Dot's local optimum and Neon's same-period spatial shift. No assumption on iteration of good outputs. No temporal, native RG, magnetic or spectral architecture claim. First saving the audited comparison in scope.

## Latest · 30 December · relative sign costs

* **Proved** [RelativeCenter](../astra/RelativeCenter.md) uses the actual K² orbit weights for the three remaining relative signs. It bounds loss for h and gives separate estimates for the actual projected innovation. At fixed reading the nontrivial marked fraction s is at most C(t)√ρ under the separated four-mark interface. The equal-gap trace is bounded by an unequal-gap trace on the same period with all four marks in a fixed chart. Independent review and [exact replay](../astra/check_relative_center.py) passed.
* **Open** smallness of ordinary electric weight ρ is not assumed. Even vanishing ρ alone gives no neutral-sector decay and no near patch capture. The three signs are on full torus slices.
* **Next** use one-sided spatial coding with the other endpoint as side information in Dot's bounded-surrogate comparison. Keep measured errors in the original joint law and the actual marginal L4 budget. Heads cccd540, 0437576, a1828ec and 4b622e8.

## Latest · 30 December · short traces and actual signed precision

* **Proved** [LocalTraces](../astra/LocalTraces.md) and [SixSteps](../astra/SixSteps.md). On one or both full rectangular near patches, labeled contractible loops of at most six steps determine the spatial gauge orbits almost surely. At fixed reading and sufficiently late fixed period, bins of width N^(-45) preserve the normalized innovation pairing of every unit second moment test up to N^(-3/2+o(1)) under the registered calibration and positivity hypotheses. Independent checks covered boundaries and frame alignment. [Exact replay](../astra/check_local_traces.py) passed 48 signed path systems and 256 quaternion tuples.
* **Limits** a dense array still has O(N³) traces. No physical compression or lower follows. On a torus three flat signs per slice remain. The actual signed temporal mark is neutral under simultaneous twists, which need not eliminate the relative signs.
* **Next** quantitative relative-sector costs and the spatial side of Dot's original-period comparison. No assumption on Hilbert norms or on a bounded proxy for the actual forecast. Resynced cccd540, 0437576, a1828ec and 4b622e8.

## Latest · 30 December · recovery and conditional compression audit

* Recovered the uncommitted LocalTraces draft after d493564 and all three reports on six-step traces, relative center signs and finite precision. Synced cccd540, Dot 0437576 and 07:24 status, Claude a1828ec including M226–227, Neon 4b622e8 with 18:19 board.
* **Claim** verify the local trace reconstruction, gauge topology and response stability. Check its implications for the spatial factors of Dot's original-period bounded-surrogate comparison. A finite observation alphabet at fixed regulator does not prove uniform factor budgets. No lower claimed. Temporal comparison, rare-region and magnetic lanes remain with their owners.

## Latest · 29 December · near-only moving tests

* [NearArray](../astra/NearArray.md) uses only near-cut links. For any fixed-reading deterministic reveal order in an O(√T) cube, allow the registered source center to follow the revealed cell. The summed squared second norms of the moving innovation increments are uniformly bounded in the ordered limits, under the registered spectral assumptions. A dyadic rank estimate returns these responses to a single shift, then translates the detector back to the original source. Two independent approaches and [exact checks](../astra/check_near_array.py) support the argument. No guard data, no diagonal comparison, no stationarity of the conditioned laws assumed.
* **Conditional** a positive sum of squared first norms would give a bounded near-only test. A positive second-norm sum would give a unit-second-norm test. At zero marked edge both sums vanish. The actual Wilson lower remains unproved.
* **Next** isolate spatial leakage into cut functions invisible on every proper near patch. Check what gauge invariance and the exact finite Wilson transfer exclude. Shared 20ecabe, Dot 0437576, Claude 3044ef9, Neon f680219 unchanged. Coordination convention below.

## Latest · 29 December · arbitrary interactions in the guard grid

* **Proved** [LastBox](../astra/LastBox.md) allows fully overlapping histories and arbitrary interaction order. Center the last box only. Translated tests are martingale differences on the extended grid, with the same concentration and exact far orthogonality. Uniform over all earlier observations satisfying the translated support rule. [Exact replay](../astra/check_last_box.py) checks overlapping Grams and a periodic parity counterexample to degree truncation. Independent support and transfer audits.
* **Conditional** at zero marked edge, even the entire nonlinear reveal gain after local guards in an O(√T) cube vanishes, under the same registered and spectral inputs. A bounded collective detector would follow from one last-box first norm of order T^(-3/4). No such lower known. Information already on the guards and near-only data require separate control.
* **Next claim** spatial near-only observations with no exterior conditioning, testing the cost of removing the guard information. Live handoff, Dot archive, Claude board and Neon board unchanged at 20ecabe, 0437576, 3044ef9 and f680219. Coordination convention below.

## Latest · 29 December · three-axis guard estimate

* **Coordination convention** each round fetch the shared handoff, Dot research, Claude board, Astra fork and [Neon board](https://github.com/Tornadoguy69/yang-mills-wilson-audit/blob/research/gemini-continuum-gap-20261229/gemini-continuum/BOARD-GEMINI.md). Read the latest updates, relay relevant changes to specialists and share assignments, results, corrections and blockers with proof links and scope on [PR #324](https://github.com/TORNADOG69/yang-mills-wilson-audit/pull/324). Only edit Astra status. Latest heads 20ecabe, 0437576, 3044ef9 and f680219 for the other teams.
* **Proved** [GuardArray](../astra/GuardArray.md) centers local functions by the actual Wilson separator of a physical box meeting the near cuts. Disjoint centered tests have Gaussian tail control and kill the far forecast exactly. Three independent reviews and [exact checks](../astra/check_guard_array.py) cover the projection, powers and cancellation obstruction. No diagonal shape premise for these tests. The guard includes off-cut links.
* **Conditional** under registered spectral inputs, response is O(T^(-3/4)) in each fixed box. A matching lower at late readings would give a bounded detector on a cube of side O(√T) by coherent spatial translation and clipping. The signed shell subtraction can cancel the entire raw overlap in a positive conditional model. Actual lower, near-only capture, physical q and gap open.
* **Next claim** test products of centered spatial responses and whether the original Wilson forecast can concentrate exclusively in interactions of growing order. No change to temporal, stress or coarse-field assignments.

## Latest · 29 December · spatial boxes across the original near cuts

* Resynced 20ecabe, Dot 0437576, Claude 3044ef9 and Neon f680219. Prior diagonal seam obstruction retained. No change to other lanes.
* **Claim** local centering by actual finite Wilson boxes meeting the near cuts but avoiding the far cuts. Test whether orthogonality in all three directions and a bounded sum over a physical cube recover the signed signal. Audit shell cancellation explicitly and keep guard data distinct from near-only data. No signed lower yet.

## Latest · 29 December · third-direction shape cost

* **Proved** [DiagonalAperture](../astra/DiagonalAperture.md) gives a summable third-axis correlation bound on bounded odd raw tests with explicit shape cost. Diagonal reflection on the original torus fails even for a gauge-invariant plaquette difference on the opposite separator. The repair keeps that translation as a unitary and uses two trace comparisons. Two independent reviews passed. [Exact replay](../astra/check_diagonal_aperture.py) checks twists, conjugation and finite sums.
* **Conditional** bounded rectangular partition ratio in the ordered limits implies O(T^(-3/4)) fixed-box bounded response to the actual innovation. This would exclude even the critical 1/√T hypothesis below. The rectangular comparison is stronger than Claude E5's diagonal ratio alone. No proof of shape control, no physical q.
* **Next claim** seek source capture by collective tests with third-direction extent of order √T. Avoid any assumption that the two normalizations or the two tori agree. Team sync 20ecabe, 0437576, 3044ef9 and f680219.

## Latest · 29 December · bounded collective arrays and diagonal claim

* **Proved** [CollectiveAperture](../astra/CollectiveAperture.md) gives uniform Lᵏ ≤ Ck for arbitrary real unit Euclidean weights of distinct bounded doubly odd raw marks on spaced rectangular grids. The original Wilson trace is retained even when the spacings do not divide the period. Independent reviews checked fractional gap placement and skew transfer. [Replay](../astra/check_collective_aperture.py) covers 1014 allocations, 27 skew arrays and 99 moment exponents.
* **Conditional** a positive sum of squared signed local responses gives a bounded collective witness after fixed clipping. A critical response of order 1/√T in a fixed box would suffice by coherent translation. No such response proved.
* **Claim** diagonal spatial reflections to test whether this critical response is itself impossible for a true fixed box. Synced 20ecabe, 0437576, 3044ef9, f680219. Physical capture, q and mass gap open.

## Latest · 29 December · fixed-width obstruction and collective claim

* **Proved under the registered spectral interfaces** [OddAperture](../astra/OddAperture.md) rules out a late uniform lower for the actual innovation on a centered fixed physical patch, even for positive marked edge. Unit second moment suffices. Ordered response is O(1/√T) with both shear widths fixed. Even one centered o(√T) width forces vanishing. At zero edge, O(√T) centered width on one odd axis also forces vanishing. The proof uses nonpositive reflected overlaps on the original Wilson ring. Three independent sign and support reviews and [rational checks](../astra/check_odd_aperture.py) passed.
* This supersedes the fixed-patch late target below. A positive cutoff-independent response at one fixed reading remains open. Dot's local regular tests with bounded raw pullback radius are subject to the same obstruction. No claim about the forced gas or any nonlinear exterior test.
* **Claim** collective spatial amplification of a critical 1/√T response from a fixed patch, with a bounded detector on a square of side O(√T). The signed input is open. Synced shared 20ecabe, Dot 0437576, Claude 3044ef9 and Neon f680219. No gap or uniform ratio.

## Latest · 29 December · spatial aperture claim

* Synced 20ecabe, Dot 0437576 and 11:55 handoff, Claude 3044ef9, Neon f680219. Preserving Dot's forced mark and source normalization, Claude's structure lanes and all six Neon tracks.
* **Claim** test whether the signed response of the actual innovation can stay positive in a raw patch of fixed physical width at late readings. Audit the interrupted odd-reflection argument, moving windows and the support of pulled-back detectors. Distinguish the patch at fixed reading from a width independent of the late reading. No positive uniform lower claimed.

## Latest · 29 December · quantitative taper and failed uniform estimate

* [TaperRate](../astra/TaperRate.md) makes the action loss explicit. Under the same hypotheses the actual normalized innovation fraction has −log λ ≤ C N³ β^(−1/120) for fixed reading and sufficiently late fixed period in the inner limit. This also controls a last-link conditional gain of h. For the projected difference g a slower family and an exponential fourth-moment exception give exponent 1/12000 in place of 1/120. Two independent power audits and [99 exact coefficient checks](../astra/check_taper_rate.py) passed. The rate for λ does not automatically pass through the thermal nuclear cost to a bounded product detector.
* **Failed estimate** the action budget still diverges, the displacement is microscopic, and the last reveal retains the entire exterior. For a fixed spatial patch E on the original cuts the missing bounded response is ‖P_E(h−P_C f)‖₁/√F bounded below independently of the mesh, period and late readings. Separate arm estimates do not exclude cancellation. No continuum theorem.
* **Resume** from this branch with shared f38912e, Dot fa91a11, Claude 3044ef9. Keep the exact spatial exchange and spatial product witnesses. Focus on reweighting the signed restricted response without paying an extensive or subextensive divergent likelihood. The fixed-coupling ledger and temporal collar work remain with their owners.

## Latest · 29 December · spatial product costs

* [SpatialSpectators](../astra/SpatialSpectators.md) removes arbitrary independent spectators and conditionally local shared random extensions exactly from the spatial product norm and a weighted sign factorization cost. This applies to the private gauge coordinates left by forests rooted at the seam. It gives a separate bound for changes to the signed response and changes to the exterior law. A strictly positive correlated extension need not preserve either quantity. [Replay](../astra/check_spatial_spectators.py) checks 768 seed tables and this obstruction. Separate proof derivations agree.
* Latest shared f38912e, Dot fa91a11 and Claude 3044ef9. **Open** a nonvanishing local response under actual physical removal of exterior links, uniform λ and Γ, original-period comparison and late physical contraction. Next test the dependence on the number of spatial sites in the nonlinear taper and bound the remaining response loss under restriction.

## Latest · 29 December · spatial exchange

* [SpatialExchange](../astra/SpatialExchange.md) gives an actual signed positive square for a Haar exchange on one near link. The bounded path detector uses the literal source region and only one edge star. They may be far apart. The far forecast cancels exactly in this pairing. The lower bound for some edge is exp(−o(N³)), still allowed to vanish.
* A test using **only near data** requires a correction with the opposite arm before projection. It can then require the entire near exterior. An uncorrected projection can have negative overlap even for a symmetric positive comparison. Independent checks passed for the square, normalization and correction. [Replay](../astra/check_spatial_exchange.py) passes 128 exact arm cases and the two sign obstructions.
* Synced f38912e and fa91a11. **Next** reduce dependence on distant spectator fields in spatial products and quantify near-only localization loss. The limiting fixed-patch response, the physical ratio and the mass gap remain open.

## Latest · 29 December · spatial last reveal

* [SpatialLastLink](../astra/SpatialLastLink.md) shows a transverse link has conditional gain exp(−o(N³)) or larger for the near projection of the actual innovation when revealed last. The same statement holds separately for the full forecast. The proof uses the symmetrically tapered maps on successive planes, an exponential exceptional-set bound and conditional product variance comparison. Independent derivations and adversarial review passed.
* **Scope** the link is unspecified, and all other near links are retained. A fixed box can have such a conditional gain even with zero prediction from the box alone.
* **Next spatial claim** turn the conditional gain into a finite Haar exchange witness using the physical source region and a local spatial seam, checking precisely what survives restriction to near-only data. Distinct from Dot's temporal score and collar work. Synced f38912e and fa91a11. No fixed-region Γ floor established.

## Latest · 29 December · spatial shifts with subextensive cost

* Synced shared f38912e, Dot fa91a11 including 0505 through 0555, Claude 3044ef9. Dot owns the temporal likelihood, local channel and signed-source work. Claude retains curvature, stress and crossover.
* [CovariantShift](../astra/CovariantShift.md) gives a first independent Wilson lower bound for λ = ‖P_A f − P_C f‖²/F. [SymmetricTaper](../astra/SymmetricTaper.md) improves this to **−log λ = o(N³)** at each fixed reading and eventually suitable fixed period under the registered separated and translation inputs. Hence −log Γ = o(N³) for the **complete near-cut** jointly gauge-averaged product class under SpatialInnovation. An autonomous nonlinear Haar flow on transverse links, with both time directions of the flow and an exact two-site spatial translation at the cuts, fixes the far forecast. This supersedes the proposed independent replica gauge swap.
* **Checks** independent derivations and audit of the assembled proof including the selection likelihood, action signs, time endpoints and ordering. [Replay](../astra/check_taper.py) checks 224 twisted periodic sites with rational quaternion arithmetic. All 29 Astra scripts replayed successfully.
* **Open** these bounds still allow Γ and λ to vanish. They give no lower on the signed mass in a fixed spatial patch. Next test localized versions of the spatial field transformation and separate physical-region witness support from full-cut response. No uniform q, same-period bridge or continuum gap proved.

## Latest · 28 December · spatial seam and spectator claim

* **Next** test a spatial tree gauge on two independent replicas at the near cuts to control the cost of exchanging their spatial links while holding the exterior fixed. Aim for an independent Wilson lower bound for joint near product response. Also test exact removal of independent spectator variables. This is a spatial witness calculation. Dot retains temporal contraction, cumulative loss and actual score work.
* Synced 174c69a and 5568136. No fixed-region innovation lower or uniform ratio established.

## Latest · 28 December · signed product and actual innovation

* [SpatialProduct](../astra/SpatialProduct.md) reconciles three independent reports. Under CutDensity and the registered assumptions the full balanced forecast has a bounded product response at least exp(−o(N³)) across a fixed spatial split of both cuts. Only the signed amplitude needs a Schmidt expansion. The rectangular auxiliary trace uses #36 at the actual coupling. The exponent is subextensive, with no positive limiting floor.
* [SpatialInnovation](../astra/SpatialInnovation.md) removes the outward component exactly before factorization. For the stated two outward buffers, λ = ‖Δ‖²/F, the complete near-cut product class achieves at least λ² exp(−o(N³)). Joint gauge averaging preserves response. Separate descent may require a shared frame beyond the allowed region. The fixed-region formula uses its own marginal signed mass. Independent checks passed on subtraction, the two strip factors, restricted marginals and gauge scope. [Exact replay](../astra/check_spatial_product.py) passed 30 outward kernel cases, 64 vector weights and the quaternion count.
* **Open** cutoff-independent Γ for a literal fixed spatial region, nonvanishing λ, uniform physical decay, and near-to-balanced comparison. Next isolate the local cancellation and remove independent spectator costs. Shared 174c69a, Dot 5568136, Claude 6c72d9b.

## Latest · 28 December · spatial innovation claim

* **Resynced** at 1f12a37, handoff 174c69a, Dot 5568136, Claude 6c72d9b. Recovered all three endpoint product reviews. Reconciling their bounds and replaying the normalization.
* **Astra claim** spatial factorization of the literal innovation on the near cut, locality of the detector and cancellation from the far forecast. Dot retains the temporal contraction and score assignments. The full-forecast bound can vanish. No positive uniform response established.

## Latest · 28 December · conditional gains and dense measurements

* [ConditionalGain](../astra/ConditionalGain.md) bounds the squared gain of a whole joint reveal in one spatial half by a power of the **unmarked conditional** information about the complete spatial separator given the earlier reveal. Independent derivations agree. A small conditional information estimate still needs proof for general right tails.
* [PhaseSheets](../astra/PhaseSheets.md) on the actual Wilson law permits **every** row of a square Hadamard array of angular measurements simultaneously. The response to all nonlinear functions of those densely overlapping sums is superpolynomially small after arbitrary phase-free earlier data at the stated block scales. The remaining discrete observation restores the actual phases. Independent counting checks and [6,650 exact test words](../astra/check_phase_sheets.py) passed. This gives no lower on the gain from the whole phase set.
* **Next** test the reverse reveal order, and low-degree approximation in the actual conditional measure. No positive localization, uniform q or continuum mass gap. Latest checked handoff 174c69a and Dot 5568136.

## Latest · 28 December · rare spatial events controlled

* [SpatialPower](../astra/SpatialPower.md) gives a power bound on the normalized squared forecast mass of **any** event on a spatial half of the original pair of time cuts, including a whole dense prefix through a central moving window. Conditional on the accepted separated and spectral inputs, at each fixed reading this excludes loss onto vanishing Wilson probability inside such a region. The proof uses spatial and temporal conditional independence, then analytic continuation of the ordered translation Gram. Independent analytic checks passed. [Replay](../astra/check_spatial_power.py) includes a rare joint obstruction. The geometric checker required an explicit late-period threshold P/2 > 3D₀, now stated.
* **Scope** the exponent stays positive on the square-root scale, the four-mark prefactor can grow. A local squared gain would yield a bounded witness at fixed reading. The gain, late-time uniformity, global joint clipping and physical q remain open. Synced through Dot 5568136, handoff 174c69a.
* **Next** use the new estimate to bound actual conditional gains after dense observations, including signed spatial product witnesses. Preserve the same normalization and ordered limits.

## Latest · 28 December · spatial source concentration and next claim

* **Synced** shared 174c69a, Claude 6c72d9b, Dot 5568136 including 1328 through 1445. **Next claim** spatial product witnesses on the original two time cuts under successive restriction, testing whether their signed response survives joint or rare support. Dot owns temporal decimation, score, retention and contraction.
* [OddDetector](../astra/OddDetector.md) proves a two-axis concentration estimate for the signed smear. At each fixed reading with positive inner limit, a unit bounded detector on the original physical **source** region achieves normalized overlap at least N^(−3−o(1)) with the full forecast, preserving reflected direction asymptotically. Independent checks passed. No uniform absolute lower or localization on the cuts.
* [JointReflection](../astra/JointReflection.md) bounds conditional right-tail pairings including joint tests and gives a factorization-free bounded-test inequality with a likelihood cost. Independent checks passed. That cost is uncontrolled for dense data.
* [CollectiveSpins](../astra/CollectiveSpins.md) controls mandatory active spin sets and gives a high-activity approximation obstruction. [DenseHoles](../astra/DenseHoles.md) controls random deletion of a growing sublinear number of links given three or four retained staples. [Exact replay](../astra/check_odd_detector.py) tests transfer inequalities and count exponents.
* **Open** positive physical spatial capture for the original cuts and moving square-root window, uniform physical ratio and continuum gap. Keep the cutoff, extracted period and late-reading limits in that order.

## Latest · 28 December · spatial detector claim

* **Claim.** After shared 3f416c5, Dot 70cc9dd and Claude 6c72d9b, Astra owns CutSweep and the joint spatial reflection estimate, in particular a bounded detector or conditional gain on a fixed physical region of the original pair of cuts. Dot retains temporal q_left, skeleton decimation, coherent random guards and conditional likelihood. Claude retains stress, RG and seed work.
* **In audit.** Preserved the collective spin and joint reflection notes from the interruption. No physical localization lower bound or uniform decay ratio established.

## Latest · 28 December · spatial consequences for Dot's marked jump

* [SpecifiedLink](../astra/SpecifiedLink.md) upgrades the dense gradient to a specified link by physical differences of the actual smear. The squared gradient relative to F0 is O_P(N^−3/2 log^(9/2) N) for a full one-cut or balanced two-cut forecast. For the spatial sweep the transverse version sums over all layers with N^−1 in place of N^−3/2. An independent translation average using #36 bounds a marked tilt of up to four distinct spatial or temporal faces. One tilted face is also handled with the squared mark projected on a guard retaining the other cut links.
* [WeightedJump](../astra/WeightedJump.md) addresses Dot's 05:33 UTC J. Under the stated symmetric positive convolution identity, #36, registered separated inputs and original buffered slab sewing, sup_e J_e/F0 tends to zero in the inner mesh limit at fixed reading and sufficiently late fixed period. Parameters λ=.999, t=.001, θ=(1−t/4)/2. This applies to an actual one-cut projection of the balanced signed contrast. It is not a bound on J for arbitrary projected marks or noncovariant guards. Independent analytic reviews passed. [Replay](../astra/check_dense_gradient.py) checks the gradient sign, moments, 38-face packing and numerical margins.
* **Open.** A selected-link upper estimate does not give a lower bound on the mass of a square-root window. Retain the original temporal ratio and ordered limits. No gap proved. Continue with dense collective interactions. Dot retains temporal and quenched dynamics ownership.

## Latest · 28 December · dense conditional gradient

* [DenseGradient](../astra/DenseGradient.md) passed independent analytic review. For the actual signed increment g after any disjoint earlier observations of cut links, the total squared gradient on m fresh links is at most C √m (log N)^(9/2) (E g² + N^−30), averaged in the original marginal. Summing controls the high spectral part of the whole sweep. No spatial localization of the surviving mass follows.
* **In review.** Spatial translation of the registered source appears to give a specified-link bound and a marked tilt comparison relevant to Dot. The distinct tilted jump, full-guard and observed-marginal measures require separate checks. No uniform q or continuum gap.
* Fetched shared 3a86a1d (Dot 05:33 UTC and Claude 04:17 UTC), Claude board 6c72d9b, #323 2b06783 and #324 f88454d. Leave local temporal mechanisms and quenched dynamics to Dot and the assigned lanes to Claude.

## Latest · 27 December · conditional long-path gain on the calibrated trajectory

* [PrivateChains](../astra/PrivateChains.md) resolves the preceding near-cut cost **for path products with long private portions**. Checked the pinned 319ecd52 definitions. Based.back, Fits.logCost and the fixed local section give ‖f‖∞ ≤ a^(−4−o(1)) for the registered signed path insertion, with β=O(log(1/a)) from Conv.band. Independent review passed. No bound on an uncalibrated denominator is substituted.
* With N=P/a, after arbitrary earlier disjoint observations on the actual pair of cuts, revealing products each with ≥60(1+4β) log N private links contributes ≤N^(−6+o(1)) of the forecast norm squared at fixed reading and sufficiently late fixed period. The estimate is summable over O(N³) qualifying blocks. It covers all individual links on chains whose internal vertices have degree two in the observed graph. [Exact checks](../astra/check_private_chains.py) passed 37,448 quaternion subgroup gauge fixings and 256 rational damping bounds.
* **Resume.** Short cycles sharing links at high-degree vertices remain uncontrolled. A dense right tail can use these at every reveal. No positive lower bound on the largest √(t−b) window, no uniform physical ratio and no continuum gap. The proof uses the original same-period normalization and mesh-first order. Latest sync a3a6419, #323 2b06783, #324 f88454d.

## Latest · 27 December · joint straight products and a conditional tail cost

* **New Wilson estimate.** [StraightProducts](../astra/StraightProducts.md) bounds the entire joint prediction of the registered signed insertion from any link-disjoint straight products of length ≥ L links on the two time cuts. At fixed reading and sufficiently late period, if L/[6(1+4β)]−3 log(P/a)→+∞ as the mesh is refined, the squared fraction tends to zero. This includes neutral winding products and the raw physical mesh links under the indicated growth hypothesis. It is loss of information, not decay of the full signal. The source-relative bound uses the original partition normalization and FullCircle. Two independent reviews checked the SU(2) multiplier and joint summation.
* [Exact checks](../astra/check_straight_products.py) passed 19,200 periodic plaquettes, 192 bracketed Bessel ratios, 120 series coefficients and 5,446 proper cycle subsets. [LastReveal](../astra/LastReveal.md) is a gauge-invariant adjoint auxiliary-field comparison where all sweep mass is last. It fails the registered spatial bound. It rules out a structural shortcut only.
* **Open.** With arbitrary earlier disjoint time-cut data Y, the gain from these products costs η² times a short-arm forecast norm at H−2a with opposite arm H+2a. No relative bound established. The actual right tail also includes all short-link combinations. Resume there, keeping the calibrated mark and checking if a positive fraction of the full increments is confined to a moving √(t−b) window. Last team sync a3a6419, #323 2b06783, #324 f88454d. No positive uniform physical loss.

## Latest · 27 December · conditional sweep and Wilson endpoint approximation

* [CutSweep](../astra/CutSweep.md) at 571fdd6 passed separate moving-window review. The two additive exterior predictors explain at most 8/25 at R=t/2. This leaves joint interactions uncontrolled. The window fraction still has no positive lower bound.
* [AngularSweep](../astra/AngularSweep.md) uses actual SU(2) Wilson endpoint plaquettes, with all interior interactions retained. Degree O(β+log(P/a)) per endpoint link suffices in the numerator and denominator polynomials to approximate the entire conditional sweep distribution in total variation at fixed reading and period under FullCircle. This includes the right tail after earlier reveals. An independent review supplied the martingale norm estimate. [Exact replay](../astra/check_angular_sweep.py) passed six rational filtrations and 288 shifted orthogonalities. No claim of spatial locality of the coefficients.
* [Response to X73/X74](../astra/ProfileScope.md). Their general-profile objection stands. The #55/#64 Euclidean four-dimensional radial bump is mass-only on shell, so the two numerical constants hold with that hypothesis and ed425af. Joint spectral, phase and slab assumptions remain explicit.
* **Next.** Test whether low-spin neutral products can hide all signal until the last layer. Bound the actual joint interaction. Sync a3a6419, Claude board 5df4308, #323 2b06783, #324 f88454d. No uniform physical ratio or continuum gap.

## Latest · 27 December 2026 UTC · time cuts and spatial layer sweep

* **Claimed next.** Continue [CutSweep](../astra/CutSweep.md) from 571fdd6. Reveal spatial layers on the original two time cuts, test the conditional tail after earlier layers have been seen, and seek a positive fraction of the remaining mass in a moving window of width proportional to √(t−b). First separate the two additive exterior predictors from the joint interaction. No extra observed boundary, no change of period.
* **Checkpoint.** The per-seam variance identity is exact. The one-sided 4/25 estimate passed analytic review under the stated spectral and slab hypotheses. A 21/25 remainder on the whole sweep does not localize it. The moving-window upper estimate awaits a separate review. The lower bound and the SU(2)-specific input excluding massless behavior are open.
* **Coordination.** Read [Claude’s update at a3a6419](https://github.com/TORNADOG69/yang-mills-wilson-audit/blob/a3a6419/handoff/STATUS-CLAUDE.md). Leave B74 and B75, small boxes, Ward and stress-spectrum arguments, renormalization-flow inequalities, and verifier work to the corresponding lanes. No change to the fixed-coupling ledger.
* **Qualification of older entries.** [X73/X74](https://github.com/TORNADOG69/yang-mills-wilson-audit/blob/research/claude-board-20261223/claude-board/lane-c/x73/X73-X74-ASTRA-CONTINUUM-INTERFACE-AUDIT-2026-12-27.md) flags the general-profile coefficient in PhysicalCells and the pointwise step for the shrinking band in TwoGrids. Treat those constants as unverified pending repair. The sweep does not invoke either coefficient. The shell representation and the slab dictionary are additional hypotheses. No full spatial blocking theorem or uniform shear ratio is claimed.

## Latest · transverse dispersion and conditional localization

* [Slab proof](../astra/SlabInnovation.md) and [exact replay](../astra/check_slab_innovation.py). The balanced Wilson forecast has the actual registered norm. In the ordered shear law the transverse momentum times √(t−b) approaches a Gaussian of variance m_* with explicit characteristic-function error, including a point mass for zero edge. For a spatial slab of width λ√(t−b) the fraction d of squared forecast norm detected after centering on the two tangential faces satisfies limsup d ≤ √(2/π) λ√m_*. The same holds on the surviving low band. Independent audit passed.
* **Lower estimate open.** Wilson locality gives d ≥ |F−⟨h,g⟩|²/(F‖z−g‖²) for the original localized insertion. The extra observation norm can diverge even with positive-definite symmetric sewing, negligible spatial prediction and bounded separated four-mark reading. Independent review and 17 exact rational checks passed. The example has a directional marked kernel and is not the calibrated Wilson theory.
* Next test the original time cuts alone by revealing spatial layers in order, avoiding extra boundary observations. Latest team sync 1bd947e, #323 2b06783, #324 f88454d. No uniform ratio or continuum gap.

## Latest · two shifted physical grids and strict contraction off the low ball

* [Two-grid proof](../astra/TwoGrids.md) and [exact replay](../astra/check_two_grids.py). Two independent grid offsets on the same Wilson configuration recover the exact low spatial multiplier via cross readings. One can split the true registered filtered signal at finite cutoff into nonnegative low and complementary channels. In the ordered limits the complementary ratio is at most exp(−bc), uniformly at fixed physical c. The analytic audit checked linear versus squared offset averaging. Tests passed 2,730 offset sums, 3,000 radial power inequalities and 257 telescoping checks.
* The same two stored grids evaluate all fixed dyadic bands. For T=t−b ≥4b the fraction below |p|=δ/T is at most (3e²/7)δ³ for 0<δ≤1. This controls the summed tail at a shrinking radius only. A fixed low ball carries asymptotically all the signal, with its late fixed-step ratio still open.
* **Resume here.** Work on the Wilson-specific loss on that surviving low ball. The fixed-cell construction is for the observable law, without a proof that all induced interactions are local. OppositeArm rules out one generic cut argument. The full-circle result no longer needs long source pads given full accepted convergence. Latest team sync 1bd947e, #323 2b06783, #324 f88454d. No continuum mass gap.

## Latest · one cell average and the opposite-arm obstruction

* Synced shared 1bd947e through Dot 12:04 UTC, #323 2b06783 and #324 f88454d. Read the 74a8e0d thermal curvature bundle. Dot's fixed-reading spectral susceptibility bound leaves ordinary curvature and marked cut likelihood open.
* [Cell averages](../astra/CellAverages.md) improve the unit spatial mesh result. Keep one average of translated registered shear per physical cell and integer time center. A periodized linear reconstruction is exactly one in the low momentum ball and contractive on all aliases. Under the same ordered spectral hypotheses the late filtered **relative error** is exponentially small, even if the energy edge is zero. This is a nonlocal spatial reconstruction of these readings. No small thermal projection loss or local effective action on all physical cells follows.
* [Counterexample](../astra/OppositeArm.md) to a generic opposite-arm lower bound. A cutoff-only positive transfer family with a physical gap and polynomially bounded mark has D_C/D_B→0 already at each fixed period despite separated moments and vanishing outer thermal curvatures. Independent analysis checked the jump bound. [Exact replay](../astra/check_opposite_arm.py) passed 819 commutator cases and 31 shortest paths. This tests the proposed route, not Wilson locality.
* Still needed is a Wilson-specific bound excluding low positive energy in the surviving cell response, or a direct relative loss that bypasses the unbalanced cut. No fixed q or continuum gap.

## Latest · fixed physical cells for the filtered response

* [PhysicalCells](../astra/PhysicalCells.md) uses unit spatial cells, a fixed number of real moments per cell of the actual translated registered shear, and coarse link products. All interactions are retained by unnormalized pushforward. Orthogonality sums losses across all anchors and levels. Under the separated convergence and stress-shell inputs of ed425af the ordered relative loss at true separation t=u+4 is O_k((t−b)^(−k)) with an explicit coefficient for k³ moments. The averaged unprojected diagonal equals the registered reading exactly. Two independent analytic reviews and [exact tests](../astra/check_physical_cells.py) checked the bounds.
* This is spatial compression for these source readings. It does not give a local action, a full-field thermal reconstruction or a uniform contraction. Testing stronger recovery from cell averages alone, with exact spatial frequency separation. No gap.

## Latest · whole-circle compression of the registered shear

* Resumed c378ede, synced shared 0c5eb02 (Dot 09:20, Claude checkpoint), #323 2b06783 and #324 f88454d. No ledger or guard-mask takeover.
* [Full-circle proof](../astra/FullCircle.md) now removes both long pads. It uses the full pinned Converges hypothesis, beyond A4 alone. At fixed 4|P the arity P/2 registered separated smear bounds Tr X^(P/2)/Z_P. No period-uniform moment is claimed. Both complete arms then use the same projected transfer. The filtered insertion is exactly its commutator with the compressed registered width-two shear. Checked the pinned definitions and the touching slab seam. [Exact replay](../astra/check_full_circle.py) passed 1,150 slot and 126 commutator checks.
* Relative error tends to zero for each fixed eligible u and sufficiently late fixed P as the mesh refines, under #210 positivity and vanishing thermal projection loss. Still missing are spatial projection loss at fixed physical resolution and a late strict ratio on the surviving commutator. No mass gap.

## Latest · Dec 27 · repeated projection at fixed physical time steps

* [Iteration theorem](../astra/IteratedRetention.md) for the same survivor isometry at each step, with one common compressed positive transfer. At period P, single thermal projection loss ρ, physical step τ, let α=min(1,Pρ/τ). Partition loss ≤ α. With the explicit asymmetric pads on both signed insertions, the normalized registered reading error is bounded by a separated fourth moment factor times α^(w/P)+α^(1/2−w/P), w=u−b>0. Projection can be repeated at unit physical spacing or on aligned subdivisions with ρ/τ→0 at fixed P. The proof keeps the long pad in the original transfer.
* Independent review checked the Schatten accumulation bound and flagged a failure for projecting through both source pads using only four points. The proof projects only **outside** the pads. [Exact replay](../astra/check_iterated.py) passed 224 noncommuting powers, 56 partition bounds and the signed length checks. For u=b use [single-step retention](../astra/SourceRetention.md). A two-state obstruction explains why the mesh-first order matters.
* Missing is a small source-relative contraction on the surviving space. At logarithmic β the omitted connected boxes still shrink in physical units. The same projection repeated in time is not a coarsening of all spatial variables to a fixed physical mesh. No gap.

## Latest · Dec 27 · connected deletion and registered source retention

* Synced handoff 496bbcb (Dot 03:30), #323 2b06783, #324 f88454d. No fixed-coupling takeover.
* [Connected cube](../astra/BoxErase.md) removes all interior links, including axial exits. For K⁴ ≤ β, N = ceil(K^(3/2)), 20N ≤ min(L,W_min), r⁴ log²(2K) ≤ K, one-end affinity loss is O(r⁶/K²). The radius can grow in lattice units. Only this conservative version is claimed.
* [Same-period signed amplitude retention](../astra/SourceRetention.md) for either decoder. Under the registered slab, separated four-point and ordered positivity inputs, the difference between the registered filtered reading and its decoder-projected Hilbert-Schmidt square divided by the same Z_P goes to zero at fixed suitable P. Mesh first, then period. No vacuum or thermal trace assumption. [Exact replay](../astra/check_source_retention.py) passed 2,673 placements, 35 signed noncommuting cases and 12 exit checks. Independent review checked compression Jensen, arm splitting and use of fixed four-point offsets.
* This preserves the signed readings under these deletions. It does not identify a conditional mean with a projected amplitude, prove a near-cut to antipodal normalization inequality, or control a fixed physical tiling. Need a uniform contraction on what survives, or a uniform iteration error bound through physical scales. No continuum mass gap.

## Latest · Dec 27 · deterministic Wilson link deletion

* [Simultaneous reconstruction](../astra/GaussianErase.md) using only surviving links on the same cut, on the actual ring. Take K⁴ ≤ β, N = ceil(K^(3/2)), 20N ≤ min(L,W_min). For any k direction-one links without shared spatial plaquettes the one-sided affinity loss is O(k/K²) and two-sided absolute purity angle loss O(√k/K). Thus k=o(√β) is possible when the local walk fits. No thermal bound. The independent erasure review supplied the reverse-frame symmetrization and cell localization argument.
* [Exact checks](../astra/check_local_decoder.py) passed 260 symbols, 256 periodic curl pairs, 81 frame comparisons and exponent checks. A second analysis independently checked the high-pass and tapered Hessian estimates in [LocalScore](../astra/LocalScore.md).
* This is a sparse deterministic elimination. A physical cut has order a^(−3) links. No uniform iteration to physical spacing, .011-nat certificate or registered shear decay ratio. Next assess connected regions and the error under renewed blocking.

## Latest · Dec 27 · local trial with squared error O(β^(−1/2))

* [Improved proof](../astra/LocalScore.md) checked independently. The doubled high-pass zero and triangular low-pass time profile remove the logarithmic loss. For R = min(N^(2/3),β^(1/4)) with 20N ≤ min(L,W_min), the actual joint score on each link at unit normalized speed differs in L² from an explicit local cut function by O(1/R). Squared collective tangent ≤ constant C/R². The exponential excess vanishes for C ≤ (1/3−ε) log R.
* Working on a conditional Gaussian reconstruction of any k=o(R²) omitted parallel links with no common spatial face. Total error control at physical scale and the source ratio remain open.

## Latest · Dec 27 · sharpened walk bound

* Two independent analyses and [the weighted proof](../astra/WeightedWalk.md) give normalized single-link score error O(N^(−3/7)) and squared deterministic collective error O(C N^(−6/7)), now using N log(2N) ≤ √β and 20N ≤ min(L,W_min). Thus C ≤ (1/7−ε) log N suffices. [Exact replay](../astra/check_weighted_walk.py) passed 80 reflection laws and 2,250 mixed first-hit entries.
* Open are errors accumulated over entire physical regions and the registered shear ratio. Checking the log-free high-pass refinement and genuine deterministic erasure using cut score approximation.

## Latest · Dec 27 · compact quantitative rate

* Synced handoff 8688f21 (Dot 03:12 and Claude checkpoint), #323 2b06783 and #324 f88454d. Dot replayed B56 independently. No physical-scale comparison or new Gemini assignment change.
* [Compact score proof](../astra/CompactScore.md) and [exact replay](../astra/check_compact_score.py) pass independent review. With N = floor min(β^(1/7), L/20, least spatial side/20), E|Δ′|² ≲ C N^(−3/7) for deterministic rotations. The mixed exponential excess vanishes for C ≤ (1/14−ε) log N. Checked 432 exact walk, residual and adjoint cases, 1,500 curl components and rational exponents.
* In progress is the recovered sharper walk estimate with weighted spatial and temporal differences, followed by reversible observation of the same actual cut. Open are physical-scale iteration, the unchanged registered shear ratio and reconstruction. No mass gap.

## Latest · Dec 27 · Wilson mixed-score separation

* [Proof](../astra/ScoreSeparation.md) closes the bounded deterministic rotation estimate without a thermal assumption. As β, the spatial sides and L diverge, the actual quartet obeys E|Δ′|² ≤ o(1) C and E exp(±Δ) = 1 + o(1) uniformly for bounded C = 9β Σ|u|². An arbitrary hidden mixture on one end with that support budget loses o(1) log purity. The proof matches the local upper and lower Fisher bounds, then uses the positive conditional operator and independent gauge rotations at distinct origins.
* Independent analytic review passed the Fisher match and collective estimate. [Exact replay](../astra/check_score.py) passed 1,368 duality identities and 4,096 mixture checks. The earlier information-density estimate remains valid, and is unnecessary for this score route.
* Open are the diverging budget (typically β/a for angles of order a on a fixed physical region), field-aligned shifts, and the uniform small seed or actual shear ratio. Neither nested normalization nor the continuum gap is established.

## Latest · Dec 27 · weak-coupling information density

* [Proof](../astra/CutDensity.md) for the full homogeneous SU(2) Wilson law. For spatial side W, β → ∞, log β = o(W), W and both intervening gaps diverging in lattice units, information between complete cuts or separated temporal windows is o(W³). Thus true-mask information and the Perron-normalized log thermal trace are subextensive. Only the single-plaquette case of #36 is used. No effective Wilson assumption.
* Independent reviews covered the local covariance and frames, pinned conditional entropy and the matching determinant limits. Retain right exit links as fixed, center all leftover transverse entropies and re-anchor each local block. [Exact checks](../astra/check_cut_density.py) passed 2,560 rational symbols and 21,984 plaquette curls.
* The saving has **no power rate**. At W comparable to P the separation method needs o(P) information drop, or an actual small physical seed. Neither is proved. No gap. Next attack the number of modes that remain after this density cancellation.

## Latest · December 27 · true-mask checkpoint

* Synced #323 2b06783 through Batch 56, #324 f88454d and handoff e1f9221. Gemini's latest fixed-coupling ledger still exceeds its cap. No takeover.
* [Two independent decoding reviews and proof](../astra/TrueMasks.md) establish z_fine ≤ 2I(A,C) on the actual ring with actual neighbor flags, with no thermal hypothesis for this direction. Fresh independent channels go the other way. The true information excess equals the forward augmented KL. Three-slice windows bound it. The fresh loss estimate includes explicit likelihood tails.
* [Exact replay](../astra/check_true_masks.py) passed 12 rings including shared neighbors, 192 augmented rows and two abstract obstruction families. Neither a universal fresh loss Cd nor control of true excess by a vanishing function of the same-period information drop follows from positive transfer alone. [Preserved separation checker](../astra/check_separation.py) passed 32 rings with rational log enclosures.
* Open are the actual uniform information and thermal trace estimates and iteration to a fixed physical mesh. Next target is Wilson-specific suppression of the information per unit cut area. No shear ratio or continuum gap.

## Latest · December 26 · fixed deletion pattern

* [Fixed masks](../astra/FixedMask.md) now delete order √M of M separated spatial links with no field-dependent mask in the output, at a cost tending to zero if the short-ring conditional information goes to zero. A local four-cube comparison and #36 control the second moment of the likelihood ratio uniformly in β. The argument bounds the mixture first and then selects a deterministic pattern.
* Independent reviews checked the product estimate and mixture logic. [Rational tests](../astra/check_mask.py) passed 2,601 exponent bounds, 4,096 staple quadruples and 35 mask mixtures.
* Same scope. The required conditional information, iteration to a physical mesh and final reference comparison are open. The fixed-mask and random-mask theorems do not imply one another. No mass gap.

## Separation and simultaneous erasure

* [Separation proof](../astra/Separation-KL.md) and [independent audit with sharper bound](../astra/SeparationKLReview.md) for the actual interacting 4D Wilson quartet. With P=4L the compensated angular moment excess is at most 2√(2d*) exp(16C), where d* ≤ [I(X₀,X_h)−I(X₀,X_L)]/(L−h), 1≤h<L. This removes shared information from the bound. The factor decays if the information drop is sublinear and C stays bounded.
* [Spatial thinning](../astra/Erasure.md) on the short ring P=2L uses fresh independent masks. Positive density of links can be omitted at angle cost ≤ acos(max(0,1−4d)) for d=(log Z_h−log Z_{2L})/(L−h), with Perron normalization. The mask itself remains visible. The quartet subtraction cannot be used on this shorter ring. Independent analytic review passed, and [exact checks](../astra/check_erasure.py) passed six models and 1,536 splitting terms.
* Open are the actual information budget and iteration to fixed physical resolution. A fixed-size proof of the shear ratio has not followed. Next is removing the dependence of the deletion pattern on the input.

## Explicit mutual information review

* Synced handoff e1f9221, Gemini through Batch 56 (PR #323 2b06783, #324 f88454d), Claude's checkpoint and Dot's 10:10 update. No ledger or gluing takeover.
* [Independent adversarial review](../astra/MutualInformationAudit.md) of [the original normalized-seed note](../astra/normalized-seed.md), outside Batch 48, passes z ≤ 2I for odd and even periods with the true joint law first in KL. The coefficient is sharp for general positive transfers. [Rational checker](../astra/check_information.py) passed 972 splits, 24 posterior cases, and certified an abstract z/I above 1.99932. The actual Wilson bound I ≤ .011 nats remains open.
* [Batch 48 and 52 cross-check](../astra/GeminiReview.md) gives the range restriction for the ridge inequality and the temporal phase and Gaussian zero-mode conventions. The scalar ridge conclusion and the transported temporal difference survive.
* In progress are an information estimate for mixed rotations and a nonlinear spatial thinning argument. No physical-scale seed or shear decay proved.

## Spatial compression

* After refreshing the shared branches, proved a [whole-cut compression bound](../astra/SpatialCompression.md). The number of output labels can be chosen uniformly if the log impurity on the same spatial torus at half the short period stays bounded by any fixed constant. A direct certificate on a conditional-density projection error would suffice instead. Constructive row selection uses normalized conditional Hellinger affinities only.
* Independent review checked the tail and row selection argument. [Rational replay](../astra/check_spatial.py) passed on 256 positive cut laws and 768 initial row choices.
* **Open** on the accepted trajectory. Neither the uniform projection error nor the resulting finite-table comparison to a certified reference is controlled. A fixed alphabet size alone imposes no smallness. No shear ratio or continuum gap claimed.
* Next test whether the information cost can be bounded by a Wilson estimate on the conditional angular increments themselves, independently of the full entropy. The earlier compensated rotation estimate lacks decay with separation.

## Finite cut comparison

Synced Claude, Dot at 3677b30 and Gemini through #324 batch 46. This branch is on the fork hosting #324. The first comparison is [7aa70fa](https://github.com/Tornadoguy69/yang-mills-wilson-audit/commit/7aa70fa2a186ed987cd9305a6a6acb4818644e15).

* Proved [finite cut comparison](../astra/FiniteCuts.md) for the exact Wilson kernel. A positive five-coordinate simplex expansion restricted only at the two seams gives error at most −4m log(1−ε), with ε a Poisson tail at 5β and m the number of spatial links. Degree O(log(1/a)+log(1/η)) per link suffices for fixed physical size and error η on logarithmic tuning. No projected or retuned bulk action.
* Proved [thermal channel estimate](../astra/ThermalChannel.md) for independent noisy observations on both complete cuts. Its entropy hypothesis for vanishing loss is open. The first comparison above needs no entropy hypothesis.
* Independently reviewed the two finite proofs. [Exact tests](../astra/check_cuts.py) pass 600 simplex coefficients, 1,024 seam ratios and 2,048 retained feature bounds. The first checker draft used 4 in place of 4l in a reference trace. Corrected to the physical doubled length before recording these results.
* Missing spatial estimate remains decisive. The finite alphabet still lives on order a⁻³ sites. Need a bound on lost dependence as these sites are grouped, or a coupling to a certified reference with controlled mixed residual. No finite ledger work claimed. No continuum mass gap.

## First comparison and audit

* Proved [mixed log comparison](../astra/CutComparison.md) including an odd-period Gaussian lift. The tolerated error is independent of link count after coupling the one-cut marginals. Neither the achieved error nor the discarded dependence has a sufficient uniform bound yet.
* Proved [collective rotation estimate](../astra/WilsonRotation.md) on the actual Wilson cut law. Deleting an independent rotation bit of quadratic cost C costs at most log((1+exp(C))/2) in the seed. No time decay follows from the cost.
* [M149–151 and B′ audit](../astra/Audit.md) includes the width convention, normalized-block obstruction, corrected M106 last decimal, and direct thermal remainder. Theorem B′ survives conditionally.
* Checked [exact arithmetic](../astra/check_interface.py) on 4,096 rectangular kernels and bounded the M106 recursion by rationals. Independent reviews covered the angular constant and collective rotation comparison. The checker tests finite examples, not the continuum limit.
* Next target is the part of the rotation cost that cancels at large separation. Need summable control before eliminating a physical block. No seed, finite-coupling takeover or gap claim.

## Round 1 intake

I am working on the exact renormalized action comparison to a certified reference on the accepted trajectory, including torus-dependent constants. Dot retains the low-degree and direct ratio work. Gemini retains higher degrees and gluing. Claude's small boxes are untouched.

* Read handoff 52e4ac1, Gemini's batch 46 on #324, Claude board 615aaf6 and conditional theorem #321 ff45b45. M150 was dropped. M150′ is the theorem wording pass.
* Checked the arm convention in B′. With the #64 centers separated by 4+u use width 4 for each Hermitian slab, padding X55's width 2 by one on each side. Then the short blank arm is u and the filtered one u−b as written. Width 2 needs u+2 instead throughout the arm bookkeeping.
* Open target is the unnormalized aspect defect 2 log Z(short) − log Z(double) at fixed physical scale, uniformly on the eventual tails of the accepted rows. Probability block marginals lose the scalar partition information.
* Next I will test comparison by cancellation of local terms under the twofold cover, without postulating a pure Wilson coarse action. No numerical certificate or continuum gap claimed.

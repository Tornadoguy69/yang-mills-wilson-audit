# Wilson angular truncation for the whole conditional sweep

Under the calibrated slab and fixed-period moment hypotheses in [FullCircle](FullCircle.md), all the squared innovations in [CutSweep](CutSweep.md) can be approximated together with an error vanishing relative to the signal. The error in the normalized distribution is uniform over all reveal orders and subsets, including moving windows and a right tail conditional on a long prefix. This result controls high polynomial degrees in the endpoint **kernels**, not high physical energies or spatial range. No joint conditional terms are discarded.

## Polynomial endpoint kernels

Use the cubic spatial torus, $N=P/a$ even, $H=P/2$, $K=K_H$, $Z=\mathrm{Tr}(K_P)$ in the original Perron convention. Write $M$ for the signed transfer and $h=M/K$ for the forecast on the two cuts, with division pointwise and $\mu=K^2\,dx\,dy/Z$ using the pointwise square and product Haar. Thus $F=\|h\|_\mu^2$ is the actual registered filtered reading. All arms have at least one free time step at each outer end for sufficiently fine meshes.

In one step starting at a cut, replace only its initial spatial half weights and temporal plaquette factors. Keep common scalar normalizations. For $r=\operatorname{ReTr}(U_p)/2\in[-1,1]$ use
$$
 e^{\lambda r}\ \mapsto\ e^{-\lambda}\sum_{d=0}^{D}\frac{[\lambda(1+r)]^d}{d!},
 \quad \lambda=\beta/2\text{ or }\beta .
$$
This is positive with relative deficit at most $\exp(2\beta(e-1)-D-1)$ by the exponential moment at parameter one of a Poisson variable of mean $\lambda(1+r)$. For $0<\epsilon\le1/8$ take
$$ D=\left\lceil 2\beta(e-1)+\log(6N^3/\epsilon)\right\rceil.$$
There are $6N^3$ changed factors. Their product is between $1-\epsilon$ and one times the original. Gauge projection and temporal integration preserve these pointwise bounds. Denote the resulting step by $L$. Use $L^*$ for the final step at the other cut. This is a reflected pair, with no assumption that $L$ is self-adjoint.

Make this change at the two ends of each half, leaving the entire interior untouched. Denote the new unmarked and signed kernels by $K',M'$. Then $r_H=K'/K$ lies in $[(1-\epsilon)^2,1]$, and the new cut law is $w\,d\mu/\mu(w)$, $w=r_H^2$. In particular $Z'/Z=\mu(w)$. No positivity of a signed insertion is used. The forecast $h'=M'/K'$ has zero mean in this new law by coordinate-one reflection, just as $h$ does in the original law. All steps are gauge invariant under endpoint transformations. At any revealed subset $C$ its prediction is exactly
$$
 \frac{\int M'K'\,dU_{A\setminus C}}{\int (K')^2\,dU_{A\setminus C}}.
$$
Both polynomials have degree at most $10D$ per observed link in real unit quaternion coordinates. A cut link occurs in four spatial plaquettes and one adjacent temporal plaquette per half. Haar integrals retain the degree bound. In SU(2) language each polynomial uses spins at most $5D$ on that link by tensor products of fundamentals. The quotient need not be band limited. All its denominators are positive. There is no bound here on the number of links, total degree, or cost of obtaining the coefficients from the exact interior.

## Controlling the signed numerator without a contact variance

Even Schatten exponents allow pointwise domination in the cyclic integral. In particular
$$\|K_a-L\|_{S_N}\le\epsilon Z^{1/N},\qquad \|L\|_{S_N}\le Z^{1/N}.$$
Expand the trace of the $N/2$ power of the adjoint product. Each kernel in the cycle is bounded in absolute value by the indicated multiple of the positive symmetric $K_a$. This is not an operator-order argument.

Let $C_*=(\mathrm{Tr}(X^{P/2})/Z)^{2/P}$, bounded at each fixed suitable period by FullCircle. In each of the later and earlier terms of $M=K_i(K_bX-XK_b)K_j$ telescope the two endpoint steps. Hölder assigns reciprocal exponents $1/N$ to each ordinary step and $2/P$ to $X$, summing to $H/P=1/2$. Thus
$$
 \|M-M'\|_{\rm HS}/\sqrt Z\le4\epsilon C_*,
 \quad \max(\sqrt F,\|h'\|_{w\mu})\le2C_* .
$$
In particular $\|wh'-h\|_\mu=\|r_H M'-M\|_{\rm HS}/\sqrt Z\le8\epsilon C_*$. A pointwise comparison of the raw signed path variables would not give this estimate.

## A single error for the whole sweep

For any filtration revealing all cut links in groups, starting with the trivial field, let $E_j$ be conditional expectation under $\mu$ and $\Delta$ the backward difference. Write
$$
 W_j=E_j w,\quad H_j=E_j h,\quad H'_j=E_j(wh')/W_j,\quad
 V_j=E_j(wh'-h),\qquad c=(1-\epsilon)^4,\quad \delta=1-c .
$$
Then $c\le W_j\le1$, and exact subtraction gives
$$
 W_j\Delta(H'-H)_j=\Delta V_j-(W_j-1)\Delta H_j-(\Delta W_j) H'_{j-1}.
$$
In $L^2(\mu;\ell^2)$ the first two terms together have norm at most $8\epsilon C_*+\delta\sqrt F$ by martingale orthogonality.

For the last term, conditional on any stopping time $\tau$, the expected sum of $(\Delta W_j)^2$ over $j>\tau$ equals the conditional second moment of $w-W_\tau$, at most $\delta^2$. Stop at the first $j$ with $|H'_j|>v$, using zero contribution if there is no crossing. Integrating the bound against $2v\,dv$ gives
$$
 \sum_j E_\mu[(\Delta W_j)^2|H'_{j-1}|^2]\le
 \delta^2 E_\mu\max_j |H'_j|^2
 \le 4\delta^2 c^{-1}\|h'\|_{w\mu}^2,
$$
where Doob's inequality is applied under the primed law. It follows for $a_j=\Delta H_j$ and $a'_j=\sqrt w\,\Delta H'_j$ that
$$
 \|a-a'\|_{L^2(\mu;\ell^2)}
 \le c^{-1}(8\epsilon C_*+\delta\sqrt F+2\delta c^{-1/2}\|h'\|_{w\mu})
 +(c^{-1/2}-1)\|h'\|_{w\mu}=:E_* .
$$
This estimate is independent of the filtration length. The squared norms of the two vectors are $F$ and $\|h'\|_{w\mu}^2$ since both initial means vanish. If $E_*<\sqrt F$, normalize them to unit length, at a distance at most $2E_*/\sqrt F$. By Cauchy applied to the component squares,
$$
 \boxed{\sum_j |p'_s(j)-p_s(j)|\le 4E_*/\sqrt F .}
$$
The normalization of $w\,d\mu$ cancels in the probabilities. Thus any average over seams, any maximizing window and any infinitely complicated dependence of the later predictions on earlier layers are covered at once.

Choose $\epsilon=1/N$ eventually. For each fixed eligible reading and sufficiently late extracted period the original mesh limit of $F$ is strictly positive under the registered hypotheses. Therefore this full error tends to zero in the **inner** limit. Then take the periods, then late readings. The fixed-period moment bound is not claimed uniform in $P$. At late times the original normalized low-band and full forecasts approach one another by TwoGrids, and the martingale differences are an isometry on centered variables, so the normalized sweep distributions also approach one another in the ordered limits.

The remaining missing estimate is a positive fraction in an $O(\sqrt{t-b})$ window for these joint predictors. The finite representation bounds do not restrict the spatial extent of a low-spin product. No local action or uniform physical ratio follows.

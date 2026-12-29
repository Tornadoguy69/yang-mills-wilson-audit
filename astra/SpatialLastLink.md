# One final spatial reveal for the actual innovation

Use [SymmetricTaper](SymmetricTaper.md) and [SpatialInnovation](SpatialInnovation.md), including the original period and registered limits. Let $g=P_A\Delta$, $V=N^3$, $F=\|h\|^2$. For either $v=h$ or $v=g$,
$$
 \max_{e\ {\rm transverse\ on}\ A}
 \frac{\|(I-P_{A\setminus\{e\}})v\|^2}{F}\ge \exp[-o(V)].
$$
The maximum may use a different edge for each vector. This is a conditional gain with the whole remaining near data available. It is not the forecast on one link, which by gauge invariance is constant. No positive continuum fraction is asserted.

## Displacing the projected difference

Let $U$ denote the two-step spatial translation and $W=U^n$ a fixed positive physical displacement $s$ rounded to the nearest even number of steps. Put $H=(W-I)h$. Apply the SymmetricTaper argument to $H$ in place of $h$. Indeed its path representative is still polynomially bounded, both projections commute with translations on the underlying full law, and
$$
 \lim_P\lim_a \|(W-I)H\|^2/F=\mathbb E_t|e^{isp_3}-1|^4>0.
$$
Only the same normalized two-mark translation Gram is used here. The positive two-step shift on the near data displaces $H$ as required and does not touch $P_C H$. Thus
$$
 e^{-o(V)} F\le\|(I-P_C)H\|^2
 =\langle H,(W-I)g\rangle
 \le 2\sqrt F\, n\|(U-I)g\|.
$$
The equality uses $H$ measurable on $A$, $g=P_A(I-P_C)h$, and idempotence of the orthogonal projection. Consequently the two-step displacement squared of $g$ divided by $F$ is at least $e^{-o(V)}$. For $h$ this follows directly from the displacement telescope. We only invoke the spectral limit in the stated order to supply a positive constant at sufficiently large fixed periods and fine meshes.

## Partial spatial transformations

Fix $\rho>0$. For each positive or negative branch map in SymmetricTaper apply it only to the strings with origin coordinate $0\le x_1<j$ for $j=0,\ldots,N$. This is a union of whole direction-3 strings. All longitudinal links remain fixed. Both flow and endpoint replacement preserve Haar as before. The strings that start at the same first coordinate have the same selection rule, including the temporal strings. The maps agree between consecutive prefixes except on the new plane, and the restriction at the near cuts only performs exact two-step covariant translations on selected strings. There are at most $4N^2$ changed near links between consecutive prefixes.

For mixed faces along the two spatial seams use the deterministic action cost $O(\beta L N^2)=o(V)$ at fixed taper length $L$. On fully selected faces use the same symmetric action calculation, since each collection of selected faces is a union of whole direction-3 strings of paths and all constituent links are selected or fixed longitudinal links. A single branch minimizing the total squared endpoint mismatch over the full near slices works for every prefix because all subset costs are bounded by that total.

We need exponentially small exceptional probability here. For $q=|Q_p|\le2$ use
$$
 e^{\beta q^4/32}-1\le (C/\beta)e^{\beta q^2/4}.
$$
Indeed $e^u-1\le u e^u$, $q^4\le4q^2$, and $(\beta q^2)^2 e^{-\beta q^2/8}$ is bounded. The exponent on the right is the half tilt of the plaquette deficit. Expand over subsets and apply #36 to get $\mathbb E\exp(\beta\sum q^4/32)\le e^{C LV/\beta}$. Thus for every fixed $\eta>0$, $\beta\sum q^4\le\eta V$ except with probability $e^{-c_\eta V}$ eventually. Keep the original second-moment bounds which already have exponential tails. The action errors divided by $V$ from the Duhamel remainder are now bounded by $C_A(1/L+\sqrt{L\eta}+\eta)$, with the analogous central error $C_A\sqrt\eta$ in units of $\sqrt{V/\beta}$. Choose the branch family first, then $L$, then $\eta$, then mesh. The union bound for negative action changes includes all $2J(N+1)$ fixed maps. We therefore have one common good event of probability at least $1-e^{-c_\rho V}$ on which all the selected positive prefixes have action cost at most $\rho V$.

## From planes to single links

Let $R_j$ denote the positive prefix maps with that same selected branch. For consecutive maps subtract $P_{A\setminus S_j}v$ in both evaluations, where $S_j$ is the new set of near links. The two terms cancel even though the maps also change off-cut links. By the selection-event change of variables from SymmetricTaper and Cauchy on the telescoping sum,
$$
 \|(U-I)v\|^2\le
 4N J e^{\rho V}\sum_{j=1}^N\|(I-P_{A\setminus S_j})v\|^2
 +4\|v\|_\infty^2 e^{-c_\rho V}.
$$
Use $\|v\|_\infty\le2\|f\|_\infty$ and the positive inner limit of $F$.

Conditioned on all other near links, the density on $m=|S_j|$ links relative to product Haar has sup-to-inf ratio at most $e^{12\beta m}$. Each link meets six faces and this pointwise likelihood ratio survives integration of all other fields. For this conditional density $p$, upper-bound variance by $\sup p$ times Haar variance. Apply product Haar tensorization and bound each integrated Haar conditional variance by $(\inf p)^{-1}$ times the corresponding integrated conditional variance under $p$, by the least-squares characterization. Hence
$$
 \|(I-P_{A\setminus S_j})v\|^2
 \le e^{12\beta m}\sum_{e\in S_j}\|(I-P_{A\setminus\{e\}})v\|^2.
$$
Now $\beta m=o(V)$. The fixed-$\rho$ exponential exception is negligible compared to the established displacement. Letting $\rho$ decrease to zero proves the claim.

For $v=g$ the residual divided by $4\|f\|_\infty$ gives a gauge-invariant unit bounded detector of $\Delta$ by orthogonality, with normalized response at least $e^{-o(V)}$. It may depend on every other near link. The conditional result extends by projection monotonicity to revealing any box containing that link after its exterior. Neither the location of the box nor its marginal capture is controlled.

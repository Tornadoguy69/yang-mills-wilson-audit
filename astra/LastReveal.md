# Complete loss to the last reveal in an SU(2) comparison

This is a counterexample to inferring spatial localization from local gauge symmetry, neutral representation content, a positive transfer, reflection independence and a local time-even signed difference alone. It is a one-dimensional spatial circle with auxiliary site fields. It is **not** the four-dimensional pure Wilson law or the calibrated shear. In particular it does not satisfy the quantitative spatial bound for that shear.

## Two cuts and a local signed source

Use an even cycle of $N\ge4$ spatial bonds and a periodic time of $2H$ slots. Use two Wilson kinetic steps $C$ per slot, with independent temporal gauge links and Haar reference, coupling $\beta>0$, normalized so $C1=1$. At the intermediate row of each slot put independent Haar site variables $s_i$ and multiply the weight by
$$
 \prod_i (1+u\,\chi_2(s_i^{-1}U_i s_{i+1})),\quad 0<u<1,
$$
where $\chi_2$ is the dimension-three adjoint character, in $[-1,3]$. Use as local mark at bond zero the quotient of its character by the corresponding factor. This bounded function is time even. The transformations are $s_i\mapsto g_i s_i$ and $U_i\mapsto g_i U_i g_{i+1}^{-1}$. The factors and mark are gauge invariant and insensitive to bond center signs. Spatial reversal inverts the character argument. Reflection through spatial sites fixes the face variables and separates the interiors in the local law, with the temporal links retained. Time reflection through integer rows likewise separates the two arms.

In expanding the product, each nonempty proper bond subset has a degree-one vertex whose Haar integral vanishes. The full cycle gives $3^{1-N}\chi_2(\mathrm{hol})$ by repeated matrix orthogonality. With $r=u^N 3^{1-N}$, $B=C\chi_2(\mathrm{hol})C$, the slot and marked operators are
$$K=C^2+rB,\qquad X=(r/u)B.$$
The marked quotient removed exactly one factor. $K$ is positive and injective on the physical space since the middle multiplier is strictly positive and $C$ has strictly positive character multipliers. On the gauge-invariant basis of holonomy characters, $C\chi_l=b_l(\beta)^N\chi_l$ by link convolution, with the $b_l$ of [StraightProducts](StraightProducts.md). Thus for $c=b_2(\beta)^N\in(0,1)$,
$$[K,X]_{0,2}=(r/u)c(1-c^2)>0.$$
Take the later-minus-earlier mark at two interior slots offset by an integer $b>0$. Its transfer $K^i[K^b,X]K^j$ for $i+j+b+1=H$ is nonzero by functional calculus and injectivity. Its squared forecast norm $F$ on the two integer antipodal rows is strictly positive, using the same balanced trace identity with this model's own normalization.

## A joint interaction with no proper predictors

Any proper subset of links on each cut forms a forest. Independent site gauges on the two cuts act transitively on such assignments. The forecast given any such pair is therefore constant, hence zero by the signed mean. In the paired-layer sweep every seam puts all mass at its last reveal. For a seam uniform on $S$ the mass of every window of $n$ layers is at most $n/|S|$. Even zero prediction from both separate proper portions does not bound the conditional gain on completing the cycle.

## Why this cannot disprove the registered bound

For two distinct marked bonds in one slot the integrated marked transfer is $(r/u^2)B$. Expand the periodic trace over choices $C^2$ or $rB$ in each slot. The weights are nonnegative since multiplication by $\chi_2$ has nonnegative fusion coefficients in the character basis. Write $I_i$ for the indicator of the second choice in slot $i$. For the signed difference $f$ and a spatial reflection taking the bond to a distinct bond, the spatial pairing is
$$\langle f,\Theta f\rangle=u^{-2}\mathbb E (I_{i+b}-I_i)^2\ \ge F.$$
Indeed the time-reflected pairing is a cross expectation of two such differences divided by $u^2$ and Cauchy applies by time symmetry. Also $|X|\le3(r/u) C^2$ and $K\ge(1-r)C^2$ as pointwise kernels, so the forecast sup norm is at most $6r/[u(1-r)]$. The signal itself can be exponentially small. Thus neither the spatial $4/25$ condition nor the nonvanishing ordered normalization in the four-dimensional problem is modeled by this example.

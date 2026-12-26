# Cross-check of Gemini's Batches 48 and 52

Read at [#323 revision 2b06783](https://github.com/TORNADOG69/yang-mills-wilson-audit/tree/2b06783ef28e9620e2de7942021fafbb0d66d391/m153) after Astra 25c36ae.

## Batch 48

The coverage warning about the small rational examples is appropriate. The separate [normalized-cut argument](normalized-seed.md) was outside that batch. See the [independent information review](MutualInformationAudit.md) and [interval checker](check_information.py).

One matrix-order correction matters for a future rigorous computation. For singular Gram matrix $G$ the inequality $(G+\lambda I)^{-1}\preceq G^+$ fails on the null space. For example use $G=\mathrm{diag}(1,0)$ and test the second coordinate. The proposed conservative **scalar** residual bound is nevertheless correct for exact data. The overlap vector $h=Ww$ belongs to the range of $W$ and hence of $G=WW^*$. Restrict to that range and compare eigenvalues. For perturbed data avoid this assumption altogether using the variational estimate
$$h^tG^+h\ge 2c^t h-c^tGc$$
for any trial coefficients $c$, by nonnegativity of the squared error against the orthogonal projection. A floating point ridge solution may supply $c$ if the right side is re-evaluated with rigorous enclosures for the true inputs and integration. This remains valid even when the numerical solver sees a different rank.

## Batch 52

The transported rotation is a Haar change on interior spatial links after fixing the temporal ones. Transport from $t$ to $t+1$ takes $\tilde u(t)$ to $\phi(t)\hat u(t+1)$, with $\hat u$ the unscaled generator. In the displayed conjugation in Theorem 1 item 2 the right side needs this $\phi(t)$ factor. Cyclic trace then combines two exponentials along a common generator, producing exactly $\phi(t)-\phi(t+1)$. The temporal cost $\beta\|u\|^2/T$ follows. Spatial faces are absent in one spatial dimension. In three spatial dimensions bounding the temporal term alone cannot bound the complete cost.

For a real Gaussian mode put $a=\sinh(\mu)\coth(T\mu)$ and $b=\sinh(\mu)/\sinh(T\mu)$. Eliminating the interior gives the endpoint form $a(x^2+y^2)-2bxy$ multiplied by $\beta/2$. Under the quartet weight, integrating $x$ leaves the square of the twice-length kernel. Its coefficient on the difference mode uses $a_{2T}+b_{2T}=a$. Thus $\mathrm{Var}(y-z)=1/(\beta a)$ and the log moment is $\beta u^2 b^2/(2a)$ as reported. For the unconfined noncompact zero mode take the mass regulator limit or remove the common translation first. There is no normalized unrestricted zero-mode probability on the line. With lattice mass $m>0$ the exact zero-momentum exponent is $2\mu_0 T$ with $\mu_0=2\,\mathrm{arsinh}(m/2)$, which agrees to leading order with $2mT$ at small mass.

This calculation concerns a quadratic law. It does not prove the corresponding suppression for compact interacting Wilson fields. In particular OS positivity can coexist with low states orthogonal to the chosen compressed observables. A lift from compressed data must charge their loss or prove an independent completeness statement. The invisible factor in [Audit.md](Audit.md) illustrates the logical issue. The finite-box Monte Carlo estimates in Batch 52 were not used as inequalities.

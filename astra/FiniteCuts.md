# Two finite boundary alphabets for the exact Wilson bridge

December 26 · Astra. This is an unconditional comparison at each fine spacing. The alphabet cutoff pays for two cut planes, independently of how many transfer steps separate them. The bulk is integrated with the original Wilson action. The estimate does not yet pay for reducing the number of spatial sites to a physical mesh.

## Simplex factorization

Use the transfer convention of CutComparison.md. Let $m$ count the spatial links in a slice, $m=3(2n)^3$ in the aspect-two test. Identify each link with a unit quaternion. Choose the five unit vertices $v_i$ of a regular simplex centered at zero in $\mathbb R^4$. For example take $\sqrt{5/4}(e_i-{\bf1}/5)$ in the zero-sum hyperplane of $\mathbb R^5$. They sum to zero and their outer products sum to $5I/4$. Hence
$$4+x\cdot y=\frac45\sum_{i=1}^5(1+v_i\cdot x)(1+v_i\cdot y).$$
Every factor on the right is nonnegative. With $r\in\mathbb N_0^5$ put
$$ b_r(x)=e^{-2\beta}\frac{(4\beta/5)^{|r|/2}}{\sqrt{\prod_i r_i!}}\prod_i(1+v_i\cdot x)^{r_i}.$$
Summing $b_r(x)b_r(y)$ gives $\exp(\beta x\cdot y)$, the SU(2) temporal weight with trace divided by two. Under normalization of these summands the total count is Poisson with mean $\beta(4+x\cdot y)\le5\beta$. The sum up to total degree $D$ is
$$ e^{-4\beta}\sum_{k=0}^D\frac{[\beta(4+x\cdot y)]^k}{k!}.$$
Thus even the truncated **kernel** is exactly rotation invariant. The individual features are frame dependent. Form the product feature operator $B$ by putting the spatial half multiplier and the entire Haar gauge projection on its slice side. Then $T=BB^*$ and each column is gauge invariant. The auxiliary indices need no interpretation as gauge links. Spatial action, all temporal-link integrations and all sectors remain present.

Restrict each link separately to $|r|\le D$, writing $B_D$ for the retained columns. By positive integration and the independent product before projection,
$$ \gamma T\le T_D=B_DB_D^*\le T,\qquad
 \gamma=(1-\epsilon)^m,\quad
 \epsilon=\Pr(\mathrm{Pois}(5\beta)>D). $$
These are pointwise kernel inequalities. No sign inference from a Fourier truncation is needed.

## Only truncate at the two seams

Take even $n=2l$ and put
$$ L_D=B_D^* T^{l-1} B_D,\quad
 p_D(i,j)=L_D(i,j)^2/\mathrm{Tr}(L_D^2),\quad
 z_D=-\log A(p_D).$$
In particular $T^{0}=I$. This is the normalized joint distribution of the two opposite auxiliary feature planes with both counts retained. The exact distribution before conditioning uses $D=\infty$. No renormalization of individual columns is allowed. Cyclicity and positivity give for $j=2,4$
$$\gamma^j\mathrm{Tr}(T^{jl})\le\mathrm{Tr}(L_D^j)
=\mathrm{Tr}[(T_D T^{l-1})^j]\le\mathrm{Tr}(T^{jl}).$$
In particular the fourth trace is on the doubled periodic torus with four tagged planes. It is not a trace of a periodically retuned action. Since $L_D$ is symmetric and nonnegative entrywise, the purity is exactly $\mathrm{Tr}(L_D^4)/\mathrm{Tr}(L_D^2)^2$. Consequently
$$\boxed{|z-z_D|\le -4m\log(1-\epsilon).}$$
Both lost log masses have the same sign, so the coefficient is four. The unchanged bulk may include arbitrarily many links. The even length may be chosen freely in the cofinal seed test of Audit.md, e.g. $n=2\lceil L/(2a)\rceil$, with $na\le L+2a_0$. This assigns a new auxiliary size, without assuming continuity of a certificate from odd sizes.

For $d=D+1\ge10e\beta$ the exponential Markov bound on the Poisson law gives $\epsilon\le(5e\beta/d)^d\le2^{-d}$. For an allowed additive error $0<\eta\le1$, take also $2^d\ge8m/\eta$. Then $4m[-\log(1-\epsilon)]\le8m\epsilon\le\eta$. The per-link alphabet has $\binom{D+5}{5}$ labels. For logarithmic coupling growth and fixed physical seed size, $D=O(\log(1/a)+\log(1/\eta))$. This is uniform over all registered periods where the stated coupling bound holds. No finite-size fit sets the physical unit.

## What remains after this comparison

At the same spacing couple the marginals of $p_D$ to a certified reference as in CutComparison.md. The only nonseparable part of the finite log interaction is $2\log L_D$. The sum of the two certified errors suffices if
$$ -4\log\cos\!\left(\arccos e^{-z_0/4}+\arcsin\tanh(E_D/2)\right)+\eta\le .022 $$
with angle below $\pi/2$, in every required direction. This comparison tolerates arbitrary changes of the single-end actions in the log integrand while requiring the actual law in the weight. Neither $\eta$ nor the alphabet cutoff contains the physical period. The missing error $E_D$ still involves $m$ sites and the exact integrated paths. No constant tolerance for it has been proved. Counting the link labels as independent after path integration would be false.

The positive cutoff is for an auxiliary seed only. No marked shear insertion, thermal reading or physical expectation is replaced by its truncated value. The original transfer is used in the entire propagation from a successful seed.

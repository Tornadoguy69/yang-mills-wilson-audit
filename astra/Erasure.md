# Simultaneous spatial erasure at a separation-dependent cost

Use the actual SU(2) Wilson law of temporal period $P=2L$, $L\ge2$, and three spatial sides $2P$, in lattice units. Keep every center sector and all temporal gauge integrations. Write $X=X_0$, $Y=X_L$ for the two complete cuts, $J_\pm=X_{\pm1}$. With the positive transfer $T$ divided by its Perron eigenvalue at this cutoff and spatial size, let $\ell_t=\log\mathrm{Tr}\,T^t$ and
$$ d=(\ell_h-\ell_{2L})/(L-h),\qquad 1\le h<L.$$
All times in this bound use the same spatial box and coupling.

There is an independent channel on each cut which records a random deletion mask and all surviving spatial links. On either cut at least $\tfrac12 M e^{-32}$ links are deleted except with probability at most
$$3 e^{-M/16}+\exp(-M e^{-32}/8),\qquad M=(2P)^3/2.$$
For the resulting joint law $p_c$ and the original cut law $p$ the purity angle of CutComparison.md satisfies
$$0\le\alpha(p)-\alpha(p_c)\le\arccos\max(0,1-4d).$$
This is a single application to an extensive set. The small numerical fraction is a proof bound. The mask is retained as data. There is no claim that the deleted variables form a macroscopic connected region.

## Separation

For clarity the one-step argument of Separation-KL.md works at length $2L$. Write $K_t=T^t$ in kernels, $\mu$ the one-slice density, $\psi$ the positive top eigenfunction. Put $f(t)=E\log(K_t(X,X_t)/\sqrt{\mu(X)\mu(X_t)})$. Kernel Cauchy and Jensen give $f(t)\le\ell_t$, and $f(2L)=\ell_{2L}$. For $2\le t\le2L$ the expected divergence of the bridge transition $T(X,j)K_{t-1}(j,X_t)/K_t(X,X_t)$ from the stochastic reference $T(X,j)\psi(j)/\psi(X)$ is $f(t-1)-f(t)$ by stationarity. By the chain rule it equals its value at $2L$ plus $I(J_+;X_t\mid X)$, decreasing by conditional Markov data processing. Summing from $h+1$ to $L$ gives $I(J_+;Y\mid X)\le d$, and likewise backwards.

Let $B$ include both neighbors and the two temporal-link layers adjacent to $X$. The layers add zero conditional information once $X,J_+,J_-$ are known. Given $X,Y$ the two arcs are independent. Hence
$$ I(B;Y\mid X)=I(J_+;Y\mid X)+I(J_-;Y\mid X)-I(J_+;J_-\mid X)\le2d.$$
No independence given just $X$ is used.

## Positive splitting on both temporal faces

Take the direction-one links with even second coordinate at $X$. Each has a three-link staple $s$ going around its positive $12$ face, built only from permanently retained links. Let $x$ denote that link and $y_\pm$ the corresponding neighboring links transported by the temporal links into the same frame. They are functions of $B$. With unit-quaternion chord distance put $D(u,v)=\beta|u-v|^2/2$. This equals the usual plaquette deficit times $\beta$. Up to constants the two temporal factors are
$$k=\exp[-D(x,y_+)-D(x,y_-)].$$
Independently flag each chosen link given $X,B$ with probability $b/k$, where
$$b=\exp[-6D(x,s)]\exp[-(3/2)(D(s,y_+)+D(s,y_-))].$$
Indeed $D(x,y)\le3D(x,s)+(3/2)D(s,y)$ by Young's inequality. Every flag probability is gauge invariant. The channel draws $B$ from the true conditional law given its input $X$, tosses the flags and returns $A$ consisting of the flags and unflagged links.

First consider a coupling that uses the **actual** $B$ of the ring. Given $A$, each flagged edge contributes $b$ and every unflagged candidate contributes $k-b$. The latter uses only retained links and $B$. Each $b$ separates into a factor on $X$ and one on $A,B$. All spatial plaquettes of $X$ are on the first side, even those coupling several flagged edges. No other temporal faces touch $X$. The full conditional density therefore factors, giving $X\perp (B,Y)\mid A$.

## From the true coupling to independent encoding

Compare this coupling to sampling a fresh $B$ given $X$, independently of $Y$, then applying the same flag rule. The divergence in the direction **true to fresh** is $I(B;Y\mid X)$. Marginalize $B$ and use the common law of $X,A$. With $w_x=\sqrt{p(Y\mid X=x)}$ and $v_A=\sqrt{p_{\rm true}(Y\mid A)}$, the preceding independence gives
$$ E\|w_X-v_A\|_2^2\le E D_{\rm KL}(p_{\rm true}(Y\mid A)\Vert p(Y\mid X))\le2d.$$
The first inequality is the usual squared-root distance bound by divergence. This bounds the one-end conditional projection loss also for the fresh channel, since the trial error uses only $X,A$.

Explicitly, lift both cuts with their own flags under the product of the two single-cut joint marginals of inputs and outputs. The normalized amplitude $F=\sqrt{dp/d(\mu\otimes\mu)}$ has unit norm there. Approximate the first variable by $v_A(y)/\sqrt{\mu(y)}$ with error squared at most $2d$. The same holds on the second side. The conditional projections act on different tensor factors, so the loss of their product is at most $4d$. If $M_0$ is the conditional mean of $F$ given both outputs, the lifted compressed amplitude $C=\sqrt{E(F^2\mid\text{outputs})}$ satisfies $C\ge M_0\ge0$. Its affinity with $F$ is at least $\|M_0\|^2$. Apply the unit-sphere and independent-decoration bounds of CutComparison.md. The two channels in this conclusion share no hidden layers or coins.

## Number of deletions

In each of the three face lists (spatial staples, forward and backward temporal faces), all $M$ plaquettes are distinct. By [the deficit product estimate, #36](https://github.com/TORNADOG69/yang-mills-wilson-audit/pull/36) at source $\beta/4$, each list has empirical average deficit $D$ at most 2 except with probability $\exp[-M(1/2-(3/2)\log(4/3))]\le e^{-M/16}$. This uses only the homogeneous original torus. The single-channel law of $X,B$ is exactly the ring marginal before flags.

On the good event, write $u=\sqrt{D(x,s)}$ and $v=\sqrt{D(x,y)}$ for either neighbor. Each side contributes at most $3u^2+(3/2)(u+v)^2-v^2=(9/2)u^2+3uv+v^2/2$ to $\log(k/b)$. By Cauchy the empirical average per side is at most 16. Jensen gives mean flag probability at least $e^{-32}$. Conditional independence and the lower-tail Chernoff inequality prove the claimed count. For the pair of cuts use a union bound.

## Scaling and limits

For even $L$ take $h=L/2$. Then $d\le 2(2\ell_h-\ell_{2h})/L$. Thus even sublinear log impurity at aspect eight would give vanishing loss with fixed positive deletion density. For other $L$ take $h=\lfloor L/2\rfloor$. The trace input has not been proved for accepted rows. The masked output has no demonstrated nearest-layer factorization for repeating this operation. The count alone does not yield physical-scale compression, a reference comparison, or a continuum shear gap.

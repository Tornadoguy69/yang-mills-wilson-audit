# Full-slice observation with loss controlled by thermal entropy

For the same aspect-two geometry take even $n$ and normalize $T$ by its top eigenvalue. Write $Z_t=\mathrm{Tr}(T^t)$ in these units. The following estimate has no factor counting links and no assumed scalar gap. It is a comparison with an observation that can act simultaneously on the whole cut.

Suppose $T^k=BB^*$ with a nonnegative kernel $B$. For odd $k=2j+1$ take $T^j$ times the full Wilson feature operator of FiniteCuts.md (scaled for Perron normalization). For even $k$ take $B=T^{k/2}$. With normalized positive top eigenfunction $\psi$ set $\chi=B^*\psi$ and use the channel
$$Q(dg|x)=B(x,g)\chi(g)\,dg/\psi(x).$$
This is stochastic, uses no projected sector, and defines a coupling $\psi^2(dx) Q(dg|x)$ with output marginal $\chi^2(dg)$. Here the ground function is a finite-box auxiliary device, not an assumption that the periodic law equals the vacuum law. Apply the channel independently to both cuts of the **actual short periodic law** $p=T^{n/2}(x,y)^2/Z_n$. Write $p_Q$ for the outputs.

Use the product of the two couplings as base measure. The lifted input amplitude is $F=T^{n/2}(x,y)/(\sqrt{Z_n}\psi(x)\psi(y))$, with norm one. Let $M$ be its conditional mean given the two outputs in the base measure. The lifted output amplitude is $C=(\mathbb E[F^2|g,h])^{1/2}$, not $M$. Since $C\ge M\ge0$,
$$
 \langle F,C\rangle=\langle M,C\rangle\ge\|M\|^2
 =\frac{\|B^*T^{n/2}B\|_{\rm HS}^2}{Z_n}
 =\frac{Z_{n+2k}}{Z_n}.
$$
Here $M(g,h)$ is the middle kernel divided by $\sqrt{Z_n}\chi(g)\chi(h)$ on its support. The two lifts are local decorations in the sense of CutComparison.md. Its unit-sphere proof yields
$$0\le\alpha(p)-\alpha(p_Q)\le \arccos(Z_{n+2k}/Z_n).$$
If all discarded feature strings are merged into one symbol, retain just the good-good contributions to $\|M\|^2$. The same proof replaces the lower bound by $\gamma^2 Z_{n+2k}/Z_n$ for the odd construction, since $T^j T_D T^j\ge\gamma T^k$ pointwise. There is no renormalization on the good event.

On this **same spatial torus** put $\ell_t=\log Z_t$, $b=2\ell_{n/2}-\ell_n$, the aspect-four impurity in log units. Convexity of $\ell$ gives
$$0\le\log(Z_n/Z_{n+2k})\le(4k/n)(\ell_{n/2}-\ell_n)=(2k/n)(b-\ell_n)\le 2kb/n.$$
Thus $kb=o(n)$ suffices for asymptotically lossless observation, even with $b$ diverging. This is not the stronger constant aspect-four seed. The criterion concerns an entropy density in the time length and is not a statement of vacuum dominance. We lack both this estimate on the registered rows and a sufficiently accurate reference comparison for $p_Q$. Even the simultaneous observation retains an extensive set of labels. The simplex seam method in FiniteCuts.md avoids this thermal hypothesis for its distinct finite-alphabet representation.

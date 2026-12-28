# A joint conditional right-tail bound from the two reflections

Use the real signed mark $f$ of CutSweep. Put two antipodal spatial planes in direction 3 so $f$ is strictly inside the left half, and let $\Theta$ exchange the spatial halves and $\theta$ exchange the temporal halves. Call the shared tangential links of the two time cuts on the spatial separators $Z$, and the remaining left and right time-cut links $L,R$, identified by spatial reflection. Put $D$ equal to all links tangent to the spatial separators. Thus $Z\subset D$. Conditionals here use the original full periodic law. Define
$$h=P_{Z,L,R}f,\qquad u=P_{Z,L} f,\qquad J_{\rm right}=\|h-u\|^2.$$
This is the tail after the whole left cut region, including its shared faces, has been seen. This symbol is distinct from Dot's jump. No extra links are included in $u$.

For a real test $W=\sum_i a_i(Z,L)b_i(Z,R)$ put $P(L,R)=\sum_i a_i(Z,L)a_i(Z,R)$, and write $u(L),u(R)$ with shared arguments omitted. Let
$$
 B=\sum_i\left(\mathbb E[b_i(Z,L)b_i(Z,R)]-\|P_Z b_i(Z,R)\|^2\right),\qquad
 F_4=\mathbb E[f\,\Theta f\,\theta f\,\theta\Theta f].
$$
Then
$$
 |\langle h-u,W\rangle|\le
 \sqrt B\left(F_4^{1/4}\|P\|_2^{1/2}
 +(\mathbb E[u(L)u(R)P(L,R)])^{1/2}\right).
$$
All norms use the actual probability law. For fixed planes with the four sets of smeared supports separated at fixed physical distances, $F_4$ is bounded by the registered separated four-mark assumptions. No fourth moment of raw coincident insertions was assumed.

Indeed the pairing is $\mathbb E[(f-u)W]$. Given $D$ the halves are independent. Subtract $P_Z b_i$ on the right, since $\mathbb E[(f-u)a_i\mid Z]=0$. Apply Cauchy in $(D,i)$. The squared right factor is exactly $B$ by spatial conditional independence and reflection. Minkowski splits the left factor into the $f$ and $u$ terms. Their squares are respectively $\mathbb E[f\Theta f P]$ and $\mathbb E[u(L)u(R)P]$, nonnegative for the same reason. Since $P$ is a function of the two time cuts, the first is at most $\|P_{Z,L,R}(f\Theta f)\|_2\|P\|_2=\sqrt{F_4}\|P\|_2$ by temporal conditional independence and reflection. This proves the inequality.

Finite separated sums of bounded factors are dense by approximation with rectangles. For tests centered on the earlier observations subtract their projection onto $(Z,L)$ as one extra left-only term. Thus the test class sees the joint interaction, unlike the additive test. But the estimate depends on the factorization. The norm of a joint test does not by itself control the two factors above. A common bound small relative to $\sqrt F$ on the optimized right side for all unit tests is missing. Extrapolation to a seam at a different location or a non-antipodal pair would require an additional argument.

## Bounded tests including the entire previous observation

Let $Y=Y(Z,R)$ be any finite right observation and $v=P_{Z,L,Y}f$. Write $p_D(y)=\Pr(Y=y\mid D)$ and $\bar p_Z(y)=\Pr(Y=y\mid Z)$. Set
$$
 \Lambda_Z=\sum_y\sqrt{\mathbb E[(p_D(y)-\bar p_Z(y))^2\mid Z]}.
$$
Then
$$
 \|v-u\|_1\le\|\Lambda_Z\|_2(F_4^{1/4}+\|u\|_2).
$$
Indeed test with arbitrary $|W(Z,L,y)|\le1$. Given $D$, the right weights $p_D$ can be centered by $\bar p_Z$ since $P_{Z,L}(f-u)=0$. In Cauchy over $(D,y)$ divide the centered weights by $\sqrt{w_Z(y)}$ with $w_Z$ the summands of $\Lambda_Z$ normalized to a probability. Omit zero-variance terms, using any probability if all vanish. This gives the squared right cost $\mathbb E\Lambda_Z^2$. The left Gram is now
$$P(L,R)=\sum_y w_Z(y)W(Z,L,y)W(Z,R,y),$$
bounded by one. The same two reflections bound the left cost as claimed. This applies to densities with integrals in place of sums by the same argument, or one can take increasing finite partitions with uniform cost. The bounded earlier detector $\mathrm{sign}(u)$ therefore has overlap with $h$ at least $\|v\|_1$ less the displayed cost. For continuous cut data the separating links must stay in $Z$.

There is no estimate here making this unmarked cost small for dense adjacent data, or bounding it by ordinary mutual information. The projection on a previous region of another size need not admit the mirrored factorization.

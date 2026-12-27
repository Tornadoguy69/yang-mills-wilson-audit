# Removing the logarithm and improving the low-frequency extension

Use [WeightedWalk](WeightedWalk.md), with $20N\le\min(L,W_{\min})$, $16\le N$, $1\le K\le N$. The stronger estimate below includes an explicit local trial, needed for erasure. The constants are absolute. Keep the local coordinate paths in the same order, with a bounded number of one-square detours per path when avoiding the differentiated link. In a color frame at each target edge $e$ write $F$ for the spatial, scaled imaginary plaquettes transported to that target along the cut. Put $h=[(s+\partial^*\partial)b]_0$, with $b$ the stopped extension of the new plane data below. Then for each component of the normalized single-link derivative of the log joint cut density with remote data,
$$\|J_e+\langle h D e,F\rangle\|_2
\lesssim K^{-1}+(K/N)^2+K/\sqrt\beta+\beta^{-1/2}+\beta^{-1/4}K^{-1/4}.$$
The formula uses the corresponding unit color component of $F$. The remote data may in particular be the opposite cut on the short ring, or both observations on the quartet.

## High frequencies

Use plane data
$$b_0=\tfrac1{12}\sum_{i=0}^{K-1}H^i(I-H^K),\qquad s b_0=(I-H^K)^2.$$
The signed plane kernel has mass norm $O(K)$ and the support of the extension fits within $N+2K$ plus the fixed stencil. The off-plane residual applied to $D e$ costs $O((K/N)^2)$ in absolute mass. Indeed use $I-H^K=(s/12)\sum_{j<K}H^j$, so the age $N+1$ first-hit kernel bears three spatial differences, costing $O(N^{-2})$ in mass. The derivative bounds in WeightedWalk extend to any fixed derivative order by splitting the convolution into that many comparable pieces.

As before the nonlinear errors require the absolute mass plus absolute first moment of $s b$ and $\partial b\, d_i$. We show both are $O(K)$. At ages $n>K$ expand $I-H^K$ as above. The convolution of the two spatial sums has mass $O(K^2)$ and first moment $O(K^{5/2})$. Apply four differences to the age kernel (at most one temporal). The cost per age is $O(K^2/n^2)$ including the first moment. At ages $1\le n\le K$, $s b$ is immediate from the plane polynomial $I-2H^K+H^{2K}$ with mass at most four and first moment $O(\sqrt K)$. The cost is $O(1+\sqrt{K/n})$. Age zero alone costs $O(K)$ for either test.

For $\partial b\,d_i$ at $1\le n\le K$, take one plane term $H^j$, $0\le j<2K$. For $n>j$ put both differences on the age kernel. Cost is $O(1/n)$ since $\sqrt j\le\sqrt n$. Summed first over $j<n$ then over $n$, this costs $O(K)$. For $1\le n\le\min(j,K)$ write the spatial factor in the first-hit mixture as
$$H^{j+l}=H^j+(H^{j+l}-H^j),\qquad l=n-m.$$
The difference after one spatial derivative has mass and first moment $O(n j^{-3/2})$ and $O(n/j)$ by telescoping $l$ steps with $H-I=-s/12$. The temporal derivative costs $O(1/n)$ and $O(1/\sqrt n)$ respectively after mixing over $m$. The combined weighted cost is $O(1/j)$ per age.

Sum the baseline $H^j$ over these ages **before** taking absolute values. The time coefficient is the probability of hitting by $\min(j,K)$ from each starting height other than zero, with value zero at zero. It decreases with positive height by pathwise coupling, and is even. Its mass is $O(\sqrt j)$ by the age estimates. Its first difference therefore has mass $O(1)$ and absolute first moment $O(\sqrt j)$ by telescoping, including the jump at zero. Combined with the spatial derivative of $H^j$ the cost is $O(1)$ per $j$. This gives the required $O(K)$ total. Summation by parts in CompactScore now gives the claimed cut test for the high part up to $O((K/N)^2+K/\sqrt\beta)$.

## Low frequencies

Set $r=\lceil\sqrt K\rceil$ and
$$v_{\rm sp}(t)=(1-|t|/r)_+(2H^K-H^{2K})e,\qquad v_0=0.$$
Keep exactly the same transports as in the high test on the cut. Write $w=1+|x|_1+|t|$. Spatial heat estimates and summation of the triangular profile give
$$\|v\|_\infty\lesssim K^{-3/2},\quad
\sum w|v|\lesssim K,\quad \sum w^2|v|^2\lesssim1,\quad
\|\mathrm{curl}_4 v\|_2^2\lesssim K^{-2}.$$
Indeed the heat supremum and squared spatial first-difference norm follow by integrating respectively $H(k)^K$ and $s(k)H(k)^{2K}$, giving $O(K^{-3/2})$ and $O(K^{-5/2})$. The spatial second absolute moment is $O(K)$ by variance, so multiplying the spacetime second absolute moment by the supremum gives the third bound. The time profile has squared norm $O(r)$ and difference norm squared $O(1/r)$.

Use $E S_v^2=-E\mathscr D_v S_v$. The derivative on transported generators costs $O(\beta^{-1/2}\|v\|_\infty\sum w|v|)$, since each path has length $O(w)$ and the resulting imaginary generator pairs with a scaled imaginary plaquette. In the Hessian with generators frozen, transport the insertions on a face to the same corner by the preceding factors of its ordered product, accounting for the incidence sign on inverses. A repeated insertion squares to $-1$. For distinct insertions the real quaternion product is minus the dot product of two unit colors, and its imaginary part is their cross product. Both colors differ from the common transported color by $O_{L^2}(w/\sqrt\beta)$ by the coordinate strip comparison. The dot-product error from one is half their squared difference. The cross product multiplies the face imaginary part of size $O_{L^2}(1/\sqrt\beta)$. The scalar face part differs from one by $O_{L^1}(1/\beta)$. Thus in expectation the signed Hessian, with its overall negative sign, differs from squared curl by at most $O(\beta^{-1}\sum w^2|v|^2)$ by bounded incidence. Taking square roots gives the remaining errors. On the cut the two tests sum exactly to $e$, so the same joint score projection proves the assertion.

## Consequence

Choose $K=\lfloor\min(N^{2/3},\beta^{1/4})\rfloor$ for $\beta\ge1$. The squared error is $O(N^{-4/3}+\beta^{-1/2})$. The same bound holds for $E|J_e-J_{0,e}|^2$ by projection. With $R=\min(N^{2/3},\beta^{1/4})$ the quartet estimate becomes
$$E_W|\dot\Delta_0|^2\lesssim C/R^2,\qquad
0\le E_W e^{\pm\Delta_1}-1\lesssim R^{-1}\sqrt C\sqrt{e^{6C}-1}.$$
In particular $C\le(1/3-\epsilon)\log R$ suffices for any fixed $0<\epsilon<1/3$ as $R\to\infty$. At large separation where $R=\beta^{1/4}$ this still allows only a logarithmic rotation budget.

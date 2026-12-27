# Weighted walk estimates for the Wilson separation score

This refinement of [CompactScore](CompactScore.md) keeps the spatial difference in the walk error. Write $N$ now for an arbitrary integer at least 16 with $20N\le\min(L,W_{\min})$, and $1\le K\le N$. With the same remote observations and the same single target derivative,
$$\|J-J_0\|_2\lesssim K^{-3/4}+K/N+K\log(2N)/\sqrt\beta+\beta^{-1/4}.$$
For the two-cut law one can use the same estimate with $L$ the shorter separation on its own period. For that case $J-J_0$ is the normalized derivative of the log conditional density of the remote cut. This does not use the quartet conditional positivity.

## Local frames

Use the same coordinate order in every path, with bounded multiplicity detours around any prohibited edge. If two adjacent sites are compared by a link, commute the extra step through the coordinate word to obtain the other path. This costs at most $O(w)$ faces at weight $w=1+|x|_1+|t|$. Detours at either end add a bounded cost. Thus every $N^2$ in the local frame and Bianchi errors in CompactScore can be replaced by the local $O(w)$. For the low test the derivative of a transported generator costs at most a constant times $\|v\|_1/\sqrt\beta$ by bounded multiplicity of path edges. Hence its score norm bound becomes $O(K^{-3/4}+\beta^{-1/4})$. For the high test it remains to bound the weighted $\ell^1$ norms of $sb$ and $(\partial b)d_i$ and the unweighted spatial difference of the off-cut residual.

## First hits and derivatives

Use the lazy walk decomposition. At each step update the time coordinate with probability $1/4$, otherwise update space by $H=I-s/12$. A time update has probabilities $(1/4,1/2,1/4)$ on $(-1,0,1)$. The full transition is $I-(s+\partial^*\partial)/16$. A first hit at age $h\ge1$ must end in a time update. Its kernel on starting height $t$ and spatial displacement $x$ is
$$F_h(t,x)=\tfrac14 E[f_m(t)H^{h-m}(x)],\qquad m=1+\mathrm{Binomial}(h-1,1/4),$$
$$f_m(t)=\frac{|t|}{m}4^{-m}\binom{2m}{m+t},\qquad f_m(0)=0.$$
Here and below kernels act by spatial convolution. Indeed the time walk has $m$-step density $p_m(t)=4^{-m}\binom{2m}{m+t}$. Reflection at zero and a last down step give $(p_{m-1}(t-1)-p_{m-1}(t+1))/4$ for $t>0$, which simplifies to the displayed law. There is no extra holding factor. The input kernel at age zero is $F_0(t,x)=1_{t=0,x=0}$.

For a kernel write $A$ for its absolute mass and $B$ for the absolute first moment in the sum norm. Convolutions satisfy $A(f*g)\le A(f)A(g)$ and $B(f*g)\le B(f)A(g)+A(f)B(g)$. The time factors satisfy
$$ (A,B)(f_m)\lesssim(m^{-1/2},1),\qquad
(A,B)(\partial f_m)\lesssim(m^{-1},m^{-1/2}).$$
The first follows from variance $m/2$. For the second, $f_m$ is unimodal on the positive integers by the consecutive ratio, with peak at distance $O(\sqrt m)$ and height $O(m^{-1})$ by the central binomial bound. Sum differences separately up to and after the peak using telescoping also with weight $t$. Reflect the negative half.

For $j=0,1,2$ spatial forward or backward differences,
$$(A,B)(\nabla^j H^l)\lesssim ((1+l)^{-j/2},(1+l)^{(1-j)/2}).$$
The undifferentiated estimate follows from variance. For one difference condition on the three coordinate update counts (each step chooses one uniformly). The one-dimensional lazy densities are independent given these counts. Their first differences have absolute mass at most twice the central height and first moment $O(1)$ by telescoping. Outside exponentially small binomial tails all counts are comparable with $l$ for large $l$. On the tails use the polynomial support bound. For two differences split the convolution into two nearly equal lengths and apply the one-difference bounds separately. Thus for $h\ge1$ and $i=0,1$,
$$(A,B)(\partial^i\nabla^j F_h)\lesssim(h^{-(1+i+j)/2},h^{-(i+j)/2}).$$
Again binomial tails where either update count is small are exponentially suppressed. The finitely many small ages are absorbed by the constants.

## Application to the curl

We have $b=\sum_{h=0}^N F_h*b_0$ with $b_0$ here denoting the **plane** data of CompactScore. Those data have
$$(A,B)(b_0)\lesssim(K,K^{3/2}),\quad
(A,B)(d_i b_0)\lesssim(\sqrt K,K),\quad
(A,B)(s b_0)\lesssim(1,\sqrt K)$$
by summing the heat estimates and using $s b_0=I-H^K$. The off-cut defect is $-16F_{N+1}*b_0$ there. Acting on $Du$ puts one spatial difference on $F_{N+1}$, giving $O(K/N)$ in absolute mass.

For $1\le h\le K$ place spatial differences on the plane data. The $A+B$ costs for $s b$ and $\partial b\,d_i$ at age $h$ are then respectively
$$O(1+\sqrt{K/h}),\qquad O(K/h+\sqrt{K/h}).$$
Age zero costs $O(K)$. For $h>K$ place all derivatives on $F_h$. Both costs are $O(K/h+K^{3/2}/h^{3/2})=O(K/h)$. The total is $O(K\log(2N))$. These bounds pay for all the frame errors and the approximate Bianchi substitution, since $\partial b D u$ is made of spatial first differences of $\partial b$. Substitution in the compact score proof yields the claimed estimate.

## Scaling

Choose the largest $N$ allowed by the box constraint and $N\log(2N)\le\sqrt\beta$, when it exists, and $K=\lfloor N^{4/7}\rfloor$. The single normalized score norm is $O(N^{-3/7})$, so the deterministic mixed squared tangent is $O(CN^{-6/7})$. This is $O(C(\log\beta/\sqrt\beta)^{6/7})$ when the geometry allows the coupling scale. CompactScore's change of variables gives
$$0\le E_W e^{\pm\Delta_1}-1\lesssim\sqrt C\, N^{-3/7}\sqrt{e^{6C}-1}.$$
For example $C\le (1/7-\epsilon)\log N$ with fixed $0<\epsilon<1/7$ suffices for vanishing. These are upper bounds on approximation errors, with no positive lower bound on a physical decay rate.

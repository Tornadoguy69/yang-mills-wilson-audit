# A spatial product witness from the signed Wilson amplitude

Fix the [SlabInnovation](SlabInnovation.md) reading and physical period $P$, $N=P/a$ sites per axis and $H=N/2$ slots. Assume the registered dictionary including a positive finite inner limit of $F=F_b(u)$ at sufficiently late periods, the accepted weak-coupling scaling and the hypotheses of [CutDensity](CutDensity.md). Let $L,R$ partition the link data of the two original time cuts by a spatial slab and its complement, with a deterministic assignment of seam links. Allow a bounded number of interfaces with $O(N^2)$ boundary per layer.

There is a real bounded product $U(L)V(R)$, $|U|,|V|\le1$, with
$$
 \frac{\mathbb E[h U V]}{\sqrt F}\ \ge\ \exp[-o(N^3)] .
$$
The **joint gauge average** of this product has the same response and is a unit bounded gauge-invariant detector. This excludes a loss with strictly positive exponential rate per cut site for these joint tests. It allows decay to zero. It concerns the full forecast, not a martingale difference or the response on $L$ alone.

## Spatial nuclear costs at the original period

Use the Perron-normalized positive temporal transfer $T$ on link Haar with the physical projection, $Z_j=\mathrm{Tr}(T^j)$. Write $K_j$ for its kernel. The two real unit vectors on product Haar of the cuts are
$$
 D=K_H/\sqrt{Z_N},\qquad S=M/\sqrt{Z_N F},
$$
where $M$ is the original filtered marked amplitude with the same per-step normalization. The cut law is $D^2$ times Haar and the normalized signed law is $b=S D$, since $h=M/K_H$. In particular
$$\int |b|=\mathbb E|h|/\sqrt F\ \ge\ \sqrt F/\|f\|_\infty.$$
Use $\mathbb E[h f]=F$ and conditioning. [PrivateChains](PrivateChains.md) bounds the denominator by $N^{4+o(1)}$ at fixed period. [OddDetector](OddDetector.md) improves this lower bound to $(1-o(1))\sqrt F/T_{\rm clip}$ with $T_{\rm clip}=N^{3+o(1)}$.

Let $\nu$ denote the sum of Schmidt coefficients across $L:R$ in **Haar** $L^2$. We prove $\log\nu(S)=o(N^3)$. Take $r=\lfloor\sqrt N\rfloor$ temporal steps at each end inside the two positive physical buffers. For fixed inner slice $z$, the strip kernel satisfies
$$
 \nu(K_r(\cdot,z))\le \exp(65\beta J)\|K_r(\cdot,z)\|_2.
$$
Use the unfixed Wilson integral with temporal links and spatial half weights at the two ends. Extend the partition through the strip, assigning spatial and temporal links by origin with the given seam convention. At most $J=O(r N^2)$ plaquettes have variables of both sides. Hold $z$ fixed. Remove the half-trace terms on these plaquettes, retaining all constant factors of the action and transfer. The remaining positive integral $K^0$ factors across the outer spatial split, since the integrated links have product Haar and no mixed term remains. It is bounded pointwise by $e^{\beta J}K_r$.

Each mixed half-trace is a sum of at most 64 products of real quaternion coordinates with signs and sup norms at most one. Any three basis quaternions fix the fourth for a nonzero real part. Inverses just conjugate. Expand the exponentials in absolutely convergent series of such separated terms, with total absolute coefficient sum at most $\exp(64\beta J)$. After integrating, each term without its coefficient is a rank-one function dominated in absolute value by $K^0$. Its nuclear norm equals its Haar two-norm. Summation proves the strip bound.

Write $M=T^r M' T^r$ in temporal coordinates. Pointwise $|M'|\le\|f\|_\infty K_{H-2r}$ by positivity of the path integral. For each pair of inner fields the nuclear norm of the tensor of the two outer kernels is at most the product of the two strip bounds. Integrate against $|M'|$ and use Cauchy in the two inner fields, with $\int\|K_r(\cdot,z)\|_2^2 dz=Z_{2r}$. This gives
$$
 \nu(S)\le e^{130\beta J}\frac{\|f\|_\infty}{\sqrt F}
 Z_{2r}\sqrt{Z_{N-4r}/Z_N}.
$$
Equivalently, test first against finite-rank contractions and take the supremum. Here $1\le Z_N\le Z_{N-4r}\le Z_{2r}$ eventually. The rectangular torus of temporal length $2r$ and spatial sides $N$ at the original coupling satisfies the moment assumption by [the rectangular deficit comparison](https://github.com/TORNADOG69/yang-mills-wilson-audit/blob/5a50d33/Wilson-Deficit-Product-2026-12-12.md). Both $r$ and $\beta$ diverge with $\beta=O(\log N)$. Thus CutDensity gives $\log Z_{2r}=o(N^3)$, while $\beta J=O(N^{5/2}\log N)$. The shortened traces are only bounds. The reading stays normalized by $Z_N$.

## Bounded vector witness and signs

Use real Schmidt factors $S(l,r')=\langle X(l),Y(r')\rangle$, splitting each singular value equally by square roots. Write $u=\|X\|$, $v=\|Y\|$. Then $\int u^2=\int v^2=\nu(S)$. Pairing the two unit-vector fields against the signed law gives
$$
 \int b\,\frac{S}{uv}=\int\frac{S^2 D}{uv}
 \ \ge\ \frac{(\int|b|)^2}{\int Duv}
 \ \ge\ \frac{(\int|b|)^2}{\|D\|_{\rm op}\nu(S)} .
$$
Use zero where $uv=0$. The first inequality is weighted Cauchy using $D\ge0$ pointwise. The operator norm in the last expression is across the spatial bipartition and is at most $\|D\|_2=1$. Expanding both factors would cost the larger nuclear norm of $D$ here. In particular a flat Schmidt spectrum on a common unit spectator factor cancels from the improved denominator.

Take scalar signs of the two fields against the same independent standard Gaussian sequence. Conditional on the fields, the mean product is $2\arcsin(S/(uv))/\pi$ by uniform angle in their plane. Use arbitrary signs on zero vectors. The series converge almost surely for almost every input by square summability and Fubini. Since $x\arcsin x\ge x^2$, some product achieves at least $2/\pi$ times the preceding lower bound. One may approximate signs by bounded continuous functions on each compact link space in marginal $L^1(|b|)$ with arbitrary slack.

Averaging the product over the full vertex gauge group preserves response by invariance of the signed law. It need not be a product of individually invariant factors. If both sides can observe a connected seam on each cut with two noncommuting loops, a common tree and two loop axes fix seam frames up to a common center per cut almost surely. First average interior gauges separately, then use common Haar rotations in the seam frames. Fixing those rotations produces individually invariant factors since the remaining common center can be extended over the private vertices, and some rotation attains at least the average. Disconnected seams can leave relative center signs. Adding a joining path would change the observations. No such path is presumed.

The lower bound can depend on the entire right region, period and cutoff. The mesh limit is first at fixed reading and period, then extracted periods, then late readings. No positive limiting detector response or decay ratio follows.

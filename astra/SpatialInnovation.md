# Removing the far forecast before spatial factorization

Use [SpatialProduct](SpatialProduct.md), including its spectral and scaling hypotheses. On the same original periodic law take the near cut $A=(x,y)$ at slots $0,H$ and the exterior pair $C=(z,w)$ at slots $N-d,H+d$, respectively, $0<2d<H$. The source $f$ is the literal signed shear inside the first half, between $x$ and $y$. Assume $d$ is a fixed positive physical displacement in lattice slots with allowed rounding. In particular $d\ge\lfloor\sqrt N\rfloor$ eventually. The construction also works with unequal positive outward displacements by adjusting the kernels at the two ends.

Put $h=P_A f$, $k=P_C f=P_C h$, $\Delta=h-k$, $g=P_A\Delta$, $F=\|h\|^2$. The screening identity follows by cutting at $A$. Define $\lambda=\|\Delta\|^2/F$. For bounded near tests $W$ the normalized pairing in the question is $\mathbb E[g W]/\sqrt F$. In particular
$$
 \langle g,h\rangle=F-\|k\|^2=\lambda F,\qquad
 \lambda\sqrt F\le\|g\|\le\sqrt{\lambda F}.
$$
One must not use $\Delta=g$. Both are real gauge invariant. The admissible test class determines which of the following lower bounds applies.

## Exact subtraction

Using $\odot$ for pointwise products, ordinary composition elsewhere, the conditional kernels are
$$
 k(z,w)=\frac{(T^d M T^d)(z,w)}{K_{H+2d}(z,w)},\qquad
 B=T^d (K_{H-2d}\odot k)T^d,\qquad
 g=\frac{M-B}{K_H}.
$$
Indeed the near and far joint density is $K_d(z,x)K_H(x,y)K_d(y,w)K_{H-2d}(w,z)/Z_N$. The product of the two short transfers with the unmarked *exterior* arc weighted by $k(z,w)$ gives $B(x,y)$ after integrating over $z,w$. Its orientation follows from symmetry of the unmarked kernels. In particular no transpose of the signed insertion and no change of period is required.

Let $S_\Delta=(M-B)/\sqrt{Z_N F}$, $D=K_H/\sqrt{Z_N}$. The signed density for the normalized near response is $b_\Delta=S_\Delta D$ relative to Haar. Its $L^1$ norm is at least $\lambda\sqrt F/\|f\|_\infty$ since $\mathbb E[g f]=\lambda F$. One can replace the denominator by the [OddDetector](OddDetector.md) threshold at a cost of at most $\|T_{\rm clip}B_{\rm clip}-f\|_2$ subtracted from the numerator, using $\|g\|\le\sqrt F$.

Peeling $r=\lfloor\sqrt N\rfloor$ steps from each end of $M-B$ gives a core pointwise bounded by $2\|f\|_\infty K_{H-2r}$ since $|k|\le\|f\|_\infty$. Thus
$$
 \nu(S_\Delta)\le
 2 e^{130\beta J} Z_{2r}
 \sqrt{Z_{N-4r}/Z_N}\,\|f\|_\infty/\sqrt F .
$$
Apply the signed-only vector construction of SpatialProduct directly to $S_\Delta$ with $D\ge0$. For a class containing all jointly gauge-averaged bounded products on the complete split cuts,
$$
 \Gamma\ \ge\ \frac{2\|b_\Delta\|_1^2}{\pi\|D\|_{\rm op}\nu(S_\Delta)}
 \ \ge\ \lambda^2\exp[-o(N^3)] .
$$
Take the zero lower bound if $g=0$. No subtraction of two nearly equal witness lower bounds is used. This estimates the loss in scalar product detection given the actual innovation. It is not an independent estimate of $\lambda$.

## Literal spatial restriction

Now keep only link subsets $L',R'$ of the two sides in a prescribed spatial region, writing $E=(L',R')$. A bounded function of these links is a near test. No exterior frame, separator fields or extra shared tree are provided. The exact best normalized response among arbitrary unit bounded tests here is
$$
 m_E=\|P_E g\|_1/\sqrt F=\|\bar b_\Delta\|_1,
$$
where the bar integrates out omitted links against Haar. The sign test attains it. For all unit $L^2$ tests on $E$ the answer is $\|P_E g\|_2/\sqrt F$. Gauge averaging is harmless for both optima. Neither value is implied by the norm on the complete cuts.

For a product test on this smaller region, use both spatial Schmidt decompositions $S_\Delta=\langle X,Y\rangle$, $D=\langle U,V\rangle$. Integrate $X\otimes U$ over omitted left links and $Y\otimes V$ over omitted right links. The resulting two vector fields have inner product $\bar b_\Delta$, and the integral of each norm is at most $\sqrt{\nu(S_\Delta)\nu(D)}$ by Cauchy. Normalize the vectors pointwise and round with shared Gaussian signs. As $x\arcsin x\ge x^2$, the normalized response is at least
$$
 \frac{2m_E^2}{\pi\,\nu(S_\Delta)\nu(D)}.
$$
Here $\nu(D)$ has the same strip estimate with the mark replaced by one. Joint gauge averaging leaves the support in $E$ and preserves response. Separately invariant factors require the extra frame qualifications of SpatialProduct. This argument also works for separate side summaries by pushing the vector measures forward with their respective Haar marginals. It does not justify an arbitrary joint compression.

**Open.** The scalarization costs may diverge and the restricted signed mass can disappear. In particular the separate full-forecast detection result gives no positive lower for $m_E$. All powers are taken at fixed reading and physical period first. There is no uniform physical contraction or proof of the near-to-balanced comparison here.

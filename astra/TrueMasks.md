# True masks and fresh masks

Dec 27. Two independent reviewers obtained the decoding below. Use [Erasure](Erasure.md) with $P=2L$, $L\ge2$, spatial sides $2P$, the actual coupling, and natural logs. Only time doubles in the purity test.

Attach independent coins given the same ring, using $b/k$ on each candidate at both cuts. Let $A,C$ each record the respective flags and surviving links, $R$ the augmented law of $X,Y,A,C$, $p$ its input marginal. The fresh law
$$Q=p(dx,dy)R(da\mid x)R(dc\mid y)$$
resamples the neighbors independently given the respective inputs.

Under $R$ the temporal lists use distinct factors even at $L=2$ when neighbor slices coincide. Each flag replaces $k$ by $b$ and each failure by $k-b$. Failures contain no omitted link since each staple is retained. Given both outputs, omitted links at $X$ have density proportional to the entire spatial Boltzmann factor on $X$ times
$$\prod_{e\ \mathrm{flagged}}\exp(-6D(x_e,s_e))$$
in product unit Haar on those links. Both spatial half weights give one full weight. All remaining factors depend only on retained links, omitted links at $Y$, or the environment. Similarly at $Y$. Hence
$$R(dx,dy\mid a,c)=R(dx\mid a)R(dy\mid c).$$
Within-cut interactions are allowed. Staples and transported neighbors transform in the link endpoint frames. The decoder is gauge equivariant. Temporal gauges and all center sectors remain integrated.

By [purity data processing](CutComparison.md), [the information test](MutualInformationAudit.md) and $\sqrt p=K_L/\sqrt{Z_P}$,
$$\boxed{z_{\rm fine}=2\ell_P-\ell_{2P}\le-\log\mathcal A(R_{AC})\le2I_R(A;C)}.$$
There is **no thermal hypothesis** in this direction. In fact
$$\alpha(Q_{AC})\le\alpha(p)\le\alpha(R_{AC}),\qquad I_Q(A;C)\le I_p(X;Y)\le I_R(A;C).$$
The true surviving law includes all mask probabilities and integrated interactions.

Erasure's count holds with failure probability at most $\epsilon=\min(1,6e^{-M/16}+2e^{-Me^{-32}/8})$ for either pair by unchanged one-end marginals. Conditioning on both counts succeeding under $R$ preserves decoding since success is output-measurable. For $\epsilon<1$, the conditioned output angle plus $\arcsin\sqrt\epsilon$ bounds the fine angle by affinity with the unconditioned output. A probability tail alone gives no such entropy bound.

## Exact entropy excess

In the base $R_{XA}\otimes R_{YC}$ the densities of $R,Q$ are respectively the output and input likelihood ratios $u(a,c),g(x,y)$. Thus
$$\gamma=I_R(A;C)-I_p(X;Y)=D(R\Vert Q)=I_R(A;Y,C\mid X)+I_R(C;X\mid Y).$$
For $L\ge3$ use the three-slice windows centered on each input. Internal temporal links and coins add no cross information given the windows by nearest-layer factorization. The joint window density divided by its product marginals is $Z_P$ times the two intervening kernels of length $L-2$ divided by the two return kernels of length $P-2$ that close each window separately. Internal factors cancel. With $f(t)$ as in Erasure the expected endpoint log densities cancel by stationarity. Subtract $I_p=2f(L)-\ell_P$ to get
$$0\le\gamma\le2[f(L-2)-f(L)-f(P-2)+f(P)]
=2(D_{L-1}+D_L-D_{P-1}-D_P),$$
where $D_t=f(t-1)-f(t)$. Since $D_t-D_P$ is nonnegative decreasing and $f(h)\le\ell_h$, this is at most $2d_{L-1}+2d_L$ for $d_t=(\ell_h-\ell_P)/(t-h)$, $1\le h<L-1$. The guard formula needs no such $h$. Marginalizing KL and using Jensen on affinity gives
$$\alpha(R_{AC})-\alpha(Q_{AC})\le\arccos e^{-\gamma/2}.$$

## Fresh loss and tails

Let $\mu$ be the one-cut law. For $0<d=d_L\le1$, $1\le h<L$ and $a\ge0$,
$$I_p-I_Q(A;C)\le8d[2+\log(1/d)+a]+2E_p[(\log g-a)_+].$$
Let $p_x=p(dy\mid x)$ and $v_A=R(dy\mid A)$. By decoding and conditional data processing,
$$E_{XA}D(v_A\Vert p_x)=I_R(A;Y\mid X)\le2d.$$
Thus the mean squared distance of roots is at most $2d$. Replacing $v_A$ by $q_A=(1-d)v_A+d\mu$ raises this bound to $4d$ by concavity of affinity. Under $Q$, $I(X;Y\mid A)\le E_{XA}D(p_x\Vert q_A)$ by the chain rule. For positive numbers
$$t\log(t/s)-t+s\le(2+\log_+(t/s))(\sqrt t-\sqrt s)^2.$$
For $r=\sqrt{t/s}\le1$ the difference divided by $s$ is $3r^2-4r+1-2r^2\log r$, decreasing to zero since $r-1-r\log r\le0$. Above one this difference has derivative zero at one and second derivative $6-2/r^2-4/r\ge0$. Clip the log at $a+\log(1/d)$ and use $q_A\ge d\mu$ and squared distance at most $t$ on $t>s$. Sum both one-sided bounds by fresh conditional data processing.

Set $b_0=2\ell_L-\ell_P$ and $r_0=\mu_L/\mu_P$, where $\mu_j(x)=K_j(x,x)/Z_j$. Kernel Cauchy gives $g\le e^{b_0}r_0(x)r_0(y)$. Consequently $E_p\sqrt g\le e^{b_0/2}$ by Cauchy with the actual marginals, and
$$\Pr_p(\log g>b_0+t)\le e^{-t/2}.$$
Taking $a=b_0+2\log(1/d)$ yields $8d[b_0+3\log(1/d)+5/2]$ as a loss bound. This verifies also the looser constant 3 from a two-marginal union bound.

For a joint refinement put $s=E[g\mid A,C]$ in the product base above. Let $H=\int(\sqrt g-\sqrt s)^2$. The projection of $\sqrt g$ on output functions has squared residual at most $\gamma$, by testing $\sqrt u$ and using $D(R\Vert Q)$. The affinity with $\sqrt s$ is at least the squared norm of that projection by conditional Jensen, so $H\le2\gamma$. Also $H\le8d$ by Erasure. The loss equals the integral of $g\log(g/s)-g+s$. Under $Q$, $E_Q(1/s)\le1$, hence $E_Q(g/s)^{1/3}\le e^{b_0/3}$ by Hölder. Apply Jensen on the measure with density $1_{g>s}(\sqrt g-\sqrt s)^2$ of mass $m\le H$, dominated by $Q$. Its log-ratio integral is at most $m[b_0+3\log(1/m)]$. Thus for $w=\min(2\gamma,8d)\le1/e$,
$$I_p-I_Q(A;C)\le w[2+b_0+3\log(1/w)].$$
The $1/e$ restriction ensures monotonicity of the tail term alone. Use continuity at zero.

## Two obstructions for abstract positive transfers

Take $T=\lambda I+(1-\lambda)\Pi_N$ with uniform reset and $N\lambda^P=1$. Then $Z_j=1+(N-1)\lambda^j$, $Z_P=2-1/N$. Expand each edge as identity or reset with its displayed weight. Erase a cut when both adjacent edges reset. The true omitted site is conditionally uniform and independently decodable. The ring weight of erasure before normalization is $(1-\lambda)^2$ since $\mathrm{Tr}(\Pi_N T^{P-2})=1$. By symmetry its probability given that site is $\pi=(1-\lambda)^2/Z_P$. Fresh flags are independent erasures with $I_Q=(1-\pi)^2 I_p$.

1. For integer $t\ge2$, set $N=2^{t^3}$, $P=4t^4$, $L=P/2$, $h=P/4$, $\lambda=2^{-1/(4t)}$. Then $0\le d\le\log N/t^4$ and $\pi=\Theta(t^{-2})$. The all-identity component has probability $1/Z_P$, with identical uniform endpoints. Conditioning on its indicator costs at most $\log2$, so $I_p\ge(\log N)/2-\log2$. The fresh loss grows at least linearly in $t$ while $d\to0$. This refutes a universal fresh loss bound $Cd$.
2. For $4\mid P$, $N=2^P$, $\lambda=1/2$ take the same fractions $h,L$ of $P$. The probability of equality at distance $j$ is
$$c_j=N[\lambda^j+(1-\lambda^j)/N][\lambda^{P-j}+(1-\lambda^{P-j})/N]/Z_P.$$
Thus $c_L\to1/2$ and $c_h-c_L=O(2^{-P/4})$. The row is uniform off the diagonal so $I_j=\log N-H_{\rm bin}(c_j)-(1-c_j)\log(N-1)$, giving $I_h-I_L=O(P2^{-P/4})$. Yet conditioning on first erasure $E=1$ makes endpoints independent. Pinsker on equality given the first input yields $\gamma\ge I_R(E;Y\mid X)\ge2\pi(c_L-1/N)^2\to1/16$ for the lower bound. A flat information profile alone cannot force small excess.

Neither example is a Wilson counterexample. What remains for this seed route is e.g. $I_R(A;C)\le .011$ nats on the required actual rows in each direction at bounded physical length. Neither a small excess nor a count of flags forces this. No change is made to the registered shear or the order of limits.

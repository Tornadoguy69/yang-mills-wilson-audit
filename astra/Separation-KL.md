# Separation cost from one-step conditional information

This is for the actual four-dimensional periodic Wilson kernel, in any direction, with the full gauge projection. It does not assume a scalar gap or dominance of the vacuum. It gives a separation factor, with an entropy price that has not been bounded along the continuum trajectory.

Let $T$ be the one-step physical transfer with its top eigenvalue divided out, $K_j=T^j$ in kernel notation, $Z_j=\mathrm{Tr}(T^j)$, $\ell_j=\log Z_j$. Spatial Haar is the base. Fix the same spatial box and coupling throughout. Use the stationary cyclic law of length $P=4L$ in lattice units, $L\ge2$. Write $X=X_0,Y=X_L,Z=X_{P-L}$ for the complete spatial cuts and $J=X_1$. Their $X,Y,Z$ law is precisely the quartet weight $W$ of WilsonRotation.md. The following inequality holds for $1\le h<L$:
$$ I(J;Y\mid X)\ \le\ \frac{\ell_h-\ell_P}{L-h}=:d. $$
The same applies to $J'=X_{P-1},Z$ given $X$.

**Proof.** Let $\mu$ be the density of any slice, $\psi$ the positive finite-box Perron function and $Q(x,j)=T(x,j)\psi(j)/\psi(x)$ a reference transition only. For $1\le t\le P$ define
$$ f(t)=\mathbb E\log\frac{K_t(X,X_t)}{\sqrt{\mu(X)\mu(X_t)}}. $$
In particular $X_P=X$, $\mu(x)=K_P(x,x)/Z_P$ and $f(P)=\ell_P$. Kernel Cauchy for the positive operator $T^t$ gives $K_t(x,y)^2\le K_t(x,x)K_t(y,y)$. Thus $f(t)\le\int\mu\log(K_t(x,x)/\mu(x))\le\ell_t$. For $2\le t\le P$ the conditional density of $J$ given $X,X_t$ is
$$ T(X,j)K_{t-1}(j,X_t)/K_t(X,X_t). $$
Its expected KL divergence to $Q(X,\cdot)$ is $D_t=f(t-1)-f(t)$ by stationarity of both $\log\psi$ terms and of the endpoint densities. The KL chain rule gives $D_t=D_P+I(J;X_t\mid X)$. These numbers are nonnegative and nonincreasing by the conditional Markov property along the open chain with $X$ fixed. Hence $(L-h)I(J;Y\mid X)\le f(h)-f(L)\le\ell_h-\ell_P$.

**Finite rotations.** Let $U_s$ be fixed linkwise left rotations of the cut $X$ with velocities $u_e$ in quaternion units. Allow frozen-coordinate-dependent velocities if $U_s$ preserves Haar and follows these same geodesics at fixed frozen coordinates. Write $C=9\beta\sum_e|u_e|^2$ or a uniform upper bound, and put
$$ R(X,j)=T(U_1X,j)/T(X,j),\quad M_Y=\mathbb E[R(X,J)\mid X,Y],\quad M_Z=\mathbb E[R(X,J')\mid X,Z]. $$
The two means equal $K_L(U_1 X,Y)/K_L(X,Y)$ and its $Z$ analogue by kernel composition. In particular $\exp\Delta=M_Y/M_Z$. Then
$$0\le\mathbb E_W e^{\pm\Delta}-1\le 2\sqrt{2d}\,\exp(16C).$$

Indeed for $r\ge1$ or $r\le0$ convexity of $\log T(U_sx,j)+Cs^2/2$ gives $R^r\le \exp(Cr(r-1)/2)\,T(U_rx,j)/T(x,j)$. This curvature follows from four half-spatial plaquettes per edge with four participating speeds per face, plus one temporal face per edge. Positive integration preserves the lower log curvature. Integrating against the true two-neighbor law gives $\mathbb E R^r\le\exp(Cr(r-1)/2)$ since $\int T(U_r x,j)K_{P-1}(j,x)\,dx\,dj=\int K_P(U_rx,x)\,dx\le Z_P$ by kernel Cauchy and Haar preservation.

Let $V$ be total variation distance between the conditional $J\mid X,Y$ and $J'\mid X,Z$ laws (half the $L^1$ distance). Each differs from the same one-step law given $X$ by expected squared TV at most $d/2$ by Pinsker, so $\mathbb E V^2\le2d$. Set $B_Y=\mathbb E[R^2\mid X,Y]$ and similarly $B_Z$ using $J'$. Weighted Cauchy gives $(M_Y-M_Z)^2\le2V(B_Y+B_Z)$. Interchanging $Y,Z$ in the quartet gives
$$ \mathbb E_W e^\Delta-1=\tfrac12\mathbb E_W\frac{(M_Y-M_Z)^2}{M_YM_Z}
\le\sqrt{2d}\,[\mathbb E(B_Y+B_Z)^4]^{1/4}[\mathbb E M_Y^{-4}M_Z^{-4}]^{1/4}.$$
The last two fourth moments before rooting are bounded by $16\mathbb E R^8$ and $\mathbb E R^{-8}$ by Jensen and Cauchy. This gives $2\sqrt{2d} e^{16C}$.

**Infinitesimal version.** Put $S=\partial_s\log T(U_sX,J)|_{s=0}$. The same argument with the tangent inequality gives $\mathbb E e^{tS}\le e^{Ct^2/2}$ for either sign. For $0<d\le1$ clip $S$ at $\pm b$, $b^2=2C\log(e/d)$. The difference of the two conditional means of the clipped score has squared expectation at most $4b^2\mathbb E V^2\le8b^2d$. Each conditional tail has squared norm at most $\mathbb E[(|S|-b)_+^2]\le4C e^{-b^2/(2C)}$ by tail integration and Jensen. Thus
$$\|\partial_s\Delta_s|_{s=0}\|_{L^2(W)}\le4\sqrt{Cd\log(e/d)}+4\sqrt{Cd/e}.$$
Zero $C$ or $d$ gives zero directly. This uses no Gaussian field approximation.

**Scaling.** In the aspect-two seed $n=2L$ with transverse side $4L$. Take $h=\lfloor L/2\rfloor$. A bounded $\ell_h$ gives an $O(1/L)$ information bound and vanishing mixed MGF excess at bounded $C$. Even $\ell_h=o(L)$ suffices there. These are auxiliary traces with unchanged spatial box, not bounds supplied by compactness of normalized marginals. $\ell_h\le 2\ell_h-\ell_{2h}$ by monotonicity, so a corresponding aspect-eight entropy bound works. The result does not control a growing sum over every spatial link or a displacement with $C$ of order $\beta/a$. A uniform bound on these traces on the accepted rows and control of cumulative loss at physical compression remain open.

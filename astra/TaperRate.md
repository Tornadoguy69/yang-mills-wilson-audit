# Quantitative cost of the two-step spatial translation

Use [SymmetricTaper](SymmetricTaper.md) with $M=\lfloor\beta^{1/60}\rfloor$, $L=M^{10}$ and $V=N^3$. For sufficiently fine mesh, $M\ge2$. All constants below are independent of $M$ unless indicated. The physical collar width goes to zero since $\beta=O(\log N)$.

## Symbols

Choose $M$ evenly spaced jump points $\alpha$ in $[\pi/3,2\pi/3]$ with mutual spacing at least $c/M$. On $[-\pi,\pi]$ let
$$
 \phi_\alpha(\theta)=2\theta-2\pi\,\operatorname{sgn}(\theta)1_{|\theta|>\alpha}.
$$
Take $A(e^{i\theta})=i$ times its Fejér mean with kernel $F_M=M^{-1}(\sin(M\theta/2)/\sin(\theta/2))^2$ and normalized circle measure. The derivative of the mean is $2-F_M(\theta-\alpha)-F_M(\theta+\alpha)$. Therefore $|c_k|\le2/|k|$ for $0<|k|<M$, and
$$
 C_0=\sum|c_k|\le4(1+\log M),\quad
 C_1=\sum|k c_k|\le4M,\quad
 C_2=\sum k^2|c_k|\le4M^2.
$$
Within $\pi/6$ of zero the derivative differs from two by $O(1/M)$, and the odd mean vanishes at zero. Elsewhere, at circle distance $d$ from the nearer jump the error in the exponential is $O(\min(1,1/(Md)))$. Indeed average the linear part symmetrically at the evaluation point. Only the tail $|\theta'|\ge d$ of the averaging kernel can encounter a jump, and $F_M(\theta')\le C/(M|\theta'|^2)$ on $[-\pi,\pi]$. Summing the squared error over the regularly spaced jumps costs $O(1)$ by summability of inverse squares. Thus the mean squared symbol error is at most $C|e^{i\theta}-1|^2/M$.

## Flow constants

The tangent projection onto the orthogonal complement of a unit quaternion is 1-Lipschitz in that quaternion in operator norm, by restricting to the plane of the two unit vectors. Hence the projected vector field has Lipschitz constant at most $2C_0$ in counting two- and four-norms. The Gronwall factor for $DU$ through time one is bounded by $C M^8$. With $d_p=\|DU_0\|_p$ the following bounds result.

* The radial defect is bounded in two-norm by $C C_2 M^{16}d_4^2$.
* The Leibniz defect on two links obeys the same bound. In the equation for $G$ the factor $Av$ costs at most $C_0$ in sup norm, $D(Av)=A Dv$, and applying $A$ to the radial defect costs at most $C_0$. Thus the combined two-norm of both remainders is bounded by $C M^{18}(1+\log M)d_4^2$.
* The second taper term has $\|A^2 v\|_2\le C C_0 C_1 M^8 d_2$. The initial $G$ has norm at most $C C_1 d_2$.

Consequently the symmetric action change divided by $V$ is bounded on the good event of SymmetricTaper by
$$
 C\left(\frac{M^2}{L}+
 \frac{L M^{18}(1+\log M)}{\sqrt\beta}
 +\frac{M^9(1+\log M)}{L}\right).
$$
Indeed the leading change is the squared first taper correction. The Duhamel error divided by $\sqrt{LV/\beta}$ is at most $C(1+\log M)(M^{18}/\sqrt\beta+M^9/L^2)=o(1)$, so its square costs no more than its linear contribution. On the plateau the normalized endpoint correction costs $O(M^{-1/2}+M^{18}/\sqrt\beta)$ by the averaged symbol bound and the radial defect alone. The displayed terms are $O(M^{-1/2})$ for the stated parameters.

## Probability and scale

The ordinary good event still has exceptional probability smaller than every inverse power of $N$. For the negative action tails use threshold $V/\sqrt M$ for all $2M$ fixed bijections. Thus outside a superpolynomially small exceptional set some branch has positive-sign cost at most $C V/\sqrt M$. There is no need to compare the exception with the unknown innovation. Compare it with the squared translation difference of $h$ as in CovariantShift. With the selection-event change of variables this proves, for the stated fixed-reading and sufficiently late fixed-period inner limit,
$$
 \lambda\ \ge\ c_{t,s}(a/s)^2(1+M)^{-1}\exp[-C N^3\beta^{-1/120}].
$$
Here $s$ is the fixed nonzero physical displacement in the telescope. The exponent remains divergent. This is a rate for the actual near-versus-outward innovation. The additional nuclear cost in SpatialProduct is still qualitative, and there is no positive uniform detector floor.

For the last-link result for $h$ the same rate in the exponent works. The number of fixed prefix maps is polynomial in $N$, and $O(\beta L N^2)$ mixed-face costs and $O(\beta N^2)$ variance-comparison costs are smaller than $V/\sqrt M$. In applying this to $g=P_A\Delta$ the squared displacement might already be exponentially small. The superpolynomial exceptional-set estimate by itself is then insufficient. Use the fixed-parameter argument of [SpatialLastLink](SpatialLastLink.md) for $g$.

### Quantitative repair for the projected difference

First apply the complete rate to the translated difference $H$ in SpatialLastLink. The same proof applies with its own positive fourth-difference constant and polynomial cap. Thus the squared two-step displacement of $g$ divided by $F$ is at least $\exp(-C V\beta^{-1/120})$ after absorbing polynomial factors.

Use a slower family on the prefixes only, $m=\lfloor\beta^{1/6000}\rfloor$, $L=m^{10}$. In the exponential fourth-moment estimate of SpatialLastLink take $\eta=m^{-48}$. Since $L/\beta=o(\eta)$ the exception has probability at most $e^{-c\eta V}$ eventually, negligible even against the preceding displacement as $48/6000<1/120$. The normalized action contribution linear in the nonlinear remainder now costs at most $C m^{18}(1+\log m)\sqrt{L\eta}=O(m^{-1}(1+\log m))$. For the endpoint radial defect the corresponding cost is $O(m^{18}\sqrt\eta)$. The squared error terms are smaller. All other terms including the union over prefixes and the negative action exceptions at threshold $V/\sqrt m$ fit the same comparison. Thus
$$
 \max_e \|(I-P_{A\setminus e})g\|^2/F
 \ \ge\ \exp[-C N^3\beta^{-1/12000}].
$$
No assertion of a specified edge or marginal patch detector is made.

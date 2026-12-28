# Dense phase sums and the residual discrete observation

This addresses simultaneous nonlinear response to many overlapping angular measurements on the original time cuts. The measurements below are constructed. They do not include all the information in the short loops.

## Exact coordinates

Retain a tree and two extra chords per connected observed component with enough cycles. Transport every remaining link to the root along the tree. Use the imaginary parts of the first two based loops and Gram-Schmidt with positive orientation to fix axes. Nondegeneracy holds almost surely by finite Wilson absolute continuity, since the extra chords are distinct. Root conjugation rotates the frame with the quaternions. Thus the coordinates of all remaining based links are gauge invariant. Old observations can contain the off-block links and any phase-free data as specified below.

Write a quaternion as $(\sqrt r e^{i\alpha},\sqrt{1-r} e^{i\gamma})$ using these axes. Haar gives uniform $r$ and two independent uniform phases by normalized complex Gaussians. Include the radii in the old data. Choose $m=2^n$ phases from new links, one or both per link. The other phases can be old. Old data must be measurable without the selected phases. Work conditionally on **all** phase-free variables including hidden Wilson links in original coordinates. The frame uses none of the selected links. Each temporal or spatial plaquette uses any given link at most once on these lattices. Given other links the Wilson exponent on a link is linear, $\beta t\cdot U$, $|t|\le6$, in orthogonal quaternion coordinates. Consequently the two phases have separate first harmonics of strength at most $6\beta$.

## All rows at once

Take the Sylvester matrix $A=\left(\begin{smallmatrix}1&1\\1&-1\end{smallmatrix}\right)^{\otimes n}$ and observe
$$ W=q A\phi\pmod {2\pi}$$
for the selected angle vector $\phi$ and positive integer $q$. Every row uses every phase. Even $q=1$ suffices. For $H_0=1+6\beta$ and $m$ large with $\sqrt m\ge H_0$, the conditional density of $W$ against probability Haar is within
$$\eta=C\exp[-m/(48H_0)]$$
of one in supremum norm, uniformly in the phase-free data.

Indeed define $E_H(y)=\sum_i\min(y_i^2/H,|y_i|)$. A frequency $k\ne0$ on the output gives $y=qA^\top k$ on the input. Color links by spatial orientation and transverse checkerboard parity on the even torus. No two links of one color share a plaquette. Choose a color carrying at least $E_{H_0}(y)/6$, condition on the other phases, then integrate the independent first-harmonic phases. For one coordinate at frequency $j$, shift the periodic Fourier contour in the damping direction by $s=\min(|j|/H_0,1)/2$. For strength $x\le6\beta$ the normalized absolute coefficient is at most
$$\exp[-s|j|+x(\cosh s-1)]\le\exp[-\min(j^2/H_0,|j|)/4].$$
This uses $\cosh s-1\le s^2$ here. Taking absolute values before removing conditioning gives the product bound $\exp[-E_{H_0}(y)/24]$. This argument allows interacting links of different colors.

Since $Ay=qm k$, $\|y\|_1\ge m$ and integrality gives $E_{H_0}(y)\ge m/H_0$. To count codewords of cost at most $L$, set $y'=A^\top k$, $H=\sqrt m$. Then $E_H(y')\le L$. Truncate $y'/H$ toward zero coordinatewise to get $z$. The remainder $r'=y'-Hz$ satisfies $\|z\|_1\le L/H$ and $\|r'\|^2\le HL$. Encode also
$$u=k-\mathrm{round}(HAz/m),\qquad
 \|u\|_1\le2\|k-HAz/m\|^2=2\|r'\|^2/m\le2L/H.$$
The scalar inequality uses nearest integer rounding with fixed ties. Padded signed unit steps encode $(z,u)$ in at most $(2m+1)^{3L/H}$ words. Sum the Fourier majorant over unit intervals of cost starting at $m/H_0$. Since $3\log(2m+1)/H\le1/48$ eventually, the geometric sum gives the stated bound. Absolute convergence identifies the actual density.

## Where the signal survives

For any old field $X$ as above put $b=f-P_X f$. The literal mark is phase-free by temporal separation. Conditional on $X$, the signed density of $W$ with mark $b$ is bounded by $\eta\,\mathbb E[|b|\mid X]$ by subtracting the constant density. Division by the ordinary density gives
$$
 \|P_{X,W}h-P_X h\|^2\le\frac{\eta^2}{1-\eta}\mathbb E b^2.
$$
Use [PrivateChains](PrivateChains.md) to pay this polynomial cost. At fixed reading and sufficiently large fixed period, with $m/(\log N)^2\to\infty$, this beats every inverse power, including after division by the actual $F$. The same is true for a polynomial number of disjoint blocks by successive conditioning, including all other blocks in the phase-free complement of the active one. Their independence is unnecessary.

The map has $(q\sqrt m)^m$ sheets by its determinant. Take the principal lift $\psi$ of $W$ in $[-\pi,\pi)^m$ and let
$$J=\phi-A^\top\psi/(qm)\pmod{2\pi}.$$
This lies in the finite kernel. Together $J,W$ recover every phase. Thus, after observing $W$, the discrete additional observation $J$ carries all but the above error of the total phase gain by orthogonality. With dyadic blocks of size comparable to $(\log N)^3$, $q=1$, this takes only $O(\log\log N)$ additional bits per phase. This assertion retains $W$ as side information. Conditioning on arbitrary sheets before the sums would invalidate the Fourier argument. No conclusion about the total size or spatial localization of that gain follows.

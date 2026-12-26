# Two-cut normalized comparison for the M151 interface

Work on the actual positive Wilson transfer with spatial size \(2n\), temporal size \(n\), and all physical states retained. The direction can be arbitrary. The same argument works on any fixed spatial torus. Write \(Z_j=\mathrm{Tr}(T^j)\), \(p_0=\lambda_0^n/Z_n\), \(z=2\log Z_n-\log Z_{2n}\) and use \(r+s=n\) with \(r,s\ge1\). The joint density of the two complete spatial slices on the short periodic torus is \(\rho(x,y)=K_r(x,y)K_s(x,y)/Z_n\), where \(K_j\) are the positive symmetric kernels of \(T^j\) on product Haar with the temporal gauges integrated. All spectral bounds below include all electric sectors.

For every probability density \(\sigma=f^2\), \(f\ge0\), Cauchy twice gives
\[
 \mathrm{Aff}(\rho,\sigma^{\otimes2})^2
 \le \langle f,T^r f\rangle\langle f,T^s f\rangle/Z_n\le p_0.
\]
Here affinity is the integral of the geometric mean of densities and \(H=\sqrt{1-\mathrm{Aff}}\) is Hellinger distance. Equality is achieved for even \(n\), \(r=s\), by taking the top wave function. Since \(p_0^2\le e^{-z}=\sum p_j^2\le p_0\), one has
\[
 z\le-4\log\mathrm{Aff}(\rho,\sigma^{\otimes2})\le2D(\rho\Vert\sigma^{\otimes2}).
\]
The last inequality is Jensen for the log. In particular \(z\le2I(X;Y)\) using either identical endpoint marginal for \(\sigma\). This uses normalized two-cut data only. In contrast to continuity of the full transfer spectral data, upper control of this one affinity deficit suffices. Weak convergence alone allows the deficit to jump down.

Let \(\nu\) be a reference two-cut law with an even equal split and certified \(z_{\rm ref}\le z_0\). Allow arbitrary independent encodings \(K\) of each actual slice and independent recoveries \(R\) of each reference slice, with the same channel on both sides. Write \(K_2=K^{\otimes2}\) and likewise \(R_2\). By Hellinger contraction under Markov kernels (Cauchy on each posterior fiber), the triangle inequality and the reference equality,
\[
 H(\rho,(R\sigma_{\rm ref})^{\otimes2})\le
 H(\rho,R_2K_2\rho)+H(K_2\rho,\nu)+\sqrt{1-e^{-z_0/2}},
\]
where \(\sigma_{\rm ref}\) is the squared Perron function. Use absolutely continuous recovery or extend the affinity bound by taking the absolutely continuous part. The threshold for the sum is \(\sqrt{1-e^{-0.022/4}}\) for the aspect-two seed. No effective-action ansatz, shape-dependent free-energy constant, or transfer limit is used.

For single-slice posterior recovery, writing \(U,V\) for the encodings and \(X,Y\) for the original endpoints, the first squared error is at most
\[
 \tfrac12[I(X;Y)-I(U;V)].
\]
Indeed the divergence between the joint law and the law with the same \(U,V\) followed by independent posteriors \(X|U,Y|V\) equals this information difference before multiplying by \(1/2\). Marginalize \(U,V\), then use \(2H^2\le D\). The information difference is \(I(X;Y|U)+I(U;Y|V)\), at most \(I(X;B,D|U)+I(Y;B,D|V)\) for intermediate full slices \(B,D\) separating \(X,Y\) in the two arcs by the Wilson Markov property. Pure gauge averaging costs zero as the joint density is independently gauge invariant at both cuts.

An unconditional but microscopic bound is available for \(K=R=e^{t\Delta}\), the product heat semigroup on one complete slice of \(k\) spatial links, with unit quaternion metric. It commutes with independent endpoint gauge transformations by bi-invariance. In the full Wilson measure the squared score averaged per link is minus the expected Laplacian of its log density by Haar integration by parts. It is at most \(18\beta\), since each of six incident normalized traces has Laplacian minus three times itself. Both endpoint scores project by conditional expectation, so \(\int |\nabla\log\rho|^2\rho\le36\beta k\). Positivity, Jensen for the square root and spectral calculus give
\[
 H(\rho,R_2K_2\rho)^2\le 1-\langle\sqrt\rho,e^{2t\Delta_{\rm pair}}\sqrt\rho\rangle\le18t\beta k .
\]
This is uniform at \(t=\epsilon^2/(18\beta k)\), a vanishing noise scale. It gives no bound at fixed physical compression. Neither small hidden loss under an actual fixed-scale encoding nor the reference comparison has been established. The reference must have a sufficiently small certified \(z_0\). No continuum gap follows. If the sum test passes eventually on every required row at \(n=\lceil L/a\rceil\), use B′ on the original fine law with its own registered shear and four-point inputs. No coarse observable is substituted.

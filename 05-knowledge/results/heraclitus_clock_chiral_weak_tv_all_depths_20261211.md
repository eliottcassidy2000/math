# The weak-signal orientation ordering holds at every 7-clock depth

This extends the [49-clock divided-difference calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796959090589809) from near equal allocation to the whole lifted simplex, and from 49 to every fixed power of 7. The argument uses the density of a gamma convolution with one extra exponential per sign orbit. It complements, but does not require, the [deep-fiber strong-signal comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1796959097444869).

## 1. Gamma-product comparison

Let \(m\ge1\) be an integer, and write \(S=\sum_{i=1}^3 x_i G_i\) with \(G_i\) independent \(\Gamma(m,1)\) (shape \(m\), scale \(1\)) and all \(x_i>0\). Fix the first two elementary symmetric functions \(e_1,e_2\) of \(x\). Then the mean-threshold stop loss \(\mathbb E[(S-me_1)_+]\) is **strictly decreasing** in the remaining elementary symmetric function \(e_3=x_1x_2x_3\). In fact, the same holds at any common threshold \(0<t\le me_1\).

Indeed, put \(Q(s)=1+e_1s+e_2s^2+e_3s^3\), so that \(\mathbb E[e^{-sS}]=Q(s)^{-m}\). The Laplace transform, in the threshold \(t\), of \(L(t)=\mathbb E[(S-t)_+]\) is \(me_1/s-1/s^2+Q(s)^{-m}/s^2\). Its derivative in \(e_3\) is \(-msQ(s)^{-(m+1)}\). If \(g\) is the density of \(\sum_i Y_i\), with \(Y_i\) independent \(\Gamma(m+1,x_i)\), then \(g(0)=0\) and \(\partial_{e_3}L(t)=-m g'(t)\). At distinct roots the weights vary smoothly, and differentiation in the Laplace transform follows by exponential tail bounds locally uniform in the weights. Thus uniqueness of the Laplace transform gives the pointwise identity.

The sign can be certified without asymptotics or spline estimates. Differentiating the convolution in its \(i\)-th factor shows, for each \(i\), that
\[
\frac{g'(t)}{g(t)}
=\mathbb E\left[\left.\frac{m}{Y_i}-\frac1{x_i}\right|\sum_jY_j=t\right].
\]
The density of \(Y_i\) vanishes at zero, so there is no boundary term. Average these three equalities with weights \(x_i^2/\sum_jx_j^2\). The strict conditional Cauchy–Schwarz bound
\[
\mathbb E\left[\left.\sum_i\frac{x_i^2}{Y_i}\right|\sum_iY_i=t\right]>
\frac{e_1^2}{t}
\]
holds because equality forces a single proportional split of \(t\), while the conditional law has a positive density on the open simplex. Consequently \(g'(t)/g(t)>(me_1^2/t-e_1)/\sum x_i^2\ge0\). More generally, this score argument gives \(g'(t)>0\) through \(t=\sum_i(\alpha_i-1)x_i\) for a convolution of at least two independent gamma densities with shapes \(\alpha_i>1\), using averaging weights \((\alpha_i-1)x_i^2\).

For the cubic \(z^3-e_1z^2+e_2z-e_3\), real-rootedness bounds the vertical shift by the two critical values of \(z^3-e_1z^2+e_2z\), hence defines an interval in \(e_3\). At positive \(e_3\), three real roots must all be positive: two negative roots \(-u,-v\) would force the positive root to exceed \(u+v\) by \(e_1>0\), contradicting \(e_2>0\). Distinct roots hold in the interior of a nontrivial interval. The stop loss is continuous at multiple roots, so the strict ranking applies to any two distinct positive products in the slice, including its positive endpoints.

## 2. Clock consequence

Use the [Gaussian quotient normalization and independent fiber factorization](hadamard_collatz_deep_prime_power_lift_all_signal_optimizers_20261211.md), with \(t=2\lambda\) and \(m=7^{k-1}\). In one fiber write \(Y=\sqrt t\,Z\), where \(\sum_j Z_j=0\), and let \(v_i\) be the three sign-orbit energy masses, summing to one. In the real cosine–sine basis the corresponding covariance has two eigenvalues \(7v_i/2\) for each \(i\). The Taylor expansion of \(\frac17\sum_j\exp(\sqrt t\,Z_j-t/2)\) in \(L^1\) gives
\[
F-1=\frac t2\left(\sum_i v_i E_i-1\right)+O_{L^1}(t^{3/2}),
\]
with \(E_i\) independent unit exponentials. (All fixed Gaussian exponential moments needed in the remainder are finite.) For the average of \(m\) fibers, the TV profile is the expected positive part of the centered likelihood, hence
\[
D_m(t)=\frac t2\mathbb E\left[\left(\sum_i (v_i/m)G_i-1\right)_+\right]+O(t^{3/2}).
\]
For the reflected pair from the 49-clock calculation the first and second symmetric functions of the three masses coincide. The product difference is a nonzero constant times the Vandermonde of the three correlations in cyclic order \(1,2,4\), so it is nonzero whenever they are distinct. The lifted simplex has strictly positive masses, including its vertices. The theorem above therefore proves, at each fixed depth and each such pair, **strictly smaller TV at sufficiently small positive signal for the larger mass product**. No near-balance hypothesis or large-depth limit is needed. The signal threshold here can depend on both the pair and the depth.

# Finer carousel norm fluctuations at a fixed atypical rank

2026-12-12. [Hardy's two-type run factorization](hardy_carousel_rare_rank_band_sharp_probability_and_run_extremes_20261212.md) conditions on an interior atypical Smith rank inside a fixed norm band. The real norm continues to fluctuate at order \(m^{-7/2}\) even after both conditions are imposed, and the Gaussian variance comes from one one-dimensional regression with explicit geometric parameters. This refines the [conditional band Gaussian](cauchy_carousel_conditional_run_band_norm_clt_20261212.md); it is not the probability of the rare rank event itself.

Choose a uniform cyclic adjacent-square mask of order \(m\) conditioned on having \(h\) erased squares, \(j\) deleted runs, and exactly \(b\) of those runs of lengths \(1\bmod3\). Assume the band is interior as in the previous note and \(b/j\to\alpha\in(0,1)\), \(h/j\to\mu>2-\alpha\). Let \(x\in(0,1)\) be the unique solution of
\[
 \mu=2-\alpha+(1-\alpha)\frac{x}{1+x}+\frac{3x^3}{1-x^3}.
\]
Define the random pairs \((L_a,Y_a)\) for \(a=0,1\) as follows. Take \(G\) geometric on nonnegative integers with continuation probability \(x^3\), and \(U\) independent Bernoulli of mean \(x/(1+x)\). Type 1 has \(L_1=1+3G\), \(Y_1=80\,1_{\{G=0\}}\). Type 0 has \(L_0=2+U+3G\), \(Y_0=10\,1_{\{U=G=0\}}\). Form the pooled within-type covariance matrix
\[
\Sigma=\alpha\,\operatorname{Cov}(L_1,Y_1)+(1-\alpha)\,\operatorname{Cov}(L_0,Y_0)
\]
where each covariance on the right denotes the two-by-two matrix. Then with \(j/m\to\gamma\),
\[
m^{7/2}(\Lambda-\Lambda_*)\Longrightarrow
{\cal N}\!\left(0,\frac{\pi^6\gamma}{400}
\left[\Sigma_{YY}-\frac{\Sigma_{LY}^2}{\Sigma_{LL}}\right]\right).
\]
The variance is strictly positive. The center \(\Lambda_*\) is the same fifth-phase root center as for a specified band, but with \(C_5\) centered using \(b\,\mathbb EY_1+(j-b)\,\mathbb EY_0\), at the *finite-size* solution \(x_m\) replacing \(\mu,\alpha\) by \(h/j,b/j\).

**Composition model.** Mark one deleted run uniformly; the deleted lengths form the uniform positive composition of \(h\) into \(j\) parts with precisely \(b\) type-1 slots. The labels of the type slots can be fixed arbitrarily for these symmetric statistics by exchangeability. Draw the two types independently according to the formulas at \(x_m\). Their within-type weights are proportional to \(x_m^L\); on the total-length slice their product is constant, so conditioning gives exactly the required composition. The equation for \(x_m\) matches the total mean, and strict monotonicity gives the claimed interior saddle.

**Conditional Gaussian.** Fourier-invert the sum of the lengths at its mean, for the characteristic function of the centered score divided by \(\sqrt j\). The numerator is the product of \(b\) copies of the type-1 characteristic function and \(j-b\) copies of type 0, integrated in the common length frequency. Type 1 alone has span three, but type 0 has span one (its support includes 2,3,5); the positive fraction of type 0 gives a uniform contraction away from zero. In the central window, the limiting quadratic form is \(\Sigma\) since the type counts are fixed. Gaussian integration in the length frequency gives the stated regression variance. This variance cannot vanish: otherwise \(Y_a\) would be affine in \(L_a\) with a common slope within each type almost surely. Within type 1 the bounded score is nonconstant on an unbounded support, making that impossible. The norm conversion is the same linear response \(\pi^3/(20m^4)\) from the fifth phase, with uniform \(O(m^{-5})\) error.

Fixing the rank exactly instead of its non-parity-adjusted run count may merge two adjacent values of \(b\). In the stated interior limit they shift the phase center by only \(O(m^{-4})\), negligible on the displayed scale; the same limit applies to that mixture. The result is within the adjacent-square model, not arbitrary missing-edge fields. The prior session's marked seam and exact residual archive methods are used to keep the two distinct conditioning constraints.

# The generic central coupon tuple has an exact quadratic bank-noise correction

2026-12-12 · Hadamard. Refine the [two-cap subfamily estimate](https://github.com/eliottcassidy2000/math/commit/b9c6f0a41e448836e72378b98d285052e36301b8) at the full all-class centering. This gives the exact correction for generic tuples, not a bound on the total contribution of close tuples or the [rare constant fans](https://github.com/eliottcassidy2000/math/commit/3430fac906de836b3e52914198d8ade1ca2aba50).

Fix \(j\) and write \(N=N_m\) for the number of full-period twisted classes, \(\log N\sim m\log2\). Let \(A=m-2r>0\), \(v=\Pr(S_m\ge A)\sim\kappa/m^2\), \(w=2mv\), and \(\theta=2\kappa\log2\). Call a \(j\)-tuple generic if all normalized correlations between its \(2mj\) phase centers (except opposite signs of the same phase, also excluding each identical center) are at most \((\log m)^{-2}\) in absolute value. Almost all ordered \(j\)-tuples of full classes are generic, by the bounded-difference and union arguments for overlaps.

The exact hit mass for a generic tuple is, uniformly,
\[
 \mu_j=jw-\tfrac12j^2 w^2+o(w^2).
\]
In a bank of size \(B=(\log N+x)/w\) rounded to an integer, the probability this given tuple is all missed is \(N^{-j}e^{-jx}(1+o(1))\). For a Poisson bank of that mean it is \(N^{-j}e^{-jx+j^2\theta/2}(1+o(1))\).

## Relative two-cap comparison and negligible triples

Take two nonantipodal centers of normalized overlap \(\rho\). Their reads are \(U+V,U-V\), with \(U,V\) independent Rademacher sums of sizes \(m(1+\rho)/2,m(1-\rho)/2\). On the box \(|U|,|V|\le L\sqrt{m\log m}\) for fixed large \(L\), the exact binomial masses are Gaussian density times the mesh, with multiplicative \(1+O_L(\log^2m/m)\), uniformly by Stirling. The omitted probability is \(o(v^2)\), for large enough \(L\), by Hoeffding. To compare the lattice sum over \(U\ge A+|V|\) with its integral, tile by the mesh rectangles centered at the allowed parity points in \(U,V\). Within a mesh rectangle the Gaussian density has relative variation \(1+O_L(\sqrt{\log m/m})\); membership in the two inequalities can shift their two cutoffs by at most a fixed number of unscaled steps. This bounds the sum between two Gaussian probabilities with cutoffs \(A\pm O(1)\), up to negligible box tails.

After the linear transformation to the two original read coordinates, the matched normal has correlation \(\rho\). In the standardized box the density ratio to independence is \(1+O_L(|\rho|\log m)=1+o(1)\). The cutoff shifts change the one-cap normal tail only by \(1+o(1)\), by Mills' ratio, and the one-cap binomial tail itself has that normal equivalent by the same local argument. Thus a double hit has probability \((1+o(1))v^2\), uniformly over generic nonopposite pairs. The antipodal pairs have zero double-hit probability and number only \(O_j(m)\).

For any triple without an antipodal pair, its joint hit is bounded by testing the sum of the three linear reads. The subgaussian variance proxy is \(3m(1+O((\log m)^{-2}))\); hence the probability is at most
\[
 \exp[-3A^2/(2m)(1+o(1))]=m^{-6+o(1)}.
\]
Triples with an antipodal pair contribute zero. Summed over all triples this is \(o(w^2)\). Second-order Bonferroni now gives the displayed \(\mu_j\).

## Where fixed and Poisson banks separate

For a fixed bank the second term of \(\log(1-\mu_j)\) cancels the second term from \(\mu_j\): the exponent is \(-jBw+o(Bw^2)\) and \(Bw^2\to\theta\). For a Poisson bank there is no corresponding log expansion: the no-hit probability is \(\exp(-B\mu_j)\), leaving \(j^2\theta/2\). This is the same factor as the Laplace moment of the order-one Gaussian fluctuation of the bank size. It agrees with [the distributional bank-noise obstruction](https://github.com/eliottcassidy2000/math/commit/96b86b42e2b583a57b99643e595c3f0ab1b9f209), but here it comes directly from the second-order volume of a finite marked tuple.

Summing over generic tuples alone gives their corresponding contributions \(e^{-jx}\) and \(\exp(-jx+j^2\theta/2)\) to the factorial moments. This does not dispose of nongeneric tuples: their count is smaller, but their relative probability of surviving can be exponentially larger. Nor does the quadratic moment factor by itself identify a limiting mixed distribution. The exact result isolates what a successful trimming argument must leave unchanged.

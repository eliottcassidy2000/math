# Erdős 367/935: large powerful-window products split on a uniform simplex

Let (B_j=B_2(n+j)) retain every full prime power of exponent at least two, and let (W=\prod_{j=0}^{k-1}B_j), with fixed (k\ge2). In natural density, condition on (W\ge T). As (T\to\infty), the vector ((\log B_j/\log T)_{j=0}^{k-1}) and the overshoot (W/T) converge jointly to:

* a **uniform point of the simplex** (x_j\ge0, \sum x_j=1);
* an independent overshoot (Z\ge1) with (\Pr(Z\ge y)=y^{-1/2}).

Thus for fixed (a_j\ge0), the limiting conditional probability that *every* site has (B_j\ge T^{a_j}) is ((1-\sum a_j)_+^{k-1}). E.g. for triples the chance all three contribute at least (T^{1/6}) tends to (1/4). The three logarithms are not conditionally independent; they share a unit total. This sharpens [Riemann's product-tail density](https://github.com/eliottcassidy2000/math/blob/c084f957609fcdbd94b2e890af51d12e2e04eff3/research/riemann-erdos367-935-natural-density-powerful-window-tail.md) and does not give a pointwise upper bound or a finite-box tail with growing (T).

## Keep the square carriers separate

Use the independent Haar prime model justified by the same CRT truncation as in the scalar tail. For (p>k), at most one site contributes a positive exponent, and at each site exponent (a\ge2) has mass ((1-1/p)p^{-a}). In the multivariate generating law multiply the local factor (F_p(z_1,\ldots,z_k)) by (\prod_j(1-p^{-2+2z_j})). For any fixed (1/2<z_0<2/3), the resulting factor differs from 1 in weighted absolute coefficient sum by

    O_k(p^-2 + p^(-3+2z₀) + p^(-3+3z₀) + p^(-4+4z₀)).
Indeed each site's (p^2) term cancels to first order, all higher single-site terms cost (p^{-3+3z_0}), and mixed products start at weighted order (p^{-4+4z_0}). At small primes one offset can have large valuation, but all others are then bounded; their local weighted sums also converge. Thus the joint law is the coordinatewise multiplicative convolution of a signed coefficient array (h(\mathbf r)), with (\sum_{\mathbf r}|h(\mathbf r)|(\prod_j r_j)^{z_0}<\infty), and independent square carriers of mass (m_j^{-2}) at (m_j^2). The carriers themselves need not be normalized.

## Joint scaling for the carriers

Write (U=\sqrt T), and first keep only the first (k-1) log coordinates. For any continuous bounded test (f) on those scaled coordinates, sum over (q=m_1\cdots m_{k-1}\le U); the tail of (m_k) is (q/U+O((q/U)^2)). Multiplying by (q^{-2}) gives the main expression

    (1/U) Σ_{q≤U} f(log m₁/log U,…,log m_(k−1)/log U)/q.
The total error is (O_k(U^{-1}(1+\log U)^{k-2})\|f\|_\infty) by the usual divisor-sum bound on the number of tuples with product at most (U). The tuples with (q>U) cost the same order by partial summation. After division by ((\log U)^{k-1}/U), the main expression tends to the integral of (f) over (x_i\ge0,\ \sum_{i<k}x_i\le1): the measures ((\log U)^{-1}\sum_{m\le U}m^{-1}\delta_{\log m/\log U}) converge to Lebesgue measure on ([0,1]), and the simplex boundary has product measure zero.

Replacing (U) in the threshold by (U\sqrt y), for any fixed (y\ge1), multiplies the limit by (y^{-1/2}) and has no effect on the scaled logs. Thus the joint overshoot survival and log law factor. In particular (W/T) is tight under the normalized carrier tail and the sum of the scaled logs tends to 1, which recovers the last coordinate.

For a fixed convolution term (\mathbf r), replace (U\) by (U/(\prod r_j)^{1/2}). The additive shifts (\log r_j/\log T) tend to zero and that term's limiting weight gains the factor ((\prod r_j)^{1/2}). The same uniform product-tail bound as in the scalar proof, after normalization and multiplication by (\|f\|_\infty), is (O_k((\prod r_j)^{1/2})); it includes thresholds below 1. Dominated convergence transfers the full calculation to (W). The limiting positive coefficient is exactly the scalar tail constant, which cancels when conditioning. The finite natural density for any fixed threshold and log/overshoot event comes from the same truncation of the joint law.

The exact split is structurally different from the recent [three independent uniforms for a Rule 90 clipped core](https://github.com/eliottcassidy2000/math/blob/93e41f7fbb564ffb5d2fdfe59203ced32e38b013/research/hardy-rule90-clipped-core-birth-joint-uniform-limit.md). There the three marks are asymptotically independent; here the log allocations alone are correlated, and only the overshoot separates. This is the archive's [joint observer versus marginal law](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md) distinction in two exact limit problems.

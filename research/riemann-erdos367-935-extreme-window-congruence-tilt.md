# Fixed congruences in the powerful-window tail

The [fixed-window tail](https://github.com/eliottcassidy2000/math/blob/c084f957609fcdbd94b2e890af51d12e2e04eff3/research/riemann-erdos367-935-natural-density-powerful-window-tail.md) also gives the limiting conditional distribution modulo any fixed q. In natural density, conditional on W(n)>=T and as T tends to infinity, the local coordinates for p|q are independent with tilted laws

    dν_p(x) = p^(E_p(x)/2) dμ_p(x) / E[p^(E_p/2)],

where μ_p is Haar measure and E_p is the local exponent. The limit holds separately for the product of individual powerful parts and the powerful part of the whole product.

Remove the finitely many p|q from the tail model. The untouched primes give the same T^-1/2 (log T)^(k-1) law with an adjusted constant: in the convolution proof the removed primes each contribute (1-p^{-2+2z})^k to the residual product. Write R for the contribution of the removed primes. The full event has remaining threshold T/R. After normalization the stripped tail converges pointwise to its constant times sqrt(R) and is bounded by a constant times sqrt(R), including when R>T. The half moments are finite. Dominated convergence with and without a congruence indicator proves the tilted product formula. No growing-modulus or finite-box uniformity is asserted.

## Three consecutive integers

Write H=2+sqrt(2), the geometric-series expectation of 2^(v/2) conditional on v=v_2(x)>=2. If the start is even, exactly one even endpoint has valuation 1, while the other has the conditional law v|v>=2. The whole-window powerful part is twice the product of individual parts. If the start is odd, only the middle term is even; the local half moment is (1+H)/2 in both definitions. Every odd prime divides at most one of the three integers and cannot distinguish the definitions.

Thus the ratio of whole-window to individual tail constants is exactly

    [(1+2 sqrt(2))H+1]/[3H+1] = [7+5 sqrt(2)]/[7+3 sqrt(2)].

Among exceedances the limiting fraction of even starts is 2H/(3H+1) for the individual product, and 2 sqrt(2) H/[(1+2 sqrt(2))H+1] for the whole-window version. It is a one-prime separation, not a pointwise bound.

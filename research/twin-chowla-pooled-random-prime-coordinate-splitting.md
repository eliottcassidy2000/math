# Prime-bearing starts split off from pooled random Chowla banks

For independent fair prime signs f extended completely multiplicatively, put Y_n=f(n(n+2)) at odd starts X<n≤2X. The [fourth-moment census](https://github.com/eliottcassidy2000/math/blob/fe70acf2ef909d718a05a5efbab38b58a569e561/research/twin-chowla-random-squareclass-first-fourth-moment-dependence.md) and [four-cycle construction](https://github.com/eliottcassidy2000/math/blob/951c623ee58555373ae036a173a74b8d24c8ac64/research/chowla-octave-four-point-square-trades-every-root.md) distinguish exact second moments from fourth-order dependencies. The pooled bank has an exact decomposition even though the full fourth moment need not be Gaussian.

## Every nontrivial pooled modulus in range has private prime coordinates

Fix odd 3≤q≤X, and keep any subset of the pooled roots q|n(n+2), with any deterministic weights. Let P be the retained starts with a prime among n,n+2, and C the rest. Conditional on *all* prime signs at primes ≤X, the Y_n for n in P are mutually independent fair signs; the Y_n for n in C are already determined. In particular every square-product dependence in this bank is supported wholly on C.

Indeed a composite odd member ≤2X+2 cannot have a factor p>X: its other factor would be odd and at least 3, giving 3p>2X+2 for X>2. So a large prime can only occur as the actual member p, and can occur only at the two starts p−2,p. Both starts cannot pass q: the gcd of (p−2)p and p(p+2) is p because gcd(p−2,p+2)=1. Since q≤X<p, no such q divides both products. Nor can a kept pair itself consist of two large primes, since q would divide their product. Thus every retained prime-bearing start has its own unique large prime and is a known sign times that independent sign. This works across roots, not merely with a fixed root label. A weighted read Z=Σ w_n Y_n therefore has conditional Laplace transform
```
E[exp(t Z) | signs ≤X] = exp(t Σ_(n∈C) w_nY_n) Π_(n∈P) cosh(t w_n).
```
Equivalently the prime-bearing block is independent of the entire composite-only sign tape. All four-start square trades contributing to the fourth-moment correction must use composite-only starts. The named q=3 witness (187,253,343,361) indeed does so; the unrestricted first witness contains the shared prime 83 and cannot persist in such a bank.

## The exceptional modulus q=1 keeps a path register

At q=1 a large prime may occur at both starts, and this is exactly how the private-coordinate statement can fail. Condition on all small primes as above. Make a graph with one vertex for each large prime and one additional vertex ∗ with fixed sign 1. Each retained start with a large prime gives an edge between its two large primes, or from its only large prime to ∗; keep parallel edges. The sign on each edge is the product of its endpoint signs times the already known small-prime mark. Thus the conditional rank is the ordinary binary incidence rank; exact dependencies are the cycles (a parallel pair counts as a cycle). This is the same linear-algebra mechanism as the archive's [named cycle kernel](https://github.com/eliottcassidy2000/abstract-structures/blob/47ba3fd432257bae29218af65c215d858dd03eb1/concepts/exact-vs-noisy-traces/named-cycle-kernel-versus-erasure-of-one-read.md), not a claim that the marks are unconditionally trivial.

For X>5 there are no three large consecutive odd primes at spacing two. Removing ∗, an interior component is therefore a singleton prime or a twin pair, with boundary deletions allowed. At an isolated interior prime p with p±2 composite the edge pair's conditional product is f((p−2)(p+2)); at the interior twin pair p,p+2, the triangular cycle's conditional product is f((p−2)(p+4)). Either product can be a nonconstant low-prime character. Thus conditional short-cycle relations need not be unconditional dependencies. This explains why repeated endpoints in the unrestricted random octave and dependencies in a genuine nontrivial root bank are different obstructions.

No conclusion is drawn about deterministic Liouville cancellation, even on the prime-bearing block. The decomposition identifies exactly where higher-order random-model corrections can live.

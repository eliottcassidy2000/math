# Which rough-prime random tests can see the high Chowla moduli?

The [cycle/girth analysis](https://github.com/eliottcassidy2000/math/blob/203f5c412b8c4bd86d82e1b60aa4ea57d569ab3c/research/twin-rough-double-live-exact-cycles-and-girth.md) studies rows with a live prime on both shores, while the [curved root frontier](https://github.com/eliottcassidy2000/math/blob/1bbfd42e22bc804a1658957e83015b091bda8d01/research/gauss-hardy-littlewood-chowla-curved-named-root-frontier.md) retains moduli near X^(37/38) with both named factors large. The two results have different ranges. The following is an exact visibility check, including after pooling the root labels.

Write N=2X+2, take an odd modulus q, and for an eligible odd start n in (X,2X] mark q₀=gcd(q,n), q₂=gcd(q,n+2), q₀q₂=q. A **live** prime is p>Y that does not divide q. If p divides the corresponding member, it divides its quotient by the named factor. Therefore:
```
left live  ⇒ q₀ < N/Y,
right live ⇒ q₂ < N/Y,
double live ⇒ q < (N/Y)².
```
Moreover if both names are capped by R, even *one* live prime implies q<RN/Y. Equivalently, every eligible row of a modulus q≥RN/Y is decided by the frozen prime signs. These implications have no randomness, sieve, or primality-distribution input. The absence of a live prime is not an estimate on the signed sum of the remaining rows.

At q=X^(θ+o(1)) with θ near 37/38, Y=X^α and R=X^(1/2+κ), double-live rows are absent once α>1−θ/2. All live rows are absent once α>3/2+κ−θ. At the frontier θ=37/38 these thresholds are 39/76 and 10/19+κ, respectively. The double-live three-wise conclusion for α>2/3 is therefore vacuous on the high-modulus bank, regardless of root pooling. Lowering Y to just above √N can produce a genuine live-sector test; it does not remove the complementary frozen sector.

This is a useful contrast with the [full-octave private-prime decomposition](twin-chowla-pooled-random-prime-coordinate-splitting.md): freezing all primes ≤X gives independent prime-bearing rows, but at nontrivial growing balanced moduli there are usually none, for the same factor ceiling. Any use of a rough-prime concentration estimate to attack the high frontier needs to report how much of the weighted reader its live rows actually cover.

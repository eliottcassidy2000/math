# Rectangular Selberg error in the threshold-12 tail

This checks the anisotropic error in the [three- and four-dimensional tail sieve](https://github.com/eliottcassidy2000/math/blob/9f3428353be666dd0d62d6c115123f2bc62fe9e8/research/erdos935-fourth-anchor-tail-sieve-three-and-four-dimensions.md). The estimate is uniform in the aspect ratio of the rectangle. In fact the number of forbidden classes gives a stronger error term than the bound from all possible residue classes.

Let the side lengths be B,U≥2 and put M=min(B,U). For every good prime p, let t(p) be the number of disjoint nonzero h-targets; here t(p)≤8. With h=C b^v u^12 and gcd(v,12)=1, each h-target has p−1 unit preimages modulo p and the polynomial class has exact-valuation-one count (p−1)(p²−p) modulo p². Thus there are ρ(p)≤8p³ forbidden classes of pairs modulo p². For a squarefree d, CRT gives ρ(d)≤8^ω(d)d³. A rectangle in a single class mod d² differs from BU/d⁴ in absolute value by O((B+U)/d²+1), including translated intervals and lengths smaller than d². Consequently
```
# {pairs in the simultaneous forbidden classes at d}
= BU g(d) + O(8^ω(d) ((B+U)d+d³)),
g(d)=ρ(d)/d⁴.
```
This does not require the two variables to range over comparable intervals.

For completeness, the standard optimizing Selberg weights on squarefree d≤R with good primes up to z have |λ_d|≤1. To see the bound, define h(p)=g(p)/(1−g(p)), G(R)=Σ_(k≤R)h(k) on that squarefree support, and G_d(R/d) as the corresponding sum with (k,d)=1. The optimized coefficient has absolute value
```
G_d(R/d) prod_(p|d)(1+h(p)) / G(R).
```
The numerator is a subsum of G(R): multiply each k counted by each divisor of d. It is at most G(R). Primes with g(p)=0 may be omitted. Then summing the rectangle errors for lcm(d,e) over pairs of weights and using 8^ω(n)≪_ε n^ε gives total error
```
O_ε((B+U) R^(4+ε) + R^(8+ε)).
```
The coarser error O((B+U)R^6+R^10) in the linked analysis is valid by using all d⁴ classes instead.

One can take R=M^(1/5) in the sharpened bound (any fixed sufficiently small ε), with z=R^(1/20). After division by BU the error is O(M^(−c)) for an absolute c>0, independently of B/U. In the main term, the Euler product restricted at R loses only a bounded factor: under its normalized weights, a prime is included with probability g(p), so the mean of log d is at most (δ+o(1))log z, where δ is the sieve dimension 3 or 4 from the specified root targets. Markov bounds the discarded mass by <1/2 for large M. Thus the log saving is uniformly (log M)^−δ. The bound gives no large logarithm if one side stays bounded.

In the part of the arithmetic tail that is actually sifted, B≥Z is a fixed positive power of Y up to logarithms and B≤Y^(3/(4v)) implies U≫Y^(1/48). Therefore log M is comparable to log Y even in the most unbalanced sifted rectangles. Beyond that cut the unsifted tail in the original proof is already power-smaller. This audit validates the rectangular error used for the stated logarithmic gains; it does not improve their exponents or settle integer existence.

Archive connections: [cofactor-weighted cutoffs](https://github.com/eliottcassidy2000/abstract-structures/blob/e1ce425676ecda0119f02d7fc76ddacb690fe69a/abstract-concepts/erdos-935-cofactor-weighted-pell-cutoff.md) keep the shortest side visible; the [earlier coefficient-pair Selberg sieve](https://github.com/eliottcassidy2000/abstract-structures/blob/891c48c4cce003a76f669685ea6d07487528f158/abstract-concepts/erdos-935-pell-core-pair-logarithmic-sieve.md) supplies the CRT remainder architecture; [exact versus noisy traces](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/exact-vs-noisy-traces) separates exact valuation one from simply testing zero modulo p.

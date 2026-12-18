# A growing prescribed set can be the entire survivor pattern in a long quadratic wheel window

Extends [Euler's two protected boundaries](https://github.com/eliottcassidy2000/abstract-structures/blob/ba70750217afa34713720405f2de9b9510c2ebd7/abstract-concepts/gilbreath-wheel-reserved-primes-protect-boundaries.md) and [Shannon's linear empty window](https://github.com/eliottcassidy2000/abstract-structures/blob/95bd769cf487da89c8f8596f085e010183efccb6/abstract-concepts/gilbreath-wheel-empty-windows-linear-in-cutoff.md). Fix a quadratic F with integral coefficients, a finite distinct offset palette, all F+e irreducible over Q, and the usual finite exclusions. A named read is (position i, offset e). For constants C,c>0 depending only on the palette, let 1<=k<=c log z/log log z and let H be any integer in [z^0.9, z exp(−C(k+1))]. Given **any** k distinct prescribed reads in [0,H] that are simultaneously locally admissible at every tested prime p<=2k, there is a translate T whose wheel through z keeps exactly those named reads and rejects every other position/offset pair in [0,H]. In particular one can simultaneously protect both endpoints and an unbounded number of specified interior reads in windows of size z^(1−o(1)). This is a finite-wheel result, not a pattern of actual prime gaps.

## Condition on all the protected reads

Use a uniform CRT translate modulo tested primes up to z/2, conditioned on every protected read surviving. This conditional measure is nonempty because for p>2k at most 2k residues are forbidden. For every unwanted demand (i,e), multiply the resultants of F(T+i)+e with all k protected polynomials. Call this product R_e(i). It is nonzero at an unwanted read: irreducible quadratics of the same leading coefficient with different shifts have different linear coefficients, and quadratics at equal position with different offsets have different constants. For fixed e it is a polynomial in i of degree 4k, leading coefficient a^(4k) for a the leading coefficient of F (each protected root contributes its degree-two top term in i). Its absolute value on the range is at most (C_0(1+H)^4)^k for a palette constant C_0. Fixed leading-coefficient primes are treated as part of the small-prime factor.

For a prime p>max(2k,5) where the resultant does not vanish, the unwanted polynomial has no forbidden root in common with any protected one. Conditioning can only reduce the chance it survives there: all its original roots remain, spread over fewer allowed residues. At a prime dividing the resultant, the ratio of conditional to original survival probabilities is at most (1−2/p)^−1<=1+C_1/p. At small primes up to max(2k,5) use the worst such relative bound (palette-dependent constants handle primes with fewer distinct residues); their product is O((log(2+k))²) by the prime harmonic sum. An unwanted offset with zero individual survival probability is already rejected by the small wheel and can be left out. The standard individual survivor product up to z/2 is O(1/log z) for each other irreducible offset. Therefore its conditional probability at (i,e) is bounded by
```
C (log(2+k))² /(log z) · prod_(p|R_e(i), p off the finite exceptional set)(1+C_1/p).
```

## Average the joint resultant factors with k growing

Expand the product over squarefree D. At nonexceptional primes the resultant polynomial has at most 4k roots (a bound that need not be tight for small primes). For squarefree D the CRT root count is at most (4k)^omega(D). Summing over the unwanted i in the interval gives
```
(H+1) sum_D (C_2 k)^omega(D)/D²
 + sum_(D<=X, squarefree) (C_2 k)^omega(D)/D,
 X=(C_0(1+H)^4)^k.
```
The first sum is at most exp(C_3 k) by the convergent sum of p^(−2). For the second, choose the integer r=ceil(C_2 k), dominate r^omega(D) by tau_r(D), and bound the sum by (1+log X)^r via ordered products. Its logarithm is O(k log log z) uniformly in the stated range. Taking c sufficiently small makes it at most z^0.8, much smaller than H. Consequently the expected number of unresolved unwanted reads is at most H exp(C_4(k+1))/log z. Taking C>C_4 and increasing the constant slack in the allowed width makes this less than the available top-half reserve per offset. This argument counts reads, not merely surviving positions; a chosen protected position can still have all its unprotected offsets eliminated.

## Assign reserve primes and retain exactly the roster

For each unresolved unwanted read, choose a fresh splitting prime in (z/2,z] off its product resultant. Such an offset has (1/4+o(1))z/log z primes with roots in that interval from the prime theorem for its fixed quadratic character. At most O(k) of these divide its nonzero product resultant, by the upper bound on |R_e(i)| and the fact that every reserved prime exceeds z/2. Greedy assignment therefore succeeds. Require T to be one of the roots modulo its assigned prime; all protected reads survive because this prime is off the resultant. At unused reserve primes choose any residue for the protected reads (there are fewer than p bad ones). CRT finishes.

For an explicit arbitrary-size *existence* roster, choose a fixed offset with positive individual survival product. Place all k protected positions at multiples of the product of tested primes <=2k, which is exp(O(k)), and include both ends by choosing H a suitable multiple near the width cap. The marks then coincide as conditions at every small prime. For k of order sqrt(log z), for example, there is ample space to position all k and the length is z exp(−O(sqrt(log z))). The theorem also applies to a preassigned locally admissible roster; the spacing construction is not required for the proof.

## Archive transfers

* [Cyclotomic tune counterexample and resultant replacement](https://github.com/eliottcassidy2000/math/commit/66e3681413ab5b1622ff29755090189b020d74e9): track the exact collision of read roots by a polynomial invariant, rather than a uniform residue heuristic.
* [Three protected Gilbreath marks](https://github.com/eliottcassidy2000/math/commit/c0819b43b773b854505d7e41168044e54293e2f6): a named mark is retained through every edit. Here it must survive also at the newly assigned primes.
* [Quadratic repair and the Hall obstruction](https://github.com/eliottcassidy2000/math/blob/1be8cd66101e02d15aaf00788fe532a21a20dde2/research/gilbreath-quadratic-block-repair-optimal-switch-rate.md): reserve resources by named demands rather than their average offsets; the greedy bank is justified by uniform lower menus after collisions are removed.

This result shows that finite congruence survival alone allows a large family of prescribed sparse patterns. It does not show that the survivors are prime, consecutive, or a Gilbreath wall configuration.

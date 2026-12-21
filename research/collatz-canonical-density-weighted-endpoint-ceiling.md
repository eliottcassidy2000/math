# A weighted endpoint ceiling for canonical Collatz inverse-fiber density

This complements [Gauss's ballot-carry lower bound](https://github.com/eliottcassidy2000/math/blob/d22819f53f95aab4d3036714f3a0fe8fa3cf489d/research/gauss-principia-collatz-canonical-density-lower-ballot-carry.md) and the [finite-depth density formula](https://github.com/eliottcassidy2000/math/blob/ade8323a60b44f45fe78ef0b7009ff0a0c658abd/research/hadamard-collatz-fixed-depth-canonical-fiber-density.md). Let δ_r be the density among all positive integers of the least positive odd representative in each nonempty accelerated depth-r fiber, either allowing starts divisible by 3 or forbidding them.

Let β=log₂3 and g(c)=c log₂c−(c−1)log₂(c−1). There is a unique c* in (1,2) satisfying g(c*)=β. Define κ=1/(2 log₂(c*/(c*−1))). Then

    δ_r = O(r^(−κ) (3/2^c*)^r),
    c* = 1.64179412077…,
    κ = 0.3689789787…,
    3/2^c* = 0.9613731257….

Thus the unrestricted exponential rate is bracketed: liminf δ_r^(1/r)≥0.9465045768… from the ballot lower bound, and limsup δ_r^(1/r)≤0.9613731257…. This does not assert the existence of a limiting rate, nor that all stationary minima disappear.

## Proof

At large endpoints the total halving budget determines the least representative before any intercept tie-break, as in Gauss's uniform carry bound. Fix an integer threshold A for that budget. The canonical starts whose winning budget is at most A are a subset of the disjoint valuation cylinders for words with those budgets. A word of budget m has an odd cylinder of density 2^(−m−1), and there are binom(m−1,r−1) such words. No endpoint collision increases the count.

If the winning budget is greater than A, each available endpoint residue modulo 3^r contributes at most 2^(−A−2): for budget m, the odd endpoints in its class advance by 2·3^r and the starts by 2^(m+1). For the 3-free version use endpoint residues mod 3^(r+1), with spacing 3·2^(m+1), so the same total upper bound applies. Excluding any finite cutoff at fixed r has no effect on density. Consequently

    δ_r ≤ (1/2) Σ_(m=r)^A binom(m−1,r−1) 2^(−m) + 3^r 2^(−A−2).

The ratio of consecutive summands when stepping down from m to m−1 is 2(m−r)/(m−1), uniformly bounded below one for m≤A and A/r in a fixed neighborhood of c*<2. So the sum costs only a constant times its last term. Uniform Stirling in that neighborhood gives

    binom(A−1,r−1) = O(r^(−1/2) 2^(r g(A/r))).

Take A=floor(c* r+κ log₂ r). Taylor expansion gives r g(A/r)=βr+g'(c*)κ log₂r+O(1)=βr+(1/2)log₂r+O(1). Hence the word count at the cutoff is O(3^r), and both terms have the claimed order. It is the endpoint capacity 3^r and the square-root prefactor in the composition count that determine the logarithmic shift. The same entropy crossing had appeared in the [optimized height bound](https://github.com/eliottcassidy2000/math/blob/6c835029e07a0191c5cb21007db591705c90c1c1/research/collatz-inverse-fiber-height-entropy-balance.md), but here it controls decay in the fiber radius itself.

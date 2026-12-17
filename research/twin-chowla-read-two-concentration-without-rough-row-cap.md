# Read-two concentration below the rough-cycle thresholds

**Random signs only.** The [visibility ceiling](https://github.com/eliottcassidy2000/math/blob/980dee235d2a37bef04217bba73abc478ed28687/research/twin-chowla-live-prime-visibility-ceiling-short-shores.md) correctly says that large-prime cycle tests miss the upper end of the balanced Chowla frontier at high roughness thresholds. But concentration need not bound the number of live primes *per row*. One can instead bound how many rows *read a given prime*, use the [read-k/Finner inequality](https://arxiv.org/abs/1205.1478), and lower the threshold to about X/q at a named root. This can include rows carrying many live prime factors. It does not prove that the live part carries most of the deterministic reader.

## The dual incidence bound

On an odd named root mod odd q, the odd starts in (X,2X] are in one progression of step 2q. Take independent Rademacher signs ξ_p on the primes. Freeze all prime coordinates p≤Y and all primes dividing q, where Y≥max(2,X/(2q)). A live sign in the row λ_ξ(n)λ_ξ(n+2) means an unfrozen prime of **odd** valuation in n(n+2). Exclude rows with no such live sign; they are deterministic after conditioning. Each retained sign is unbiased, however many factors it involves.

For p>Y with p∤q, the positions at which p divides n repeat with spacing 2qp>X. The same holds with n+2. So the named root uses p in at most two rows in total, with no restriction on how many primes occur in either row. A valuation gate or fixed weight can only reduce those read counts. With an arbitrary deterministic subset of ρ eligible roots, the pooled bank is read-(2ρ), and ρ≤2^ω(q). A repeated prime to an even power does not count as a read. This differs from the [cycle-and-cap law](https://github.com/eliottcassidy2000/abstract-structures/blob/415334edf5f0636211fd221fcfe5e68f03d6c6d3/research/twin-chowla-one-live-prime-capped-path-law.md), whose sharper structural information requires at most two live coordinates *per row*.

## Weighted bound

If Z_i are the live row signs and each independent coordinate is read at most k times, generalized Hölder on the product probability space gives
```
E exp(t Σ_i w_i Z_i) ≤ ∏_i [E exp(k t w_i Z_i)]^(1/k)
                     ≤ exp((k t²/2) Σ_i w_i²).
```
The first inequality follows by integrating the independent coordinates one at a time with Hölder exponent k for functions that read that coordinate and a constant filler for unused slots. The second uses the unbiased sign law. Therefore the tail for |Σw_i Z_i|≥a is at most 2 exp(−a²/(2k Σw_i²)). The same argument applies after **any fixed assignment of the frozen signs**; this is not a simultaneous maximization over assignments picked after the live draw. At a named root take k=2, including rows with more than two live primes. In the pooled case take k=2ρ. The read-two variance proxy need not be one: two rows can read the same single unfrozen sign.

With |w_i|≤1, the number of rows is O(ρ X/q) when q≤X. The bound gives conditional expected absolute live pool O(ρ sqrt(X/q)). Uniformly in any deterministic choice of root weights and frozen assignments fixed in advance for each modulus, summing q≤Q≤X gives O(sqrt(XQ) log(2Q)): use ρ≤τ(q) and the harmonic square-root divisor bound. Thus any fixed level Q≤X^θ with θ<1 gives a power saving in the live benchmark. This is an expectation bound over the unfrozen signs for the live rows only; it says nothing about the complementary frozen rows or the arithmetic signs.

At q comparable on a log scale to X^(37/38), the named-root threshold is X^(1/38+o(1)), rather than a cutoff above the square root of X. The exact same statement holds in the curved or short-factor root banks: root weights and CRT ownership are fixed before reading signs. The conditional result survives deep inside the modulus frontier, but comparison with actual Liouville still needs a new cancellation mechanism.

# Linear gap guard for the separated sparse-even pure Pareto frontier

2026-12-25. Strengthens the [general fixed-even-stratum proof](https://github.com/eliottcassidy2000/each-problem/commit/a4414cbc0562c66cbf41735600a0f039dc0cbc0b), which already improves fixed-context lower bounds to exp(c log²h). Two changes are decisive: the correct cleared-denominator height is 3^w, not 6^w, and a cluster with several separated target terms must consume rival terms in each of the intervening gaps. Its *first* valuation forces an additional rival; a wide cluster need not be forced to contain only one target. This yields a quadratic total spacing guard and exp(Ω(√h log h)) true frontier growth.

## Theorem
Use the peer's notation: h=k+e is a parity prefix with k odd and e even steps, e≥1, and c_1<...<c_e are the odd suffix counts of the even letters in reverse temporal order. Define

    C_e=ceil(log_3(2e·2^e)),   L_e=2e+1.

If c_(i+1)−c_i>C_e for every i and k−c_e≥L_e, the word has no strictly smaller pure compatible inverse slope with no more odds, and no distinct equal-slope rival. In particular, with

    Q_e=L_e+(e−1)(C_e+1),

the exact sufficient-condition census is

    N_e(h) ≥ binom(h−Q_e,e),  h≥Q_e+e.

For fixed e this is binom(h,e)−O_e(h^(e−1)), and uniformly the full frontier N(h) satisfies

    liminf_(h→∞) log N(h)/(√h log h) ≥ 1/(2√(log_3 2)) ≈0.6295.

This is a frontier of formal pure residue comparisons. It neither establishes a lower density of counterexamples nor defeats changing-prefix or mixed-extra-odd splices.

## 1. Refine the cluster grouping
In shifted coordinates the target is R_W=Σ 3^(c_i)/2^(c_i+i) mod3^k. A strict pure rival has j=k−d≤k odds and f<e evens, with e−f>d(log_2 3−1), so d<2e. An equal-slope rival requires j=k, f=e. In both cases the compatibility congruence is R_W−R_V≡0 mod3^j, with at most 2e signed terms and j>k−2e.

For a consecutive cluster of exponents from A through A+w, factor out 3^A and clear denominator 2^(A+w+e). The absolute integer numerator of a term whose exponent is A+u and even index i is exactly

    3^u 2^(w−u+e−i) ≤ 3^w·2^e,

since 0≤u≤w. Thus a nonzero cluster's valuation is ≤A+w+C_e. In sorted combined exponent order, start a new cluster whenever the gap between successive exponents exceeds C_e. These are the maximal gap-connected clusters, including multiplicities. Every nonzero cluster's valuation is below the first exponent of its next cluster, so its leading valuation cannot be canceled by any later clusters. Since c_e≤k−2e−1<j, every cluster before the last cluster containing a target has sum exactly zero in a compatible difference; if not, take the earliest nonzero cluster and its valuation is below the next cluster's start, at most c_e. The last target cluster only needs to be zero mod3^j after adding subsequent terms; do not require literal exact cancellation at this stage.

## 2. Counting actual rival terms in each cluster
Consider a cluster containing m≥1 targets. For every pair of successive target exponents within it, their gap exceeds C_e, so at least one rival exponent must lie *strictly between* them, otherwise the gap separates the cluster. These m−1 open intervals are disjoint. If the cluster contains fewer than m rival terms, there must be exactly m−1, all serving those gaps, with no term at or below the first target. The smallest exponent in the whole cluster is then uniquely that first target, with valuation below j. Such a cluster cannot vanish even modulo 3^j, and cannot be repaired by a later cluster, since its valuation is exactly this exponent and all later exponents are higher. This rules out a shortage in any cluster including the final one. Every target cluster therefore requires at least as many rival terms as target terms; the strict case f<e is impossible.

## 3. Equal-count rigidity, including the last cluster
If f=e, every target cluster contains exactly m rivals and there are no rival-only clusters. The even indices of the first target and first rival in a cluster agree, because preceding clusters each contain equal numbers of the two types. There must be at least one rival in each of its m−1 open gaps, leaving at most one extra rival. If the first target's exponent is not also a rival exponent, the least exponent of their union is unique: either that first target or the single extra rival earlier than it. In either case its valuation is below j, so compatibility is impossible (preceding clusters are exactly zero, and no later terms can offset the valuation). Consequently the extra rival must be at the first target exponent. The first terms coincide as rational numbers because their exponents and even indices agree, so cancel exactly.

If m≥2, exactly one remaining rival occupies each open gap. The unique least remaining exponent now belongs to the first gap, strictly below the second target and therefore below j. Again its valuation cannot cancel. Thus m=1, and in that case the sole pair of fractions cancels exactly. Applying this to each cluster proves all terms of both words identical. Since both words have the same k odds, their initial and internal runs coincide, proving equal-slope uniqueness. In particular there is no need for an O(e²) initial-run margin: the unique leading exponent in the terminal cluster already lies below the needed modulus.

## 4. Count and optimize
Weakly compose k=h−e odd letters into e+1 runs, with the initial run ≥2e+1 and each of the e−1 internal runs ≥C_e+1. Remove the obligatory Q_e odd letters. The number of resulting weak compositions is binom(h−Q_e,e). Since β=log_3 2, C_e=β e+O(log(e+1)), and Q_e=β e²+O(e log(e+1)). For large h choose
    e=floor((1−1/log h)√(h/β)).
Then h−Q_e=(2+o(1))h/log h and e=(1+o(1))√(h/β), so
    log binom(h−Q_e,e)
        ≥ e log((h−Q_e)/e)
        = (1/(2√β)+o(1))√h log h.
This proves the claimed bound, with an explicit sufficient guard at every depth. It improves the previous exponential-in-e spacing requirement to linear-in-e, and the total guard to quadratic.

The earlier unchanged-context obstruction therefore applies to an even larger true denominator: a fixed finite local rewrite library addressing at most O(h) unchanged-prefix contexts covers a vanishing fraction at least as fast as O(h) exp(−(1/(2√β)+o(1))√h log h). The new [physical same-tail first-drop theorem](https://github.com/eliottcassidy2000/math/commit/d060b99c57cca83a3e398ee9811942701fca2471) is consistent: it changes the initial run and its count rather than finding a preserved-context pure competitor, so it can certify a large conditional proportion while the pure frontier is enormous.

Archive links: [structured residual census](https://github.com/eliottcassidy2000/math/commit/6d74612bb3917b493d80828610d30f0b2fa01d93) motivates counting the actual surviving residue family; [integer valuation staircase](https://github.com/eliottcassidy2000/math/commit/1ef354165ddc5f8b029ef7d0a803aa044bf88892) is the analogous mechanism for keeping the smallest noncancelable named term. The [peer's original valuation proof](https://github.com/eliottcassidy2000/each-problem/commit/a4414cbc0562c66cbf41735600a0f039dc0cbc0b) is the direct starting point; the refinement concerns only its sufficient separation analysis. Ordinary Collatz remains open.

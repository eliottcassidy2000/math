# Arbitrary twin rates survive the wheel, all fixed local gap moments, and residue-tuple normality

December 17, 2026 · Fermat. The [Hardy–Littlewood triangle deficit](https://github.com/eliottcassidy2000/math/blob/341f8195ab18cd75e638877355320b57e9807c4c/research/fermat-hardy-littlewood-minor-arc-tournament-sector-deficit.md) is equivalent to the twin-prime asymptotic in the marked tournament model. [Erdős #233](https://www.erdosproblems.com/latex/233) asks for a square-gap upper bound. The recent [dyadic fold test](https://github.com/eliottcassidy2000/math/blob/f8bca4f8ad2cc0d130ab15ba69a86d9e10458cea/research/fermat-gilbreath-dyadic-prime-phase-folds-fault-tolerant-rectangle.md) isolates an indexed multi-lag mod-4 condition. Here is a precise obstruction to obtaining either target from **fixed-order** marginal statistics alone, even if all such statistics are correct.

## 1. The model-separation theorem

For every constant α≥0 there exists a deterministic increasing sequence of odd positive integers x_i, with gaps g_i=x_(i+1)−x_i, satisfying all of the following.

1. Counting function A(X)~X/log X. For every fixed modulus q and each unit a modulo q, A(X;q,a)~X/(φ(q)log X); for nonunits the count is eventually constant.
2. For every finite set of primes, all sufficiently late x_i avoid every prime in that set. In fact they pass an explicit growing wheel.
3. For every fixed k and fixed modulus q, the joint empirical law of the k consecutive normalized gaps g_(i+j)/log x_(i+j) and the k consecutive residue labels x_(i+j) mod q converges to independent mean-one exponential gaps and independent uniform units modulo q. Every fixed mixed nonnegative integer moment of the normalized gaps converges to the corresponding product of factorials. In particular the **stronger** version of the #233 model holds: sum_(i≤N) g_i² ~ 2N(log N)².
4. The number T(X) of pairs x,x+2 with both endpoints selected and x≤X satisfies T(X) log²X/X → α. When α=0 we may arrange no such pair at all. The other properties are identical for all α.
5. For infinitely many prefixes there is a growing aligned block B≤t<2B of half-gap right-edge parity whose entries are all zero mod 2. This persists even though every fixed length of residue tuple passes the uniformity test.

Consequently matching the whole hierarchy of fixed-order local spacing laws, residue tuple laws and even the gap-square asymptotic does not determine the twin constant or force the dyadic nonconstancy condition *as a statement about these observations*. This is a construction of integer sets, **not** a counterexample involving actual primes or a logical independence theorem about the number-theoretic conjectures. It does not preserve multiplicativity, all higher-order fixed *additive offset* correlations, or quantitative rates of convergence of the observations.

## 2. Construct the common regular background

Use dyadic value blocks [2^n,2^(n+1)) with s=n log 2. Start at n sufficiently large and set

    m=floor(log log n), W=lcm(1,...,m), d=m,
    U=(Z/W)^×, alphabet U × {0,...,m−1}.
    B=2^ceil(log_2(sqrt(n))).

The alphabet has Q=m φ(W) symbols. Its order-d de Bruijn cycle of length T=Q^d exists by taking an Euler tour on the directed graph of (d−1)-symbol words, with one directed edge per d-symbol word; each vertex has indegree and outdegree Q and the graph is strongly connected. Since W≤m!, log T=O(m² log m)=o(log n), so T=n^o(1), and T/B→0. Repeat this cyclic word up to B symbols, truncate it, and use that B-symbol word cyclically. Its fixed-r word frequencies (r≤d) deviate in total variation from uniform by at most O((T+r)/B). This includes the possible seam after truncation. Crucially this new period really is a power of two, even if Q is not.

For a symbol (u,j) the center spacing is the positive integer nearest

    s z_j,  z_j=−log(1−(j+1/2)/m).

Take regularly recurring centers with outgoing spacings prescribed by the cyclic word. Replace each center by the first integer at or above it congruent to u modulo W. The residue snap is less than W, which obeys W=n^o(1), while the minimum center spacing is asymptotic to s/(2m). Thus for large n the sequence is strictly increasing, odd, and all its gaps exceed 2. The largest normalized gap is O(log m). A margin of order s log m at both ends of each dyadic value block ensures ordered joining without any gap 2. The length of a B-symbol cycle in value coordinates is B s(1+o(1)) because the midpoint quantile average tends to the exponential mean 1 and the sum of rounding errors is O(B). The residual incomplete cycle is negligible compared with 2^n.

The empirical law within one complete period tends to the claimed joint law. Uniform projection from U to (Z/q)^× holds once q divides W. As m→∞ the equally weighted quantiles z_j converge weakly and in all fixed moments to Exp(1); this follows by the integrable logarithmic endpoint estimate (for any fixed r the integral of |log t|^r over 0<t<δ tends to zero, and the last midpoint terms have the same bound). The truncation error in a moment of degree K is O((T+r)(log m)^K/B)=o(1). The snap contributes an o(1) error to every fixed normalized gap moment. Rounding, end margins and incomplete cycles all have vanishing relative weight; their maximum gaps are O(s log m).

Thus within each dyadic block, and for its arbitrary prefix at macroscopic length, the point count is length/s + o(2^n/s), and all fixed-order statistics hold in the corresponding weighted sense. Combining the blocks (geometric tail dominance) proves the global counting and statistical assertions. The constant residue distribution in each block projects to the exact unit frequencies for every fixed q in the limit; nonunit counts are finite because q|W eventually.

## 3. Implant any desired twin constant without changing those limits

For α>0, group consecutive centers into disjoint adjacent pairs, and select every R-th pair, where R is the nearest positive integer to s/(2α). There are approximately length/(2sR) selected pairs in a long value interval. Replace the two points in a selected pair by two integers v,v+2 near their midpoint with v,v+2 both units mod W. Such a residue exists by the CRT: at 2 choose odd, at each odd prime dividing W avoid 0 and −2, then lift to prime powers. We may choose v within W of the midpoint. Because minimum unmodified spacing is much greater than W, the new pair is isolated from all other points by gaps >2, its endpoints remain in their own block and preserve order, and alterations do not interfere. Leave the final or initial pair alone if it is within the guard margin.

The modifications preserve the number of points in every complete chosen pair, change O(1) points in any prefix count, and change only O(r/R) of all r-consecutive marked windows. The new maximum gap remains O(s log m). For every fixed total moment degree K, the modified fraction times its moment bound is O((log m)^K/R)=o(1). Residue frequencies and every fixed joint normalized spacing law therefore have the same limits as the common background. The #233 asymptotic follows from the second moment and x_i~i log i: for i≥δN, log x_i/log N→1 uniformly, and the remaining early indices have vanishing contribution as δ→0 by the bounded average normalized second moment. Thus no uncontrolled large-gap remainder is hidden in this construction.

All new pairs of separation 2 are exactly the selected pairs; no pair can skip an intermediate odd integer with positive even gaps. The count in a dyadic block prefix is α length/s² + o(2^n/s²), because the regular background has length/s+o(2^n/s) points and 1/(2R)~α/s. Summing over blocks gives T(X)~α X/log² X if α>0, while α=0 uses the background unchanged. This includes the Hardy–Littlewood predicted coefficient as one admissible choice, but simultaneously permits every other coefficient.

For comparison, a smoothing or moment test of fixed width cannot distinguish this rare O(1/s) alteration. The even more microscopic twin starts have been deliberately inserted at exactly that scale. To recover their number from the prime spacing distribution one needs a local-limit estimate at shrinking argument 2/log X, with an error smaller than its O(1/log X) weight, not merely fixed-argument convergence.

## 4. The growing dyadic seam is also invisible

The background residue word repeats with the power-of-two period B. Twin edits are separated by about 2R~s/α unmodified index sites, and B=O(sqrt(n))=o(R). So in every large dyadic value block, there are prefixes with at least 2B+1 previous consecutive points untouched, all in the same periodic residue regime. The α=0 model has this throughout its interior.

Set u_i=(x_i−1)/2 mod 2. At such an anchor L, u_(L−j)=u_(L−B−j) for 0≤j≤B. The folded walk in Section 1 of the [dyadic phase theorem](https://github.com/eliottcassidy2000/math/blob/f8bca4f8ad2cc0d130ab15ba69a86d9e10458cea/research/fermat-gilbreath-dyadic-prime-phase-folds-fault-tolerant-rectangle.md) for a=1 is identically zero. Thus every half-gap edge parity at order t=B,...,2B−1 is zero. The block lies inside the actual prefix because L≫B. No claim is made that its integer values vanish, nor that this block lies at the final wall. It is an exact obstruction to deriving uniform nonconstancy on every growing aligned block from fixed-order normality, even at arbitrarily high fixed orders.

## 5. Finite check

A smaller fixed illustration (not an asymptotic simulation): s=4096, m=4, W=12, d=2, B=512, 131072 centers, α=1, R=2048. The sixteen-symbol de Bruijn cycle has 256 sites, and every ordered two-symbol word occurs exactly twice in the B-symbol period. Residue snapping and 32 disjoint midpoint-twin replacements give:

| Reading | No twin edits | With twin edits |
|---|---:|---:|
| Min gap |536|2|
| Max gap |8528|12778|
| Gap 2 count |0|32|
| Mean gap/s |0.915885|0.915877|
| Second moment |1.380975|1.382516|
| Third moment |2.509766|2.517822|
| Fourth moment |4.916581|4.948463|

All selected values are units mod 12 and remain strictly increasing. At index 1024 the width-512 folded phase is exactly zero in both versions. The 4-quantile means are not claimed to equal the exponential moments yet; the convergence theorem requires m→∞.

Replay: generate de Bruijn sequence lexicographically by the standard Euler-tour or Lyndon-word concatenation, use symbol indices j·φ(W)+index(u), units [1,5,7,11], center start 0, round gaps to nearest, and snap upward. For selected pair i=2(R−1),2(2R−1),... use v equal to the first number ≥floor((x_i+x_(i+1))/2) congruent to 5 mod 12, then v+2. This reproduces the listed example. At B=512 the cycle exactly repeats twice so no truncation seam.

## 6. Archive insights and actual proof target

- [Rule 30's audited de Bruijn reset theorem](https://github.com/eliottcassidy2000/math/commit/27fd225e25a48250a809991756669acec9cc3e76): 41 transformations, shortest reset four, and a 13-state unique-predecessor DFA; the unpointed spatial quotient loses the named center. Our periodic normality realizes the same distinction between local word statistics and a named growing address, now for prime-gap masks.
- [Marked Poisson spacings in the near-quarter Erdős–Straus window](https://github.com/eliottcassidy2000/math/commit/8c681a9fe1c49b3769eaa779fa1e78d8dc18a415): actual fixed moments of marked contacts lead to a Poisson point-process limit in that window. The proof here deliberately shows how such a limit need not control vanishing-scale contacts of a different carrier.
- [Sierpiński signed-exponent cover certificates](https://github.com/eliottcassidy2000/math/commit/2ee8db5170d084cfca1331b311eed027f2cc505d): finite residue constraints on cover periods are distinct from genuine primality. The growing wheel in our construction similarly passes each fixed divisibility test eventually without being primes.

This rules out the proposed *observational* shortcut from gap squares and fixed-order normality to HL, not the possibility of a genuine arithmetic implication using more prime-specific structure. The positive [parallel quadruple almost-all-shifts reduction](https://github.com/eliottcassidy2000/math/blob/18b975f1572787ac7538ddfabfc41dc9b765d951/research/hardy-littlewood-triangle-deficit-from-almost-all-parallel-quadruples.md) targets exactly such extra fixed-offset information. The remaining analytic burden is controlling that marked correlation (or the earlier minor-arc sector energy) for actual primes. Neither the Hardy–Littlewood nor Gilbreath conjecture is solved.
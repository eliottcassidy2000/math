# The twin-prime triangle deficit: a microscopic variance test and an exact long-window obstruction

The [unlabelled tournament lift](https://github.com/eliottcassidy2000/math/blob/1e2e3bf3b7b3b9ea83ad8c81896149a23b87e1da/research/dirichlet-grh-unlabelled-optimal-triangle-defect-tower.md) reads the Hardy–Littlewood discrepancy A(X)−B(X) as Δ=binom(|A−B|+1,2). Here A counts prime starts p≤X with p+2 prime and B~2C₂X/(log X)² is the usual predicted main term. The open goal Δ=o(N²) means A/B→1, not just infinitude. This note gives an exact alternative scale at which to attack it, and proves that the same attack cannot simply discard short windows.

## The sharp local statistic

Let a_n be 1 at primes and 0 otherwise, and put M_h(X)=Σ_{n=1}^X (a_n+...+a_{n+h−1})². Expanding without any limit gives
```
M_3 − 2M_2 + M_1 = 2A(X) + 2a_X a_(X+1) + a_(X+2) − a_(X+1).
```
Thus the asserted triangle bound is equivalent to a microscopic short-interval second-moment curvature of 4C₂X/(log X)² plus o(X/(log X)²). The centered version (subtract the empirical density (Σ_{n=1}^X a_n)/X times h before squaring) differs by −2X times density squared, up to edge terms. On a cyclic tape the expansion is exactly twice the lag-two correlation, with no edges. Signs and the microscopic error scale matter: a leading-order variance estimate does not see this curvature. For the distinct mesoscopic zero-correlation problem, see [Montgomery–Soundararajan, Primes in short intervals](https://arxiv.org/abs/math/0409258) and [Gorodetsky, §1.1](https://link.springer.com/article/10.1007/s00209-024-03601-w).

## A countermodel retaining full long-window count laws

Fix any squarefree wheel Q divisible by 6. CRT gives an a∈[0,Q) with both a and a+2 coprime to Q: avoid 0 and −2 at every wheel prime. In each independent block of length 4Q mark four sites in order
```
A₀=a,   A₁=a+Q,   B₀=a+Q+2,   B₁=a+2Q+2.
```
Write p∈(0,1/4] for the desired marginal at every allowed site of the block. Off the marks use independent Bernoulli(p) at wheel survivors and zero elsewhere, in both models. On the marks, allow at most two occupied sites. The probability of exactly the pair ij is p² in the two same-letter cases, and p²(1±w_ij) across letters, with rows A₀,A₁ and columns B₀,B₁:
```
w = [ −1  +1 ]
    [ +1  −1 ].
```
Each singleton atom has weight p−3p², and the empty atom weight 1−4p+6p². Both laws are positive probability laws in the sense of nonnegative atom masses, have marginal p at each mark, and differ at (A₁,B₀), the only marked gap-two pair: its probability is 2p² versus zero.

For a subset of the marks, the joint law of its two letter counts is determined by its single-site marginals and the probabilities of pairs wholly inside it, grouped by pair type. Indeed at most two marks are occupied, so the two-occupancy atoms determine all remaining atoms once the marginal means are known. Same-letter pair weights do not change; the change in a cross-letter pair total is the sum of a submatrix of w. Every full row or column sums to zero. Hence no read changes if either of the two letter subsets is empty or full. This applies to every prefix, suffix, and whole set of marks.

Every interval of length at least 2Q+2 meets each mark set in a prefix, suffix, the whole set, or the empty set; to exclude both extreme marks while retaining middle marks an interval has length at most 2Q+1. By independence across blocks and of unmarked sites, the *whole distribution of the vector of counts in all residue classes mod Q* is identical for each such interval, at each starting point. It is not just the variance or a translation average. The cutoff for this construction is sharp: the interval [A₀+1,B₁−1] reads precisely the two middle marks, as well as unmarked sites whose independent distribution cannot erase the distinct count laws. This is equality of individual window laws, not the joint law of a bank of overlapping windows.

With block-dependent p = min(1/4,Q/(φ(Q) log(3+block start))) on nonnegative starts, both models have expected asymptotic prime density and the correct first-order counts in each reduced class modulo Q. For almost-sure versions of those first-order counts, apply Hoeffding and Borel–Cantelli to the independent bounded block counts, with error O_Q(√(X log X)). The expected lag-two counts differ by 2Σp² over complete blocks, up to O(1), hence by
```
Q/(2φ(Q)²) · X/(log X)² · (1+o(1)).
```
Outside the switched middle pair all other lag-two probabilities agree: endpoints either are independent, have unchanged joint marginals, or are forbidden. Splitting gap-two counts by within-block edges and by crossing edges with even or odd left block also yields independent bounded sums in each family, so the concentration argument applies to those counts too. The difference therefore occurs at the full Hardy–Littlewood main-term scale with probability one under, for example, independent sampling of the two models.

## Structural transfer and limit

The 2×2 alternating switch is the same zero-row/zero-column mechanism used to preserve named marginals in conductor boxes. Here the ordered supports A₀,A₁,B₀,B₁ additionally hide the switch from every long-interval residue-count law. The [archive distinction between reconstructing differences and retaining a projection](https://github.com/eliottcassidy2000/abstract-structures/blob/1eead8847e5fa35e61e186a430fa25ef6710d2a8/concepts/exact-vs-noisy-traces/dirichlet-board-difference-cover-versus-positive-compression.md) is concrete here: the microscopic pair difference survives a second difference of the appropriate windows, but is invisible to all larger windows taken individually.

This is an information obstruction for arbitrary wheel-supported tapes, not a counterexample involving actual primes, not a claim that RH or strong zero correlation cannot imply Hardy–Littlewood via another argument, and not a proof of the triangle bound. A viable variance route must recover the named lag-two curvature at o(X/log²X) error, or introduce extra arithmetic information that rules out such transfers.

Replay: with p=1/d, enumerate 11 atoms with integer weights d²−4d+6, four d−3, and six 1±w_ij. For d=4,…,50 and all 16 marked subsets (752 checks), the two joint count laws agree exactly unless the subset selects exactly one A and exactly one B.

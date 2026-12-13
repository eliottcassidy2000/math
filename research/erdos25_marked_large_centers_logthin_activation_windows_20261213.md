# Erdős #25: large coherent centers with log-thin activation windows

A sufficient logarithmic-density criterion for [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25), not a solution in general. The result combines the [groupwise translated-multiples budget](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/gauss_erdos25_summable_anchor_haar_groups_20261210.md) with the [branch-local first-address principle](https://github.com/eliottcassidy2000/math/commit/c9863b5ea40608c0d3f89114492aa739c1cbeaf5). A bad address is charged only while a center is large relative to the active integer, not forever.

Partition the original rules into countably many groups. Group j has any integer center b_j (a representative for every rule in that group), minimum modulus Q_j, and Haar width μ_j, the Haar measure of the union of the group’s untranslated multiples. Let λ_j≥1 and set
```
W = union_j {positive integers n : Q_j ≤ n < |b_j|/λ_j}.
```
Assume
```
sum_j (1+λ_j)^2 μ_j < infinity,
sum_{n≤X, n in W} 1/n = o(log X).
```
Then the original activated hit union has logarithmic density equal to the Haar mass of the undelayed union. Neither |b_j|<Q_j nor a common center across groups is required. The λ_j are separate per-group trades between the exceptional window and the tail price. It suffices, for example, to take all λ_j=1, require sum μ_j finite, and certify the union of intervals [Q_j,|b_j|) as log-null.

## Proof

For n outside W, an active witness in group j has n≥Q_j, hence |b_j|≤λ_j n. Away from n=b_j the positive integer y=|n−b_j| lies in the group’s multiples union and y≤(1+λ_j)n. The map has at most two preimages. Under the zeta probability ν_s assigning weight n^(−s)/ζ(s), the multiples union has mass at most μ_j: its prime valuations have independent tails p^(−as), stochastically below the independent Haar valuations with tails p^(−a), and divisibility is an increasing event. Therefore the noncentral good hits from group j have ν_s-mass at most 2(1+λ_j)^s μ_j. If the central point b_j>0 is active, then b_j≥Q_j and 1/b_j≤1/Q_j≤μ_j, so its charge also has a summable bound.

For 1<s≤2, the tail over groups j>J outside W has ν_s-mass at most 3 sum_{j>J}(1+λ_j)^2 μ_j, since we may sum the individual bounds. To pass to harmonic averages, for n≤X use s=1+1/log X and n^(s−1)≤e, and use ζ(s)/log X→1. Thus the entire tail has upper logarithmic mass bounded by three times e times its weighted Haar budget; the contributions inside W are log-null. For each retained group, n beyond a fixed cutoff gives positive y=n−b_j. Actual hits are contained in this shifted multiples set; no equality of sets is assumed. Letting the multiplicative distortion n/y tend to one bounds its upper log mass by μ_j using the coefficient-one harmonic inequality for multiples (condition the zeta product law on n≤Y and use negative correlation of an increasing event with that decreasing event). Finite periodic prefixes give the lower bound μ_j regardless of first hits. Consequently each retained group admits finite original-rule approximants with vanishing upper logarithmic difference; take their union and then let J grow. Finite periodic prefixes bound the total liminf from below by the full Haar union. The upper bound from the approximants gives equality. QED.

## Strict separation on coherent prefixes

Let Q_j grow sufficiently rapidly, and for each j take every modulus in the window [Q_j,2Q_j], disjoint from the prior windows. Write L_{j−1} for their previous lcm. Choose b_j negative, congruent to b_{j−1} modulo L_{j−1}, with magnitude in
```
[Q_j exp(sqrt(log Q_j)), 2Q_j exp(sqrt(log Q_j))].
```
Take Q_j large enough for the interval to contain such a representative, for its Haar width to be at most 2^(−j), and for sqrt(log Q_j) to dominate twice the sum of the prior square roots. The Haar-width choice follows from [Ford’s divisor-in-interval upper bound](https://annals.math.princeton.edu/2008/168-2/p01) for (Q,2Q], plus the single modulus Q. Use λ_j=1. The j-th interval in W has harmonic mass O(sqrt(log Q_j)), so at X≥Q_j and before Q_{j+1} all windows together have harmonic mass O(sqrt(log Q_j))=o(log X). The criterion proves the logarithmic density.

The negative-anchor price (1+|b_j|/Q_j)^2 μ_j of these designated blocks is not summable. In fact μ_j ≫1/log Q_j: full incidence has mean bounded below by a positive constant, and its second moment is at most a constant times log Q_j by (q,r)=sum_{d|q,d|r} φ(d), followed by the interval count for multiples of d. Apply Cauchy–Schwarz. Finally any common representative of a prefix that includes Q_j and Q_j+1 is congruent to b_j modulo Q_j(Q_j+1). For large Q_j the least possible absolute representative is |b_j|. Thus throughout X∈[Q_j+1,Q_j²] its logarithmic size is at least (1/2+o(1)) log X. This rules out the [subpower center hypothesis at log-dense cutoffs](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/erdos25_subpower_moving_centers_erdos_20261210.md) on this coherent board. It does not rule out other proof routes or regroupings.

The missing unrestricted step is to control the logarithmic charge of the early-window hits (or the exact owner residual) when the chart centers are incompatible or their exceptional windows are not log-thin.

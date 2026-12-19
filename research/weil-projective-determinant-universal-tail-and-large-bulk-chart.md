# Universal determinant tail and large bulk charts

[Cauchy's moving-chart criterion](https://github.com/eliottcassidy2000/math/blob/d15fb15ad6e2b61e014213807139c9d98ff672d5/research/cauchy-projective-determinant-moving-chart-compactness.md) assumes the largest pair determinant is O(N). Arbitrary near-minimizers need not satisfy it, but **for every ε>0 one can delete at most εN directions to satisfy that bound**, with a constant depending only on ε and an upper bound for the normalized log energy. Moreover any near-minimizing sequence obtaining a strict improvement over the half-disk coefficient has a subsequence with at least (1−ε)N directions on boundedly many integer rows in a common unimodular chart (for each fixed sufficiently small ε).

## A near-parallel bound without any containing disk

For any N distinct primitive integral directions, assign each unordered pair to its longer vector u by Euclidean norm, breaking ties consistently. For each signed nonzero integer d, the possible partners v on det(u,v)=d lie on a single coset of Zu, since u is primitive. Their norms are at most |u|. Thus at most three partners are on the entire chord of length at most 2|u|, regardless of the size of u. Hence
```
# unordered pairs with 0<|det|≤T ≤ 6 N floor(T).
```
The same proof works using any common real area-preserving chart, though the assertion concerns original integer determinant levels. Integrating with T=N exp(−s) shows that the sum of negative parts of log(|det|/N) is at most 6N², and its excess beyond cutoff L is at most 6 exp(−L) N². These are uniform over all packet shapes, not only over bounded charts.

Now if the total normalized log energy is bounded above, the sum of positive parts is O(N²) as well. For each ε>0 choose a constant K so large that fewer than εN²/16 pairs have |det|>KN by Markov. All but εN/4 vertices are incident to at most εN/2 bad pairs (with slack in the constants). For sufficiently small absolute c>0 there is a pair u,v of such good vertices with cN≤|det(u,v)|≤KN: the linear small-pair bound and the bad-pair bound together exclude fewer pairs than the good vertices contain. The intersection of their good neighborhoods has at least (1−ε)N vectors, counting anchors as adjacent to themselves. By Cramer's rule, use coordinates in the basis u,v and rescale both axes by √(|det(u,v)|/N). The resulting real chart puts that core in a box of side O(K/√c), all new absolute determinants being the old ones divided by N. In particular the core has maximum pair determinant O_ε(N).

## Consequence for a hypothetical improvement

The same uniform negative-tail estimate bounds every deleted collection of pairs: if at most εN vertices are discarded, the fraction of unordered pairs incident to them is at most ε, on the N² scale, and the total negative normalized log cost there is at most
```
N² ∫_0^∞ min(ε,6 exp(−s)) ds = ε N² (1+log(6/ε)).
```
This also treats outside–outside pairs, with no assumptions on where they lie. The (N−1)/N normalization contributes only (log N)/N. Thus a fixed strict improvement would still be a strict improvement after passing to the core and renormalizing by the core size (choose ε small depending on the improvement; the additional log(normalization) shift tends to zero with ε). Cauchy's criterion, now applied only to the large core, forces a bounded-row subsequence. This does not establish the optimum over such strips. It replaces arbitrary escape by a more specific finite-row obstruction at any proposed fixed improvement.

Three archive distinctions are used in the proof. [Period vs. cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md) says to keep exact determinant levels, not their residues; the spacing estimate depends on the exact level. [Same-address descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) asks for the same two anchors ruling both coordinates, not a separate best chart for every marginal. [Local update/global read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) here amounts to a one-vector strip bound that controls the global integration tail through ownership by the longer endpoint. The result concerns integer projective frames, not an absolute shtuka construction.

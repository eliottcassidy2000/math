# A nonconstant winner row costs one quarter of random subsets

The [sharp one-spare theorem](https://github.com/eliottcassidy2000/math/blob/d1c327d718a24b64a79285d2486c034f374dbcf1/research/gilbreath_one_spare_sharp_all_subset_winner_masks_20261214.md) excludes unanimity for any mixed winner triangle. It gives a missing fraction of at least 1/(m+1) by counting (m+1)-sets. Where the desired mask has **some nonconstant row**, there is a stronger uniform bound. Among the m-subsets of an ordered pool of P entries, the number N of copies of that mask satisfies
```
N ≤ binom(P,m) − (1/2) Σ_{t≥1} binom(P−2t,m−1)
  ≤ (3/4 + m/(4P)) binom(P,m).
```
Binomial terms vanish below the lower index. In particular the upper density is at most 3/4 for fixed m as P grows. Rows with ties are allowed. The theorem does not claim this bound is attained, and does not apply when every row is constant but different rows have different winners.

## Proof by incompatible roles on the shared core

For any fixed (m−1)-subset B, there are L(B) pool entries strictly left of the core and R(B) strictly right of it. One cannot have both a good extension on the left and a good extension on the right. These two m-subsets share consecutive cones on B, each placed one slot earlier in one mask than in the other. Their agreement with the prescribed mask would force every pair of neighboring marks at every depth to agree. This contradicts a nonconstant row. Thus at most max(L(B),R(B)) incident extensions are good.

Each good m-subset contributes twice, once by removing its first entry and once by removing its last. Each of the two roles also counts every m-subset exactly once without the goodness condition. Consequently
```
2N ≤ Σ_B max(L(B),R(B))
   = 2 binom(P,m) − Σ_B min(L(B),R(B)).
```
The tail min(L,R)≥t means all core entries lie between the first and last t pool entries; its count is binom(P−2t,m−1). To get the simpler bound, pair each term binom(P−2t,m−1) with its no-larger neighbor binom(P−2t−1,m−1). The sum of the paired sequence is binom(P−1,m), so the sum of the retained terms is at least half that. Divide by binom(P,m).

This is an ordered shared-core (shift-graph) obstruction. Its proof only uses the marked cones and would be unchanged for other deterministic nearest-neighbor triangle rules. The witness based on signed Gilbreath differences is needed on the complementary class of row-constant, nonmonochrome masks. Neither conclusion prescribes which subsets are selected by an actual-prime existence argument.

Archive comparisons: [the marked deletion deck](https://github.com/eliottcassidy2000/math/blob/157ded17f94464bbb52c5f1015921d1cc54dce42/research/gilbreath-marked-k-deletion-deck-rank-and-two-deletion-recovery.md) also tracks a slot shift, but its invariant is a binary row span. [A203069's window](https://github.com/eliottcassidy2000/math/blob/4d7ba7da7a1a13c503d0807ecfa44b77b75a6646/05-knowledge/results/a203069-sharp-window-and-isolated-prime-displacements.md) suggested counting missing opportunities on the shared state rather than full histories. [The tournament reachability crosscut](https://github.com/eliottcassidy2000/math/blob/4d7ba7da7a1a13c503d0807ecfa44b77b75a6646/05-knowledge/results/tournament-refinement-mobius-three-cycle.md) illustrates why the right graph is the compatibility graph on moves, not a tournament obtained by forgetting the overlap.

# Shared relays for many erased sliding Gilbreath chord comparisons

Continue the [two-erasure budget](https://github.com/eliottcassidy2000/math/blob/c0e2dd5e05997aeae54a8d4377a4a3aa74291001/research/hadamard-gilbreath-sliding-chord-exact-two-adaptive-erasures.md). There are c>=max(3,e+1) disjoint lag columns, each with at least two named labels. Write s=n-c. Comparisons return XOR or an announced erasure; no edge may be retried. A single shared adaptive bank always uses at most **s+e+ceil(e/2)** attempts. When at least e columns are pairs, this is exact, even just to decide silence of the ordinary band or the shifted band.

## Upper bound
Greedily run a successful forest inside each column using untried comparisons. Call a column broken if it stops disconnected. If there are b broken columns, at least b erasures have already been spent. Pair up the broken columns. For each pair of columns, query untried cross-comparisons joining different successful components until connected or out of such comparisons. If one broken column is left unpaired, do the same with it and a fresh intact helper column.

A failed first repair of any pair spends at least two new erasures: the complete bipartite graph on the two full columns has every nontrivial cut of size at least two. After any failed repair, bring in a fresh intact helper. If that, too, fails, some previous successful component did not get joined to the helper at all: every vertex of the component has an erased comparison to each of the at least two helper vertices. Again at least two new erasures were spent. Continue until the group is connected; there are enough helpers since the total number already-broken columns plus helpers used is at most
```
b + (b mod 2) + floor((e-b)/2) <= e+1.
```
Each initial pair or singleton-with-helper costs one extra successful edge beyond its own noiseless rank. Each helper after a failed round costs one more. Therefore the total extra successes are at most
```
ceil(b/2) + floor((e-b)/2) <= ceil(e/2).
```
All accepted queries form a forest, so this overhead is exact per actual merger, and the only other attempts are erased queries. Nothing about actual prime-height distributions is needed.

## Lower bound on pair-rich forests
Choose e two-vertex lag columns. Answer zero on every successful query and erase their e internal edges whenever attempted. All successful certificates that recover each lag chord must have query components coarsening the original columns. For ordinary-band silence a successful component can instead cross all lag edges; this yields at most two query components as in the previous proof, and already needs n-2>=s+ceil(e/2) successes. Otherwise a selected pair cannot form its own component (its sole internal comparison never succeeded). Each merged group of r>=2 original columns can cover at most r<=2(r-1) selected pairs and pays r-1 successes beyond independent trees. Thus any ordinary or shifted certificate needs s+ceil(e/2) successes on this no-internal-edge transcript. As soon as one fewer success has been delivered, spend any remaining erasures on subsequent attempts, then the strategy still needs a final success. This forces the full budget stated above.

For e=3, [the full classification](https://github.com/eliottcassidy2000/math/blob/9eea16a64b40052412acc996b9a59a6b4e0b17e8/research/euclid-gilbreath-three-adaptive-erasures-two-label-threshold.md) distinguishes the intermediate regime as well; here the pair-rich law works for arbitrary e.

For ordinary width h and K overlapping full bands, the number of pair columns when h <= s=h+K <= 2h is 2h-s=h-K; the pair-rich formula therefore applies for K<=h-e in that range. With sizes (2,2,2,3,3), three erasures require 12 attempts versus noiseless 7. Independently replaying every possible set of zero through three erased edges gave 47,972 cases and a maximum of 12.

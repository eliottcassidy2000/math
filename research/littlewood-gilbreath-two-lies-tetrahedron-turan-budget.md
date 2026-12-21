# Two wrong physical reads have a tetrahedron-minus Turán constant

Use [Shannon's many-error canonical cap-three bank](https://github.com/eliottcassidy2000/math/blob/ed61cc28e4c5f3ad07fc7c4b5f4edbd569c607a8/research/shannon-gilbreath-cap-three-many-wrong-physical-reads.md). A retained one-charge tape is labeled by a subset C of [h]; physical row S answers 1[S⊆C]. We keep C=empty and every label |C|≥t. To accept every retained impulse despite e wrong distinct physical reads, the restricted distinct-label distance must be at least D=2e+1. The zero (no-charge) tape requires no additional separation: every selected singleton tail already accepts it. The optimization here is for the canonical retained bank, not for every possible equal-cardinality choice.

**Result.** For two errors (t=3 and D=5), the minimum number of fixed physical reads is
```
(5/7 + o(1)) binom(h,3).
```
More generally for t≥3 fixed and D=2^t−3 (one error below the top of the dyadic plateau), its leading constant is 1−π(F_t), where F_t is the t-uniform hypergraph of three distinct faces of a (t+1)-set. In this notation F_3=K_4^−. The numerical value for t=3 uses the external theorem π(K_4^−)=2/7, proved in the [Jeong–Park–Yang preprint](https://hexagonmath.org/2612.01018v1) and [Balogh–Lidický–Pfender–Volec preprint](https://hexagonmath.org/2612.00285v2). The reduction below is independent of those proofs.

## Construction

Read every nonempty row of size <t. Among t-rows read precisely the complement of a largest F_t-free t-graph; read no larger rows. Separation of empty from a high label already follows from the 2^t−2 nonempty proper subsets of any t-subset of the high label. Two incomparable high labels split into disjoint query families using one exclusive element from each label, together with at most t−2 other elements from a chosen t-subset of the respective label. This gives 2(2^(t−1)−1)=2^t−2.

For nested labels C⊂D, choose A⊆C of size t and x∈D\C. The nonempty proper subsets of A∪{x} containing x give 2^t−1 possible separating reports. At most two t-rows are omitted on any (t+1)-set, and smaller rows are universally retained. This leaves at least 2^t−3. Thus the upper bound uses binom(h,t)−ex(h,F_t)+O_t(h^(t−1)) reads.

## Arbitrary larger rows do not improve the leading constant

Given an optimal bank, let H be its set of omitted t-rows. If a (t+1)-set W contains three omitted t-rows, those rows share a point x because t≥3. Compare the impulses W and W\{x}. Exactly 2^t of the full physical reports distinguish them: all subsets of W containing x. Three of those are omitted. To attain 2^t−3 the bank must therefore include row W itself. This implication holds without assuming that the bank reads all smaller rows.

Hence at most O_t(h^t) of the (t+1)-sets span a copy of F_t, because the explicit upper bank already reads O_t(h^t) rows. On a uniformly sampled fixed-size m-set the probability of even one bad (t+1)-set tends to zero as h→∞. Its expected density of omitted t-rows equals the density of H and is at most ex(m,F_t)/binom(m,t)+o(1). First let h→∞ and then m→∞. This gives the matching asymptotic lower bound, even allowing arbitrary physical query sizes. It deliberately does not claim an exact finite optimum or a bound on the next-order term.

The omitted rows form a genuine hypergraph, not only a numerical echo. At t=3 their vertex links are triangle-free. The extremal construction routes the unread triples through a recursively blown-up six-vertex hypergraph; its 2/7 omission density gives the 5/7 read density. This is a fixed-bank theorem for a mathematical gate model, not for consecutive-prime half-gaps.

Directly checked 143,399 pairs of retained labels over sixteen greedy F_t-free fixtures with 3≤t≤6 and t+1≤h≤t+4, comparing physical row incidences. The asymptotic lower bound does not rely on that replay.

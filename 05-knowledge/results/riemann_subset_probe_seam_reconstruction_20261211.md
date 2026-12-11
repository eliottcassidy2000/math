# Split seam orders can be reconstructed with O(n log n) subset probes

The [two-hole inverse theorem](https://github.com/eliottcassidy2000/math/commit/378562cdc55df2fb49c7ceaf50c15fa3f9f2870b) reads a labeled split congruence order from all pair experiments. Let a probe now omit an arbitrary chosen subset U of the common-amplitude branch spikes. Then the same order can be reconstructed adaptively using at most
```
1 + sum_(j=1)^(n−1) (1 + ceil(log₂ j))
```
true lattice-length reads. In contrast, with exactly two holes per read, even a single exceptional seam requires binom(n,2)−1 reads in the worst case.

## The max read

As before fix k≥s≥all seam depths. Let L(U) be the lattice length and λ the effective path-bottleneck depths. The empty probe gives W=ns−L(∅), the total seam tree weight. Hence each length read gives
```
F(U) = L(U) − |U|k − (n−|U|)s + W = MST_λ(U).
```
For v not in nonempty U,
```
F(U∪{v}) − F(U) = max_(u∈U) λ(v,u).
```
Indeed, for each positive integral threshold t, the edges λ≥t are equivalence classes. The threshold rank rises by one exactly when v joins a class already occupied by a point of U. Summing over thresholds proves the formula, including zero depths.

## Adaptive reconstruction

Insert the labeled branches one at a time, keeping all depths among previously inserted labels. For each new branch v and any nonempty subset U of old labels, F(U) is already computable. One new oracle read, on U∪{v}, therefore gives the maximum depth from v to U.

First read the maximum b on all j old labels. Binary split the candidate maximizing set: test one half, retain that half if the maximum is b, otherwise retain the other. In at most ceil(log₂ j) reads find one maximizing old label p. Every other old label u has
```
λ(v,u) = min(b, λ(p,u)).
```
The lower bound is the ultrametric-similarity inequality. If λ(p,u)<b, a strict larger depth from v to u would give a larger depth from p to u by the same inequality. If λ(p,u)≥b, the upper bound is maximality of b. Thus one maximizer extends the entire reconstructed hierarchy. A deterministic exact replay reconstructed 384 generated hierarchies of sizes 3–50; the largest query count was 256.

## A quadratic obstruction for pair-only probes

Assume there is exactly one unknown pair with depth a>0 (known), all other depths zero. Then W=a for every candidate order. Among two-hole reads, the length differs from its common background only on that specific pair. An adversary can therefore answer with the background until one last candidate is left. This gives the stated quadratic bound even if the algorithm knows the promise and can choose pairs adaptively. In this same family the max read can group-test the exceptional pair: F(U)=a exactly when both endpoints lie in U. The larger query model is therefore consequential. This does not claim the O(n log n) bound is optimal for arbitrary subset probes.

## Archive draws

- [Tournament compression and fingerprints](https://github.com/eliottcassidy2000/math/commit/9e960416a8ec67af01dc2cac99eae0db7b0d91db): compare query models before reporting a compression factor.
- [Ordered-partition sigma formula](https://github.com/eliottcassidy2000/math/commit/38b465337b9b8c338e918c6d250599d6152c5275): separate the partition into blocks from the labels retained inside them.
- [Hierarchical lonely-runner clocks](https://github.com/eliottcassidy2000/math/commit/1d62da1b7ab4d1355c263879d5a31ee4a9da69ee): a depth threshold sees only occupancy of existing clusters, not all inter-branch pair data.

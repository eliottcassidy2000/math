# The balanced pair-XOR low band and its first cross-edge jump

In the fixed distinct-pair model, let A,B be the two mask shores of the same even size s≥4, and keep total parity trusted. A relevant cut meets each shore oddly, and its size must be at least k. This complements the [first high-block omissions](https://github.com/eliottcassidy2000/math/blob/4c38e3a3e85a415bff5f0504dd6857261e2cfca7/research/gilbreath-pair-xor-balanced-small-deficit-s-plus-one-sharp.md), [second omission interval](https://github.com/eliottcassidy2000/abstract-structures/blob/69de869e8b482229bb00fcf7e08c4aaf9ffcf9c7/abstract-concepts/gilbreath-balanced-pair-bank-cross-block-beyond-boundary.md) and [width-eleven complete finite spectrum](https://github.com/eliottcassidy2000/math/commit/db04023674331193d9c3abd41ec8b6d573679632).

## Complete optimum and all optimal banks through k=2s−2

The exact cost is **sk/2**. Every optimal bank has **no crosses at all**. It is precisely a union of a d_A-regular graph on A and a d_B-regular graph on B, with d_A+d_B=k, such that each graph has all odd cuts of size at least its degree.

For each mixed pair (a,b), the cut size is deg(a)+deg(b)−2·1_(ab present). Summing its lower bound k over all s² pairs gives
```
2s E − 2X ≥ s²k,
```
where E counts edges and X counts crosses. Equality at E=sk/2 forces X=0 and equality separately for all pairs. Thus every vertex on a shore has the same degree. The odd-cut criterion is then necessary by pairing any odd cut in one shore with a singleton in the other, and is sufficient by independent addition.

The degrees d_A,d_B can always be chosen with 0≤d_A,d_B≤s−1 in this band. Degree zero is empty; degree one uses a perfect matching, since odd subsets split a pair; for any larger degree choose the corresponding connected vertex-transitive circulant, whose edge connectivity equals its degree by [Hadamard’s cut argument](https://github.com/eliottcassidy2000/math/blob/154449c665c8bbfffc25874015836fa2d24021fe/research/gilbreath-pair-xor-arbitrary-lies-exact-odd-order.md). At k=2s−2 the unique bank is the two shore cliques. At k=2s−3 the banks delete exactly a perfect matching in one shore from those two cliques: its side is (s−2)-regular, and if the smaller side of a cut has size u≤s/2 then its boundary is at least u(s−2−u+1)≥s−2.

## First jump: k=2s−1

Put E_0=sk/2=s²−s/2. Then **E_0+2 ≤ E_min ≤ s²**. For s=4 this gives exactly 16, in agreement with the complete width-eleven table. No assertion of sharpness for larger s is made by this bracket.

A cross-isolated vertex on each shore would give a mixed two-site cut of size at most 2s−2. Therefore at least one entire shore is covered by crosses, so X≥s. The mixed average above requires E≥E_0+1. Suppose exactly E_0+1 were attainable. Then X=s and every mixed pair would be tight. With x_ab the cross incidence entry, this says
```
deg(a)+deg(b)−2x_ab=2s−1   for all a,b.
```
Subtract two rows. Their cross-incidence difference is constant on all columns. Thus rows are either identical to one another, or if some pair differs then those two are the all-zero and all-one rows, and every row is one of those two. With X=s the only possibilities are a full star from one shore to the other, in either orientation.

Orient the star from a single a to every vertex in B. A noncenter vertex of A has degree at most s−1, and every vertex of B total degree at most s. Tightness for their mixed pairs forces both degrees to attain those maxima. Thus the center is adjacent inside A to every noncenter and already has s cross neighbors, giving total degree 2s−1. Its mixed pair with a B neighbor then has size 3s−3, exceeding 2s−1 for s≥4, contradiction to tightness. The upper bound is the two cliques plus a full cross star: any relevant cut splits each clique oddly, costing at least s−1 there, and splits the star at least once because the selected subset of B is odd and cannot be empty or full.

## Cross-archive lenses

- [Heisenberg field partition via a short commutator word](https://github.com/eliottcassidy2000/math/commit/e272f6db91ee35020f9ad2c4f97d393889fd4474) recovers a target without describing every hidden coordinate. Here a mixed-pair scalar sum certifies that every optimal low-noise layout is forced to factor into certain shore graphs.
- [Periodic Berggren thinning](https://github.com/eliottcassidy2000/math/commit/54401d75680aa1511097dbbdb94cacf301ab98fd) distinguishes an actual retained mask from its mass. Here the exact equality case, not the lower bound alone, determines which cross edges can be deleted.
- [Squarefree cyclic-complement saturation](https://github.com/eliottcassidy2000/math/commit/91e51b1b00a71e21ab4f3ff4029c7bf7b45ccf83) organizes objects by the subgroup fixing a marked component. In the first jump, it is instead the unique neighborhood of the full star that survives row-difference saturation; the analogy is about retaining a marked block, not a representation-theoretic equivalence.

This proves a finite observation theorem for any balanced mask. The parity model by itself does not certify the prime-2 wall.

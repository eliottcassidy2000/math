# Balanced clone batches without turning book quotas into pair conflicts

For [Erdős 600](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/600.lean), keep the witness-set viewpoint of the [three-page atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/42c7534bfbcae4117181c10b8dfbfa23819c342a/abstract-concepts/erdos600-three-page-sunflower-witness-kernel.md). Here the witness sets are pages of **existing** edges, not candidate-edge repair sets. [Heraclitus's slack-aware quotas](https://github.com/eliottcassidy2000/math/blob/5803d93a46e6e55e97cb5b654ef0b0144f3c4854/research/heraclitus-erdos600-slack-aware-clone-coloring.md) are exact before projecting to pairs. The following alteration keeps them exact and gives a different sufficient stride.

Let G have n vertices and m edges, all with positive old book sizes w≤b. To increase the cap to B≥b, construct a hypergraph H of forbidden batches: for each old page set W of size w add its subsets of size B−w+1, if that size is at most w. Duplicate sets can be removed, as can supersets of other forbidden sets. An H-independent selected set can be doubled while keeping cap B; every new edge is still in at least one triangle. Let d_j(v) count j-element forbidden sets containing v, and let k≤n be the order budget. Define
```
beta = max_v sum_{j≥1} [d_j(v)/j] · (k−1)_(j−1)/(n−1)_(j−1)
p = (k/n) max(0,1−beta),
```
where `(a)_r` is the falling factorial, and ratios of unattainable selection sizes are zero. There is a distribution of legal clone sets with **at most k selected vertices and exactly p marginal at every vertex**. Consequently, after padding unused clone places with isolated vertices, there is an exact order-(n+k) graph of cap B with at least m+ceil(2mp) edges.

Draw a uniform k-set J. Simultaneously, for each forbidden set contained in J choose one of its members uniformly and mark that member for deletion. Remove the union of marks. The remaining set S is legal, since every original violation was hit. Conditional on v initially belonging to J, an incident j-set causes a mark on v with probability (k−1)_(j−1)/(j(n−1)_(j−1)). Union bound gives survival probability at least p. Each vertex with larger unconditional marginal can independently be thinned down to p: downward closure retains legality. The usual edge gain is Σ_{v∈S} deg_G(v)+e_G(S), of which the formula only uses the first term, so padding never reduces it. Padding pays for order, not for lost clone-edge gains. The claim is not an equitable selection with exactly k actual clones.

At old cap 4 and new cap 5, the only constraints are pairs from four-page books and **triples** from three-page books. Thus the penalty is at most
```
(1/2) max_v d_2(v)·(k−1)/(n−1)
 + (1/3) max_v d_3(v)·(k−1)(k−2)/((n−1)(n−2)).
```
When the pair layer is empty, the triple penalty is quadratic in the sampling fraction. In particular a bounded loss is certified for k on the scale n/sqrt(Δ_3), not merely n/Δ_3 from a worst-degree pair test. More generally homogeneous j-set constraints cost order Δ_j (k/n)^(j−1). These are finite input-sensitive bounds, not an assertion that extremal hosts have small pair or triple layers.

One can replace the factor 1/j by a chosen deletion receipt alpha_(E,v) on every forbidden set E, with nonnegative receipts summing to one on E. The same proof then gives beta as the maximum weighted load over vertices, and its exact optimum is the maximum induced receipt density

    max over nonempty U⊆V of (sum_{E⊆U} c_E)/|U|,

where c_E=(k−1)_(|E|−1)/(n−1)_(|E|−1). Necessity follows by summing loads over U. Sufficiency follows by max-flow: source-to-forbidden-set capacity c_E, forbidden-set-to-member edges unbounded, and each vertex-to-sink capacity beta. A finite cut that retains a forbidden-set node on the source side must retain all its vertices. Thus the displayed density is exactly the largest obstruction. This is an optimal assignment of the receipts for this union bound, not a characterization of the true optimal clone distribution. Equality of the surviving one-vertex marginals is exact after thinning even when the original host is very asymmetric. This is an order-shift result only: it does not pay back the added sites or solve either same-order limit in #600.

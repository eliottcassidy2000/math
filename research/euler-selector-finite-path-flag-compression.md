# The full-depth parallel-path supremum is independent of the residue field

Fix N terminal paths, with a positive price for each path fixed across the read layers. Allow arbitrary depth, charging every consecutive layer with that same price. Then the supremum of the common/separate selector ratio is the same for **every residue field of size at least two**. Moreover it has an exact finite optimization description: a finite list of refining partition flags on N labels, each with at most N−1 informative partitions, and a linear program in the layer durations for each flag and fixed path price vector. This is not a value for that optimum; it reduces the remaining upper-bound problem without throwing away intermediate charged layers.

## Collapse run lengths, not path labels

After collapsing each path to its total and its least edge price, a read level partitions the N named paths by equal residues. Partitions refine as precision increases. A common optimum may choose one named path: each residue value not matching any path after some level may instead finish by following a path it matched up to then, which cannot increase the cost. A partition with a single class costs zero for both choices; discard it. Every strict remaining refinement increases the number of classes, so the list of distinct nontrivial partitions has length d≤N−1. Repeated partitions have identical independent loss and identical loss for each named path, so record just their durations.

For fixed positive prices w_i of total W and fixed flag P_1,...,P_d, let A_j be the largest class mass at stage j and let M_ij be the mass of the class containing path i. Put a_j=W−A_j>0. Normalize the independent loss to 1 by rescaling the durations. Optimize

    maximize z, subject to
      sum_j a_j t_j = 1,    t_j ≥ 0,
      z ≤ sum_j (W−M_ij)t_j for every named path i.

The optimal z is exactly the highest ratio of this flag over real durations. This LP handles overlapping leaders without treating them as independent records. It also gives computably certified bounds for a fixed price vector by enumerating partition flags. The remaining optimization over prices is not, in general, the same LP.

## A binary simulation with no free layers

Every actual residue tower gives one such flag and therefore is bounded by that flag's program. Conversely take any flag and real duration vector; omit zero-duration stages from the specification if desired. At each prescribed refinement assign its child classes distinct finite binary codewords of a common length at most ceil(log₂ N), using the same number of code digits for each parent at that refinement. Over a larger field one may use the same two symbols. This permits a bounded number of extra intermediate levels. After each refinement, append the same zero digit to all the paths for floor(L t_j) layers; this repeats the partition without merging its distinct classes. Initial splitting uses the same coding procedure. The entire flag is realized by integral residues; even the extra intermediate layers are charged the full original prices.

The ideal independent loss is L and the ideal common loss is Lz; truncating the durations and restoring the code levels changes each minimum by O_N(W), uniformly in L, since each path's loss per layer is between 0 and W and there are O_N(1) added or rounded layers. Thus the ratios converge to z. This works unchanged if some stages of the LP have zero duration: there is no need to realize zero prices, only a vanishing fraction of the depth for the code levels. Taking the supremum over flags and prices proves the field-independence assertion.

This abstracts the [binary separation-block construction](https://github.com/eliottcassidy2000/math/blob/1aa4fdeb6661e41435f30796e811a9e3f5ce6836/research/euler-selector-binary-deep-bundle-lower-bound.md) to every leader arrangement. It does not claim that the supremum is attained at finite depth, or that arbitrary hosts admit the same flag reduction. It is a finite selector comparison, not integral descent.

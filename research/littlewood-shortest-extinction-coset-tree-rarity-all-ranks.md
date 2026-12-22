# Uniform rarity of recursive coset trees at growing 2-rank

The [exact coset-tree classification](https://github.com/eliottcassidy2000/math/blob/8c00d1558a909fb8e0d317a1a8f7e1dccf1d6c0e/research/littlewood-shortest-extinction-coset-tree-classification.md) and [single order-four shore-run count](https://github.com/eliottcassidy2000/math/blob/23e540572ce3d2841d12f9c809b965de3a08f8a5/research/cauchy-gilbreath-abelian-two-group-single-order-four-run-census.md) show a large gap between tree listings and shortest single-forbidden words. The gap generalizes to all heights.

Let G be a finite abelian 2-group of size N=2^k, h=|G[2]|=2^r, and C(G),R(G) count all shortest words and those in the recursively sliced coset family. Then

    C(G) ≥ C(G/G[2]) (h!)^(N/h)/h
    R(G) ≤ E_k = product_(j=1)^k [2^(j−1)(2^j−1)]^(2^(k−j)) < 8^N
    R(G)/C(G) ≤ h(8e/h)^N.

As rank r→∞, log(R/C) ≤ −Nr log 2+O(N) uniformly at arbitrary exponents. For C4×C2^m, h=N/2 recovers the N log N entropy-gap order without the special run formula.

Lower bound: choose a shortest Hamilton listing of G/G[2], starting at zero. Replace each quotient point by the entire physical coset in any order, except the first coset begins at zero. Steps inside a coset double to zero. Across cosets the previous visited set is a union of complete cosets, and its translation stabilizer is the inverse image of the quotient stabilizer, so the doubled-step criterion holds. Distinct quotient listings and internal permutations give distinct words. The first coset has (h−1)! possible permutations and the subsequent ones h!. For the trivial quotient take C(trivial)=1.

Upper bound: the number of index-two subgroups of a group of order 2^k is 2^r−1≤2^k−1, and every such subgroup has order 2^(k−1). Induct in the tree recurrence to get R(G) ≤ E_k=R(C2^k), E_k=2^(k−1)(2^k−1)E_(k−1)^2. The product follows. Its log divided by N is less than log 2 times sum_(j≥1)(2j−1)/2^j=3 log 2. The exact limiting normalized log for elementary abelian groups is 3 log 2 + sum_(j≥1)2^(−j)log(1−2^(−j)), strictly smaller. Finally h!≥(h/e)^h gives the stated ratio. This is not a formula for C(G) at fixed small rank.

## Archive mechanisms

* [March S176 tournament coset factorial hierarchy](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/04-computation/coset_spaces_s176.py) investigates factorial families through orbit and coset levels. Here the physical 2-torsion coset factorial dominates the lower count, rather than a flag.
* [August harmonic binary tree addresses](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/07-reflections/harmonic-subsets-tree-level-counts-address-and-tetrahedral-boundary-codex-20260816.md) separates level counts from exact address weights; here powers 2^(k−j) give the physical node count charged the precise subgroup-choice factor at every tree depth.
* [December XOR protected-layer entropy hierarchy](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/05-knowledge/results/riemann_hamilton_xor_visibility_entropy_hierarchy_20261210.md) distinguishes leading entropy and conditional observer cost. Here the extra tree constraint loses at least N log h−O(N) in natural-log units even when a quotient shortest listing still exists.

Abstract group signed-walk model only; no general prime-gap lifting consequence.

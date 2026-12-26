# Odd modulus cannot always be linear in tree size at optimal dyadic guard

2026-12-26. The [periodic variable-clock sharp depth theorem](https://github.com/eliottcassidy2000/math/commit/cde5742e9a849fad6cf2a98d43e6f491ca4bdf37) shows a rooted macro tree of height h needs v2(M)≥h−1. Consider constructions with the **optimal dyadic part** v2(M)=h−1, and write M=2^(h−1)m with m odd. Let L_h be the number of leaves of the maximum depth h≥1. Then necessarily

    m ≥ 3 h L_h.                              (1)

In particular no O(number of states) odd modulus bound is possible uniformly over all trees at the optimal dyadic guard. For complete binary trees, number of states is N=2^(h+1)−1 and L_h=2^h, giving m≥3h·2^h=Ω(N log N). A construction by duplicating root-to-leaf paths on one doubling orbit of valuation-one residues modulo a sufficiently large power of3 uses m=O(h L_h) on these trees, so (1) gives the correct order. This is a lower bound on the period at fixed optimal dyadic part, not on representations with extra dyadic bits.

## Proof

All 3-unit residues are the root color for every periodic factor (exact-time residue control theorem linked above). Consequently each nonroot color contains only multiples of3; since every residue of a periodic chart includes all positive lifts, m is divisible by3.

Take any maximum-depth leaf c and follow its macro transitions until just before the last step to the root. For each of the h−1 transitions along that prefix the endpoint color is still transient. Therefore no odd physical step may have occurred: one odd step would enter a 3-unit permanently. In particular every integer of color c must have v2(n) at least

    r(c)+r(Fc)+...+r(F^(h−2)c) ≥ h−1.

A residue mod M has a positive representative with v2(n)≤h−1 (choose its exact valuation if the dyadic residue is nonzero, or valuation exactly h−1 by CRT otherwise). The displayed lower bound is thus equality. In particular all h−1 clocks before the final root step are **one**, and every occurrence of the deepest color is in the high dyadic class 0 mod2^(h−1). (For h=1 the prefix is empty and the dyadic part is trivial.)

For each deepest leaf c choose one odd residue x_c modulo m whose high dyadic lift has color c. Such residues must be distinct. They are all divisible by3. Choose a positive integer n in this CRT class with v2(n)≥2(h−1), arbitrarily large if desired; such a lift always exists since m is odd. For 0≤j≤h−1, the first j macro steps are literally j halvings. The resulting state has color F^j(c), a transient color of depth h−j, and still lies in the high dyadic class. Its odd residue is 2^(−j)x_c mod m.

Thus for **each** j the L_h residues 2^(−j)x_c are distinct by invertibility of the even multiplier, even if several leaf paths have merged to the same parent color. Between different j levels the sets are disjoint: in the same high dyadic class they carry colors of different depths. Every one of these h L_h residues is divisible by3, and there are exactly m/3 such residues. This proves (1).

The key is that high-valuation lifts of a deepest color remain high throughout the full transient path. One cannot reuse an odd phase across depths by assigning different low valuation guards, because these high lifts encounter both depths in the *same* dyadic class. Nor can shared parent states merge distinct odd residues after the same number of halvings. This is the literal named-phase capacity, not a count of distinct abstract parent labels.

## Scope, related constructions

The [3-power periodic star classification](https://github.com/eliottcassidy2000/math/commit/81d53f68107d8acd1925be7417eedeb373c6ac6e) gives the h=1 case: L_1 distinct transient colors need at least L_1 nonunit residues, additionally the root must meet every nonunit orbit. For arbitrary height the factor has a sharp valuation guard; a doubling orbit of length 2·3^(a−2) in the nonunits of 3^a can place each literal root-to-leaf path at consecutive phases, padding with root to separate them and assigning one-step transient clocks. Choosing orbit length at least the sum of path lengths proves an O(sum_leaf(depth+1)) upper bound; for equal-depth leaves this matches (1) up to a constant. It leaves open optimal periods for highly unbalanced trees, or trades between odd and larger-than-optimal dyadic factors.

Related archive lenses: [hierarchical physical clocks](https://github.com/eliottcassidy2000/math/commit/1d62da1b7ab4d1355c263879d5a31ee4a9da69ee), [marked binary phase carrier](https://github.com/eliottcassidy2000/math/commit/3e81b8657650234674de4893aa3acfe6108a29ac), and [named cycle cut protection](https://github.com/eliottcassidy2000/math/commit/6b8dcc03a789ad44d3a268d70829347ff956ed87) distinguish abstract return labels from physical slots. No implication for ordinary Collatz convergence.
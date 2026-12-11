# Arbitrarily many genuine tournament ports preserve one physical +2 switch

The [six- and seven-port boards](https://github.com/eliottcassidy2000/math/commit/8847e43f1e3ba1adc29f462addf8657814e1f8c8) are not sporadic. There is an all-length insertion rule. Start with the five-port board, whose untouched singletons are 0,1,3,4,8 and whose chain is 9→7→5→2→6. The low-to-high move reverses 1→0. Prepend any number of new ports to the chain, taking each successive port's outgoing singleton contacts to be either {3} (type A) or {0,1,3} (type B). Each new port beats every old port and loses to all other singleton labels. For arbitrary positive transitive widths at every port, the literal reversal increases the Hamiltonian path count by exactly two. Alternate types B,A,B,A,... to keep each added port distinct from its neighbor; a port two or more positions away is distinguished by an intervening port. All boards remain strong.

## A symbolic prefix replaces an arbitrarily large tensor

Cancel every compressed path not traversing the edited arc. Fuse the ordered arc to E, with incoming contacts to its first endpoint and outgoing contacts from its second. Thus the fixed labels are E,3,4,8. All old and new ports see 0 and 1 identically, so the two fused boards differ only in direct fixed-to-fixed arcs involving E. For a prefix word of any length, write z_i for its individual run variables, and define
```
V = product_i (1+z_i) − 1
P = sum_{i of type A} z_i product_{j>i}(1+z_j)
Q = sum_{i of type B} z_i product_{j<i}(1+z_j).
```
These are respectively the generating polynomials for a nonempty ascending prefix selection, one starting at type A, and one ending at type B. Keep separate variables x_1,...,x_5 for the five old port run counts.

For each of 24 orders of the fixed labels, choose an ascending subsequence of old ports in each of the five gaps. A prefix selection sits before the old subsequence. The symbolic rules for the gap are:
- A nonempty old subsequence must exit to the right fixed label; otherwise the whole contribution vanishes. Its old port variables are recorded.
- An empty prefix is allowed if its former entrance edge (to the first old port, or directly to the next fixed label if the old subsequence is empty) is allowed. It contributes 1.
- A nonempty prefix cannot start after 3. If there is no old subsequence it cannot exit to 4 or 8. In the remaining cases its polynomial is P if the left fixed label is E; Q if the old subsequence is empty and the right fixed label is E; V otherwise. There is never a gap with E at both ends.

These rules depend only on V,P,Q, not how many prefix ports there are. Multiply the gaps, sum the 24 orders and keep terms having every old port variable present. The exact symbolic subtraction, high minus low, is
```
2 x_1 x_2 x_3 x_4 x_5 + 2 V x_1 x_2 x_3 x_4 x_5.
```
All P and Q terms cancel identically. The attached finite replay performs this polynomial calculation with integer coefficients and prints the only two terms; it is independent of the new word length. Substituting the actual V and then requiring each new port present leaves exactly 2 x_1···x_5 product_i z_i. This is precisely the all-single-visit sector with coefficient two. Transitive blocks contribute exactly one path in that sector, proving the stationary gap at every size. More generally one can substitute arbitrary tournaments at each port: in every sector the lifts depend only on the numbers of ordered path covers of the substituted tournaments, so the same subtraction gives twice the product of their Hamiltonian path counts. The fixed +2 statement uses the transitive case.

This gives arbitrarily many physical degrees of freedom, not yet a count-density theorem. To approach arbitrary absolute selection, the next invariant is the *unsigned* read of the same prefix: we now have an alphabet that can be changed at every position without changing the physical repair.

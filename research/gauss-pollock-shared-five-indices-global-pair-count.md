# Global Pollock target pairs with the same five indices

The [joint congruence obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/011696a6e7c43062dbfad014c68a0b0074445767/concepts/pollock-local-vs-global/shared-fifth-index-joint-target-fibers.md) distinguishes joint coverage from separate coverage. For actual positive targets up to X, the number of joint pairs supplied by the 1:3 quartet plus one singleton is X^(4/3+o(1)): at least a constant times X^(4/3−e) for each e>0, and O(X^(4/3)/√log X).

Let T and O denote the tetrahedral and octahedral totals. Their difference h=O−4T is the sum of the five shifted indices. With center a, singleton s=h−8a and quartet norm Q, one has

    6T = 56a³−8a+6aQ+s³−s.

Consequently a divides 6T−h³+h. This integer is the sum of the five cubes minus the cube of their sum, so it is strictly negative and its absolute value is O(X). The divisor bound gives O_e(X^e) possible centers for each pair. Given the center, h recovers s and T recovers Q. This counts marked triples (a,s,Q), not angular allocations.

For the lower bound use all centers a in [A,2A], singletons s in [9a,10a], and positive Eisenstein norms Q/4≤a²/16. As in [the five-term count](gauss-pollock-five-distinct-values-near-linear-count.md), rotate off both axes to obtain distinct quartet indices at least 2. The singleton exceeds all of them, and Bernays gives at least order A²/√log A norm choices per center. The marked count is at least order A⁴/√log A with both totals O(A³). Divide by the multiplicity bound and absorb the logarithm into e.

For the upper bound a,s=O(X^(1/3)) and Q<28a². Bernays gives O(X^(2/3)/√log X) positive norm choices per center by applying it at the common global upper limit. Zero norms add at most O(X^(2/3)) if allowed. This is a two-coordinate count inside one chart, not a coverage claim for either coordinate.

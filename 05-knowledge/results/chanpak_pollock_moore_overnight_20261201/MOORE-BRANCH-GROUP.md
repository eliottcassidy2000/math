# Sharper symmetry bound on the conditional 14-branch affine chart

For the [affine incidence chart](MOORE-AFFINE.md), consider automorphisms acting by the same branch permutation on points and lines. The branch image has order in
\[
 \{1,2,3,6,7,21\}.
\]
This refers only to the restricted exact-converse incidence design. It does not rule out any full degree-57 Moore graph without those hypotheses.

The kernel is the common slot translations of order 13. The common affine slope therefore defines a homomorphism from the branch image to \(\mathbb F_{13}^{\times}\). The [prime-order exclusions and fixed-point tests](MOORE-PRIME-SYMMETRY.md) give these three Sylow bounds:

* Every order-2 permutation acts without fixed branches and with slope 1. A 2-subgroup must act freely: a nontrivial stabilizer contains some involution. Its order divides 14, hence is at most 2.
* Every order-3 permutation has nontrivial slope (and exactly two fixed branches). The slope map is injective on a 3-subgroup: a nontrivial kernel would contain an order-3 element. Thus a 3-subgroup has order at most 3.
* Every order-7 permutation acts without fixed branches and with slope 1. As at 2, a 7-subgroup acts freely and has order at most 7.

The group thus has order dividing 42. If both 2 and 7 divide its order, the Sylow-7 group is normal (its number divides 6 and is 1 mod 7). Together with an involution it generates a subgroup of order 14, cyclic or dihedral. In the cyclic case the generator must act as one 14-cycle: if its 7-primary and 2-primary powers are fixed-point-free, every cycle length is divisible by 7 and by 2. This case was excluded in the [first affine note](MOORE-AFFINE.md).

In the dihedral case, lifts of the order-7 and order-2 generators can be chosen of their exact respective orders by changing the global translation. Both then have slope 1. Their relation \(srs^{-1}=r^{-1}\) holds also on slots: any discrepancy is a common translation commuting with \(r\), and taking seventh powers forces that translation to vanish. These lifts give a dihedral action on the chart. Its branch action is regular, since every nontrivial rotation or reflection has no fixed branch. Choose point and line origins by transporting the origins of a reference branch under these lifts. The coefficients then have the form \(b_{ij}=f(i^{-1}j)\) on the group of order 14.

For \(d\ne1\) the 12 differences \(f(k)-f(d^{-1}k)\), \(k\notin\{1,d\}\), must be distinct. The replay treats each collision as a homogeneous linear relation to avoid. Normalize one value to zero by an additive shift; at the first remaining nonzero coordinate normalize to one by scaling. (The wholly zero function already fails.) This exhausts all possibilities: it visits 24,428 nodes and finds no dihedral table. Thus 2 and 7 cannot both divide the order. The surviving sizes are only necessary possibilities, not claims that any given size occurs.

Run **node affine-dihedral-replay.js**.

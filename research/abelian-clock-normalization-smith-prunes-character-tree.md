# The normalization Smith stages recover the whole abelian clock

The [largest all-prime order](https://github.com/eliottcassidy2000/math/blob/f9d1ff3a6bfeada3c01bea813996414216ea252a/research/finite-abelian-clock-largest-all-prime-order-character-tree.md) and [concurrent characteristic-path proof](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f3f77e3d981a2a6bf350ce979349d78f48abf6fa/sources/abelian-clocks-maximal-frobenius-order-cyclic-character-paths.md) show that the total normalization index knows only |G|. Its Smith stages are strictly stronger. If T_p is the p-primary part of Ω/M, and G=P×H with P its p-primary factor, then for every a≥0,
```
log_p |p^a T_p| = |H| (|p^a P|−1)/(p−1).
```
In particular the number of cyclic factors of T_p with exponent at least a+1 equals |H| (|p^aP|−|p^(a+1)P|)/(p−1). From the total rank |G| and the normalization quotient, these stages recover the invariant factors of G at every prime. This is the Smith profile of normalization modulo the maximal compatible order, not that of the maximal order modulo the original group ring.

## One p-colon prunes the leaves

Work over one unramified coefficient ring W. Keep the cyclic-character tree, the root-to-leaf order condition, and the factor at level j with its top kernel I_j=(ζ_(p^j)^(p^(j−1))−1). Write R_j=W[T]/(T^(p^j)−1). A path prefix in R_(j−1) determines the allowed top residue via a well-defined map
```
R_(j−1) / p R_(j−1)  →  O_(K_j) / I_j.
```
It is an isomorphism: in residue characteristic p both sides are (W/p)[T]/((T−1)^(p^(j−1))). On the right this is the reduction of the local cyclotomic polynomial, with the additional relation T^(p^(j−1))−1 cutting down exactly to that length. Equivalently evaluate any polynomial representative of the prefix at ζ_(p^j), taking the residue modulo I_j.

Now let x be any normalized tuple. If px lies in the maximal order, then at each nonroot node j its top coordinate p x_j is zero modulo I_j (the ideal contains p). Hence its prefix p x|_(ancestors) is zero in R_(j−1)/p R_(j−1), which is exactly the **unscaled** prefix condition x|_(ancestors)∈R_(j−1). Conversely that unscaled condition at every node gives all the top residue equations for px. Therefore (M:p) consists precisely of tuples obeying the order on the tree with its leaves removed, arbitrary on the removed leaves. Iterating prunes a times. The quotient Ω/(M:p^a) is canonically isomorphic as an additive group to p^a(Ω/M).

After a prunings the retained nonroot nodes are exactly the cyclic subgroups of p^a of the p-primary dual group. In one direction, a node retained by a means it has a descendant of a extra levels, hence its generator is p^a of a higher generator. Conversely any generator x in p^a P^dual has a lift y with p^a y=x, and then y has precisely a extra levels of order because x is nontrivial. The rooted order on this pruned tree has index exponent (|p^a P|−1)/(p−1) per unramified degree by the original cyclic-node index sum. Summing those degrees yields |H|. The group type follows by the standard count of parts of each depth in the partition into p-power factors.

At the shared index 3²⁸·7⁹, the two 63-clocks give different 3-Smith records:
```
C_63:              (Z/3)^14 × (Z/9)^7
C_7 × C_3 × C_3:   (Z/3)^28.
```
This recognizes the marked 63→21→7 versus 63→7 collapse without the arrow matrix. It is an exact finite integral comparator, not a canonical global shtuka height or a cohomology theory.

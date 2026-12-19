# Exact two-active-degree deletion budget for even Smith denominator

This is the complementary even case of the [odd-denominator exact deletion result](https://github.com/eliottcassidy2000/math/blob/999df8b47d7f611a5d676bbbe1e9e1bbb38f7af0/research/erdos-smith-two-degree-uniform-residue-deletion-cost.md). Use the same all-but-one comparison model, unit common numerator modulo the exact denominator D, and original channel masses >D on the cleared comparison grid. Start from the complete pair graph in every degree. Take D=2g. At width k≥3, an integral repair at the old price using at most two active degrees is possible exactly when D divides k. Write k=Dm and define b0=(g−1)m, b1=gm. The exact number of named degree-pair deletions is
```
b0(k−b0−1) + b1(k−b1−1) − (g−1) binom(2m,2) − binom(m,2).
```
Equivalently the formula is **binom((D−1)m,2)**. For example this is 3 at (D,k)=(4,4), 10 at (6,6), and 21 at (8,8). The theorem concerns pair masks in the comparison LP, not integer starts.

## Two parity classes, instead of one residue orbit

In each active degree the real adjustments u_i are integers once the channel solution is integral. The retained graph must have a fractional perfect matching to preserve the old value, and edges of positive matching weight are tight. Hence the multiset of adjustments is symmetric under sign: each nonzero magnitude occurs equally often on both sides, and the zero vertices cannot have cardinality one. These are also sufficient to realize a price-preserving pair graph, by pairing opposite entries and using an ordinary matching or one half-weight triangle and a matching on the zeros. A negative-sum pair is forced to be deleted; no other deletion is needed.

The two rows sum coordinatewise to a fixed unit c modulo D, by inversion of the all-but-one matrix. Their sign symmetries make the first row's multiplicity invariant under both reflections z↦−z and z↦2c−z. Since c is odd and coprime to D, the orbits are exactly the two parity classes. Write h0,h1 for their per-residue multiplicities in the first row, so h0+h1=2m. The second row swaps those multiplicities. The self-opposite residue D/2 forces even multiplicity in whichever class it belongs to; applying that observation to both rows makes both h0,h1 even. Necessity of D|k follows independently by summing the site congruences (the row sums vanish).

## Exact pricing and the endpoint optimum

Fix a row. Let h be its multiplicity at residue zero, and first leave all h entries of that residue literally zero. With b=(k−h)/2 negative entries, the number of negative pairs is
```
binom(b,2) + b h + binom(b,2) − sum_G binom(n_G,2)
= b(k−b−1) − sum_G binom(n_G,2).
```
Here G runs over the nonzero unordered residue pairs {z,−z}, including the singleton D/2, and n_G counts positive entries in the group. The final term follows because a pair of unequal positive magnitudes yields exactly one negative-sum mixed-sign pair, and different residue groups cannot use the same magnitude. Centered representatives make all magnitudes within each group equal, attaining the formula. The residue D/2 uses equal counts at +D/2 and −D/2.

Allowing z positive multiples of D instead of leaving all zero-residue entries at zero means also taking z negative multiples. This creates at least bz further unequal positive-magnitude pairs. Including the altered negative-negative and negative-zero counts, the increase is at least z(h−1/2)−3z²/2≥0, since z≤h/2 and h is even. Thus literal zeros are optimal.

Now sum the two exact row formulas over h=h0 and h=h1. The b(k−b−1) terms are concave quadratics of h0; each subtracted binomial term also gives a concave quadratic because its count is a linear function of h0. The minimum over h0+h1=2m is therefore at an endpoint. Take the first row entirely even residues and the second entirely odd (or vice versa), choosing the second row's residue sitewise as c minus the first. In the D/2 residue split signs equally; this is independent in the two rows because only the residue constraint couples them. The even row has 2m zeros, the odd row none, and across both rows there are g−1 ordinary groups of positive size 2m and one self-opposite group of size m. This gives the displayed formula. The adjustments have absolute value at most D/2, and the inverse all-but-one formula changes each channel by at most D/2+1; the original margin ensures positivity. For D=2 the zero row can be inactive, and the formula is binom(k/2,2).

Connections: the [degree-specific erasure atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/145c4910e5e39bc38022a143748eb2ecf8cc8f0b/abstract-concepts/erdos-smith-denominator-degree-specific-pair-erasure.md) supplies the mass conservation, the [clock/cokernel distinction](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/period-vs-cokernel) keeps the two residue orbits separate, and the [marked lattice](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/marked-integral-lattice) keeps the physical deletions separate from the denominator.

At minimum width k=D this reduces to (D−1)(D−2)/2, independently obtained in the [minimum-width transfer proof](https://github.com/eliottcassidy2000/math/blob/94bd105ebe221d807a5f28d3fc1f61fcfbe6cbb3/research/erdos935-smith-repair-fewest-affected-comparison-degrees.md). The [two-bank residue classification](https://github.com/eliottcassidy2000/math/blob/4f84c2b31937aaebdffbe934a969f968cfd52ee1/research/erdos-smith-two-bank-residue-fingerprints.md) independently identifies the parity pattern at that width; here the objective comparison covers all multiples of D.

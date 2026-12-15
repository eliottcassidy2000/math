# Exact ternary orientation shells of four-distinct Berggren ports

Combine the [orientation quartic](https://github.com/eliottcassidy2000/math/blob/4579a7f97cdd9c83a48fef912de78f41611bbbd4/research/berggren-parent-orientation-elliptic-curve-and-crt-count.md) with the [named collision discs](https://github.com/eliottcassidy2000/math/blob/e256288fef3731022be6c73b8bc0901087aa7f02/research/berggren-prime-power-exact-named-collision-partitions.md). No parent gives four distinct ports modulo 3. At depth k≥4, however, the following is an exact refinement of the separation count, including the normalized sign of the orientation valuation.

Use the homogeneous quartic H(m,n)=−3m⁴+16m³n−30m²n²+32mn³−27n⁴ on the projective 3-adic parent. When j=v₃(H)<k, record the leading unit H/3^j mod 3, called + or −. Scaling a primitive projective representative multiplies H by a fourth power and does not change this mark. For each 1≤j<k, among parents whose four ports are distinct at depth k, the counts are
```
leading unit + : 4·3^(k−j−1);
leading unit − : 4·3^(k−j−1) − [j=1]·2·3^floor(k/2) − [j=3]·2.
```
Exactly **four** additional good charts have H≡0 modulo 3^k and do not yet give a leading unit. With a unit visible, the orientation lift splits over Q₃ exactly when j is even and the unit is +. Hence the number of separated charts already certified split at depth k≥4 is
```
  sum_(2≤j<k, j even) 4·3^(k−j−1).
```
In the limit over the uniformly sampled compatible projective charts, the split proportion among separated charts approaches **1/8**. The fixed-depth uniformity for long actual Berggren words is supplied by the [prime-power mixing theorem](https://github.com/eliottcassidy2000/math/blob/9891eb24e468b0fe3409811ab2de65eb3a561474/research/berggren-four-port-prime-power-collision-depths.md); the proportion makes no statement about a prescribed single spine.

## Proof

Modulo 3 the homogeneous form is m³n−mn³. It has exactly the four projective zeros 0,1,−1,∞, all simple. In the affine or reciprocal unit chart, H is a local coordinate on each residue disc by simple Hensel lifting. Therefore every nonzero target of valuation j at depth k has exactly one preimage in each of the four discs. Before removing the collision classes there are 4·3^(k−j−1) for each sign, and four zero readings.

The collision branches remove just the balls about 1 and ∞ of depth ceil(k/2), and the individual classes 0 and −1 at depth k. At 1 and ∞ the homogeneous value is respectively −12 and −3, with valuation one and leading unit −. Their collision balls have depth at least two, so both retain this valuation and unit throughout. At 0 and −1 the values are −27 and −108, with valuation three and leading unit −. Since k≥4 these signs are stable too. Hence all removals lie in the two indicated negative shells, and leave the four actual orientation roots available. Summing the positive even shells over all j and dividing by 4·3^(k−1) gives in the limit Σ_(h≥1)3^(−2h)=1/8; the fraction of collision classes tends to zero.

For example mod 81 there are 12 positive-unit even-valuation charts, 12 negative-unit even-valuation charts, 40 positive-unit odd-valuation charts, 20 negative-unit odd-valuation charts, and four still undetermined. This counts the normalized orientation lift of the actual parent, not Frobenius classes of the possibly ramified quartic over its cross-ratio value.

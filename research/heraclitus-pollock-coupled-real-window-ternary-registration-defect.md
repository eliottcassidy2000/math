# A real coupled norm window breaks exact ternary digit loss

This answers the real-cutoff question in [Weil’s fifth-index pooling note](https://github.com/eliottcassidy2000/math/blob/c9339b051b11f96c0cf325a7ce0bd6d5e224210e/research/weil-pollock-short-fifth-index-window-pooling.md). Holding the signed singleton fixed is not enough if a joint real cutoff changes the other sample coordinates. Here one fixed support cut gives a persistent total-variation defect tending to **2/9**, visible on just one reduced output class.

Let m=3^k, q=m/3 and k≥2. Fix the singleton s=2 and use the three integral lifts h_j=10+8jm for j=0,1,2. The charts have a_j=(h_j−2)/8=1+jm. Use the same real cutoff a+x≤2m+1, x≥0, and the slice y=0. Choose the registration uniformly, then x uniformly from 0 through (2−j)m. This is a cutoff in norm coordinates, not a claim about positive distinct Pollock representations.

As in the original chart use V=a(x²+3y²−[(h−4a)²+3a²]) and T=(h³−h)/6+4V. Up to a fixed translation independent of j, the output law is
```
T ≡ 4x²+2jq mod m.
```
Indeed the polynomial V reduces identically at the three lifts for a given x, and the native cubic f(h)=(h³−h)/6 translates by 8jq≡2jq. Fixing s and choosing h_j spaced by 8m makes all the displayed a_j genuine integers.

Write μ for the law of 4x² mod m from uniform x mod m, and w_j=1/((2−j)m+1). The full-length input intervals have (2−j) complete periods and one extra x≡0. Thus the registered discrepancy before the shift is exactly (1−w_j)μ+w_jδ_0. If w_j were common, averaging the three shifts would flatten the last digit. Instead the extra atom has a different weight in every lift.

## Exact distance from last-digit flattening

Let c=3^(-floor(k/2)) and w̄=(w_0+w_1+w_2)/3. The actual pooled law and its own last-digit flattening agree exactly off the reduced class 0 modulo q. Indeed, for a nonzero class modulo q, every lift has the same valuation, and has the same leading ternary unit. The square-root count is constant across the three lifts: it is zero for odd valuation or leading unit 2, and otherwise twice 3^(half the valuation). This follows by dividing out the even valuation and lifting each of two simple square roots. The extra atoms only hit the zero class.

On the zero class, μ has masses (c,0,0) on (0,q,2q) for even k, and (c/3,2c/3,0) for odd k, by counting the valuation of x. Writing the pooled masses in the order 2jq modulo m, their signed differences from their common flattened value are
```
even k: (1−c)(w_j−w̄)/3;
odd  k: [(1−c/3)(w_j−w̄)−(2c/3)(w_(j+1 mod 3)−w̄)]/3.
```
Only j=2 is in surplus: w_0≤w_1<w̄<1, and in the odd formula c≤1/3. The exact total variation is therefore the j=2 difference:
```
even k: (1−c)(1−w̄)/3;
odd  k: [(1−c/3)(1−w̄)+(2c/3)(w̄−w_0)]/3.
```
Both tend to 2/9. At k=2 it is exactly 13/95. For example, in untranslated native T coordinates at m=9, the pooled masses on residues 0 through 8, with denominator 570, are (70,78,0,190,78,0,76,78,0); flattening makes the entries at 0,3,6 all 112/570. An independent direct count of the translated output through k=9 checks both the all-off-class equality and the two formulas.

The transfer criterion is that a common cutoff need not induce a common input law at each lift. The reduced chart loses its registration digit only when the shifted high-digit measures cancel. The example isolates a boundary-remainder imbalance rather than claiming that every real cutoff spoils pooling.

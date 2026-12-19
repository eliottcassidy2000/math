# How rare is a maximal two-gap transfer in a freely signed triangle?

Extend the [sharp adjacent amplification](https://github.com/eliottcassidy2000/math/blob/2303292d4f55b43047dc73cac873c7eba18141e2/research/gilbreath-sharp-adjacent-transfer-binomial-amplification.md) by allowing any two positions i<j among n+1 top heights. Holding the strict signs fixed, a transfer h from j to i changes the apex by h(w_i−w_j), of magnitude at most |h|(binom(n,i)+binom(n,j)). The bound is attained in some strict signed chamber for every pair, and among freely independent fair signs the exact fraction of chambers attaining it is
```
2^(-(U−n−Δ+1+1_{Δ>1})),
Δ = j−i,
U = (i+1)(n−i+1)+(j+1)(n−j+1)−2−(i+1)(n−j+1).
```
For adjacent sites this simplifies to **2^(1−(i+1)(n−i))**.

By the [one-coefficient extremal result](https://github.com/eliottcassidy2000/math/blob/599f88df34ecd76e72c553ea0d4421953f5cb8a4/research/littlewood-gilbreath-signed-pascal-sharp-coefficient-probability.md), both magnitudes must be maximal, requiring signs flat per layer of each active path rectangle. The smaller-right/larger-left intersection has (i+1)(n−j+1) nodes, all comparison nodes. So the union has U comparison nodes. At comparison layer ℓ=0,…,n−1, the two active intervals intersect exactly if ℓ≤n−Δ. Intersecting layers have one common sign; disjoint layers have two independent signs. Thus there are n+Δ−1 free component signs out of U.

Maximal difference also requires that the two maximal coefficients have opposite signs. If Δ=1, every layer shares its sign and the two fixed path phases differ by one left step, so this condition is automatic. If Δ>1, a disjoint layer independently chooses the relative sign, so precisely half the surviving chambers give opposite coefficients. This proves the formula. For any such pattern the signed-lift construction gives a positive integral realization. Scaling it by a large positive integer makes every strict gap large enough that a fixed integer transfer stays in the same chamber. If h is even, all parity cells remain identical. Exhaustive enumeration of the 34 position pairs at depths 2 through 5 verified the fractions.

These are exact counts in a synthetic sign experiment. No independence for real prime-gap comparison signs, and no progress on the anchored prime-2 apex, is asserted.

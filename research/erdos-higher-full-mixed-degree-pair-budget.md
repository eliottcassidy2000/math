# Mixed-degree ramification tests give a stronger block budget

The [exact tame pair estimate](https://github.com/eliottcassidy2000/math/blob/a42e074ad3e0aef3ae036d5603ab33cab8b19f26/research/erdos-higher-full-exact-tame-pair-ramification-budget.md) allows a different divisor of the full threshold at each pair of sites. There is no need to select one degree for an entire block.

As an example, take a fixed-fraction 12-full block and mark three distinct sites. At the first allow only nonzero retained remainder 3 (mod 12), at the second only remainder 4, and at the third only remainder 1. Write their original named coefficients as A,B,C. Put F_d=log X/(log log X)^(2d−1). Then
```
ABC ≫ F_4^5 F_3^(29/2) = (log X)^(39/2)/(log log X)^(215/2).
```
This is a lower bound on the product of three named coefficients in the given support stratum, not on the discarded factor.

First work with A,B,C≤(log X)^K where K≥20 is fixed. At the first site the tame cubic budget is bounded, because 3 divides its allowed remainder, and the discarded cofactor is bounded. Compare it to each other site with d=3. Only the second site's tame exponent can pay for the first comparison, at rate 2/16=1/8 per log of coefficient; only the third site's can pay for the second, at rate 2/13. Hence B≫F_3^8 and C≫F_3^(13/2). At the second site the tame quartic budget is bounded since 4 divides its allowed remainder. Compare it to the first using d=4; the first site then pays alone at rate 3/15=1/5, so A≫F_4^5. Multiply. If any coefficient lies above (log X)^K, it alone supplies the claimed product. The bounds on individual sites in this argument are stated only in the polylogarithmic box, where the regulator estimate used in the pair result applies.

## General assembly rule

For each available test e=(i,j,d), put lambda_(i,d)=max_(s∈S_i)(d−gcd(d,s))/(r+s), taking zero for an empty support. In the polylogarithmic coefficient box the pair test is
```
lambda_(i,d) log A_i + lambda_(j,d) log A_j ≥ log F_d − O(1).
```
Choose finitely many nonnegative weights w_e. If at every site i the sum over its incident tests of w_e lambda_(i,d) is at most 1, then
```
∏ A_i ≫ ∏ F_d^(w_e).
```
This follows by adding the weighted inequalities and using log A_i≥0. For fixed weights take K greater than Σw_e and remove the box restriction for the product claim. At leading order in log log X, maximizing Σw_e is a fractional packing on the named pair-and-degree tests, with one capacity constraint per site. Finite linear-programming duality describes the best leading exponent obtainable from just these pair inequalities. The penalty exponent in log log X for one such packing is Σ(2d−1)w_e.

In the displayed example the three weights are 8, 13/2, and 5, each charged entirely to a different site. Comparing the first site to the third only in degree 3 would miss the quartic test forcing the first coefficient to grow. This assembly uses distinct power-divisibility views of the same marked block, not a new global height theorem.

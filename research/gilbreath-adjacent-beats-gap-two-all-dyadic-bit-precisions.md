# Adjacent beats gap two in the two-output Gilbreath bit budget at all precisions

At every dyadic depth N=2^k≥2 and every modulus 2^s with s≥2, starts {0,1} use strictly fewer shared correction **bits** than starts {0,2}. This is not a statement about distinct addresses; the [depth-256 counterexample for addresses](https://github.com/eliottcassidy2000/math/blob/3f5a2d48e40797df5a46269c712d52edc1b35f2b/research/gilbreath_narrow_scattered_address_layer_counterexample_20261215.md) saves 111 addresses with gap two but costs 769 more bits mod 256. This proof extends that comparison to all dyadic depths and all precisions. It does not compare all larger gaps or supply a prime-sign estimate.

For a Pascal row u let b_u(j)=v_2(binomial(u,j)). Define Q_u(z)=Σ_j z^bᵤ(j) and H_u(d,z)=Σ_(0≤j≤u−d) z^max(bᵤ(j),bᵤ(j+d)). The latter counts shared sites by the largest valuation of their two offset coefficients. Since separate one-output costs do not depend on displacement, the cost of gap two minus gap one is the bit-weighted sum of the coefficients of
`D_k(z)=Σ_(u<2^k)(H_u(1,z)−H_u(2,z))`.
Precisely its value at modulus 2^s is [z^(s−2)]D_k(z)/(1−z)^2.

## Both overlaps on the same rows

For row 2U+1 the neighboring even and odd offsets share b_U(j). For row 2U the even offset has value b_U(j), and each odd offset has value b_(U−1)(j)+1+v₂(U). The odd offset dominates both adjacent even offsets, since its valuation exceeds those by 1+v₂(U−j) and 1+v₂(j+1), respectively. Consequently:
```
H_(2U+1)(1) = Q_U + H_U(1)           H_(2U)(1) = 2 z^(1+v₂(U)) Q_(U−1)
H_(2U+1)(2) = 2 H_U(1)              H_(2U)(2) = H_U(1)+z^(1+v₂(U)) H_(U−1)(1)
```
Terms involving U−1 are zero for U=0. These use the same named rows, not independently chosen borrow profiles.

Put Q,H for the dyadic sums of Q_u,H_u(1), and W,V for their sums reweighted by z^v₂(u+1), excluding the final row. When increasing k, the recurrences are Q'=3Q+zW, H'=Q+H+2zW, W'=Q+3zW, V'=3zW+zV, and D'=Q−2H+2zW−zV. All start at k=0 with (Q,H,W,V)=(1,0,0,0). See the [dyadic stride transfer](https://github.com/eliottcassidy2000/math/blob/ee836894b0782891987757c657e82000b0842e16/research/weil_gilbreath_dyadic_stride_all_precision_borrow_transfer_20261215.md) and the [mod-8 two-output result](https://github.com/eliottcassidy2000/math/blob/2a5571ee0e7fd608e01d4039511fb3f1d307b395/research/gilbreath_mod8_two_output_carry_bank_exact_extremizers_20261215.md) for adjacent problems.

## The extra sum over precision restores coefficient positivity

With E=1−3(1+z)x+8zx², the recurrences give
```
sum D_k(z)x^k =
   x/((1−x)(1−zx))
 + zx²/((1−x)(1−zx)) · [1−2(1+z)x]/E .
```
Individual coefficients in z can be negative. But use
```
E = [1−2(1+z)x][1−(1+z)x]−2(1−z)^2x².
[1−2(1+z)x]/[(1−z)^2 E]
 = 1/[(1−z)^2(1−(1+z)x)] + 2x²/[(1−(1+z)x)E].
```
Every factor on the right has nonnegative coefficients: for 1/E also use E=(1−3x)(1−3zx)−zx² and expand geometrically in zx²/[(1−3x)(1−3zx)]. The first term in the series for D, divided by (1−z)^2, has strictly positive coefficient at every x^k z^(s−2), k≥1, s≥2. This proves the claim. At k=8,s=8 the exact gap is 769 bits despite the reversal in address count. The companion replay checks every precision regime through dyadic exponent 11, including the saturated tails.

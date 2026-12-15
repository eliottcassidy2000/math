# Exact shallow cancellation size at every order, including the unpaired 1,024-slot sixth order

For k≥1, the first k power sums of a nonempty tape of odd 2-adic integers with no deeper tape vanish exactly **if and only if**
    
    2^(k+v₂(k!)) divides its length N.

This closes the even-order gap in the [square-pair construction](https://github.com/eliottcassidy2000/math/blob/6381c19fc1aa1cbfc3fd34371694b0e0ad6f1c43/research/ramanujan_roth_odd_shallow_zero_fifth_seventh_ninth_exact_20261215.md). At order six, a concrete 1,024-input seed is given below; the paired method required 2,048. These are exact Z₂ identities (hence congruences at every finite precision), not zero sums of even powers over the real integers, and not extra slips authorized by the released Roth proof.

## Binomial target and an optimized chart

Write actual odd slips as x_i=1+2z_i. Zero power sums for x_i through order k mean that the z_i have the moments of N copies of −1/2. In the integer-valued basis B_j(z)=binom(z,j), the required sums are N binom(−1/2,j). Their integrality is necessary, and is equivalent to the given divisibility since the denominator of binom(−1/2,k) has valuation k+v₂(k!).

For k≥2 put b=floor(log₂(k−1)) and m=b+1=ceil(log₂k). Define rational antiderivative polynomials A_j by A_j'(z)=B_(j−1)(z) and A_j(0)=0. Their triangular change of coordinates is

    A_j = Σ_(l=1)^j g_(j−l) B_l,
    Σ_(s≥0) g_s T^s = T/log(1+T).
    
This is obtained by formally integrating the generating series (1+T)^z. The denominator of g_s has 2-adic valuation at most s: invert log(1+T)/T, whose degree-i coefficient has valuation −v₂(i+1)≥−i, and induct on the coefficient of the reciprocal.

Mark just one entry at each integer i=1,…,k of the seed. Move these entries by 2^m u_i. For the A_j sums, divide their changes by 2^m. The linear coefficient row is B_(j−1)(i) and the higher coefficients are 2-adically integral. More precisely:
    
    For the term u^(ℓ+1) at an input i, ℓ≥1, the coefficient is
    2^(mℓ)/(ℓ+1) · [T^ℓ] binom(i+T,j−1).
    
Expand the binomial by Vandermonde convolution. For a≥1,

    binom(T,a) = (−1)^(a−1) (T/a) Π_(q=1)^(a−1) (1−T/q).
    
Here a,q≤k−1, so the coefficient of T^ℓ has valuation at least −bℓ. Hence for ℓ≥2 the term has valuation at least ℓ−v₂(ℓ+1)≥1. For ℓ=1 the only convolution term surviving in the quadratic coefficient mod 2 is a=2^b, the unique a≤k−1 with v₂(a)=b. It contributes the earlier row B_(j−1−2^b)(i), or zero when that index is negative.

Thus the normalized derivative mod 2 is the Pascal matrix of k consecutive inputs, with determinant 1. The normalized polynomial **value** map modulo 2 replaces some rows by their sum with an earlier row, because u²=u over F₂. It too is invertible. This is a uniform version of the [five-moment factorial chart](https://github.com/eliottcassidy2000/math/blob/1e85734b9d14141bcda492b65e8301d8533439c9/research/five-dyadic-moments-factorial-marked-chart.md): the nonlinearity mod two is present but is triangular. General Hensel lifting realizes any desired A-j changes divisible by 2^m, moving only those k entries.

## Unequal seed precisions are what pay for the slot bound

Match the prescribed B_l sum modulo 2^(m+k−l), a different precision for each l. Then every A_j sum matches modulo 2^m by the denominator bound; requiring equal precision in every row would charge for unnecessary bits.

Use seed support 0,1,…,k. In descending order l=k,…,1, choose a positive multiplicity c_l≤2^(m+k−l) to match its residual congruence. This works because B_l(l)=1 and entries at smaller integers do not affect larger l. The positive multiplicities cost at most

    Σ_(l=1)^k 2^(m+k−l) = 2^m(2^k−1).

Pad the seed with zeros. When k=2 or k≥4, v₂(k!)≥m, so the cost is less than or equal to the least allowed N. At k=1 use (+1,−1); at k=3 use eight ± pairs with squared values 1+8t where t is −1 once and zero seven times. Concatenate for all multiples. This proves every asserted threshold.

**Concrete sixth-order seed.** For N=1,024 and m=3, the multiplicities of z=0,1,…,6 are
    
    (779,122,49,28,29,10,7).
    
They match the six pulled-back binomial targets at respective moduli 256,128,64,32,16,8. One representative from each of z=1,…,6 is moved by 8u_i according to the above chart. This is necessarily an unpaired realization: at 1,024 slots the symmetric square pullback would require the incompatible cubic packet (−64,8,−1).

The [dyadic occupancy and divided-carry atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/4a1e13b35c610988a1ef7e70de8188a1f7b694e8/abstract-concepts/dyadic-cubic-moment-occupancy-and-divided-carry.md), [mixed-precision translation](https://github.com/eliottcassidy2000/translations/blob/9c4e9c73211b85a1acdc8a00aaa31c17f53b47d5/absolute-shtuka/heraclitus_split_budget_to_hermite_puncture_20261215.md), and [absolute-shtuka problem docket](https://github.com/eliottcassidy2000/each-problem/tree/main/absolute-shtuka) are separate comparisons: an exact local lifting chart does not prove arithmetic height control or admissibility in the source.

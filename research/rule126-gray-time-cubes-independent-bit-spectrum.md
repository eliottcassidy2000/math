# Rule 126 admits large Boolean time cubes but forbids adjacent-bit faces

December 19, 2026. Work in the fixed public single-cell Rule 126 reset panel, width 2^m. Use [the Gray-bit incidence criterion](https://github.com/eliottcassidy2000/math/blob/22d846f1debae589c952d40c0b95fc9e687c7808/research/rule126-dual-gray-offset-intersections-all-spatial-moments.md) and [Cauchy's four-term obstruction](https://github.com/eliottcassidy2000/math/blob/4105b4151b92a8c307c43a39257c614f55ca7178/research/cauchy-rule126-four-term-progressions-forbidden.md). The key is not the number four, but which bit positions the four times use.

For a set J of distinct bit indices in {0,…,m−1}, call the offsets
```
d + Σ_(j∈I) 2^j,   I ⊆ J
```
a translated dyadic time cube, only allowing d with all offsets inside the panel. Then:

* Some translate of the cube is live at a common column iff J contains no consecutive indices.
* For such J the cube has at most 2^(m−|J|) common columns at any translate, and the bound is attained at d=0.
* A cube of dimension h can be supported in one column in exactly binomial(m−h+1,h) possible sets of marked dyadic strides, counting stride sets rather than translates or columns. The largest cube has 2^ceil(m/2) corners. The number of permitted stride sets over all dimensions is F_(m+2).

These counts show how a hard four-term progression exclusion can coexist with exponentially many live times arranged in a highly structured nonarithmetic pattern.

## Proof

An offset d with bit j equal to 1 demands the spatial Gray bit at j be 1 XOR d_(j+1), with a zero sentinel beyond the top bit. A pair of incompatible demands forbids any common column. If J contains consecutive j,j+1, freeze the other directions: the four corners form an arithmetic progression with stride 2^j, hence are forbidden. More generally, a parallelogram with positive steps a,b is forbidden whenever |v_2(a)−v_2(b)|=1: say the valuations are j,j+1. For the pair with difference b, choose the first or second copy by the a direction so that bit j is one in both offsets. Their bit j+1 is opposite, which gives incompatible Gray demands. This variant does not assume the steps themselves are powers of two.

Conversely at d=0 the dyadic offsets use bits only from J. For nonconsecutive J, each demanded Gray bit has the same value 1, regardless of corner. These demands fill exactly |J| named bits, giving 2^(m−|J|) common columns because Gray coding is a bijection. For any translate, the two corners d and d+2^j have opposite bit j, so at least one demands that bit; hence at least the same number of bits is constrained. The independent h-subsets of a path on m indices are counted by subtracting 0,1,…,h−1 from their increasing locations, giving binomial(m−h+1,h); their total obeys the Fibonacci recurrence.

Example: strides 1 and 4 give offsets 0,1,4,5, jointly live in exactly one-quarter of the columns. Strides 1 and 2 never work, nor do strides 3 and 10, whatever the translation. In larger panels choose every other bit to keep adding compatible directions. The archive's [Guarded Fibonacci address perspective](https://github.com/eliottcassidy2000/math/blob/b8e2a70db05f1b1e31f4acc2d5be3ab85f8cd9b4/01-canon/theorems/THM-4057-stern-brocot-depth-pullback-and-rational-edge-tournament-gauge.md) distinguishes the choice of named addresses from a marginal count; the familiar no-adjacent-one Fibonacci rule here holds literally on the set of admissible stride directions. This does not transfer to the actual prime-gap array or solve any Rule 30 prize.

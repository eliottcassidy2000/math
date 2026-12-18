# A sharp 149/7 collar for a complete two-generation Collatz fork

The [fourfold fresh-join bound](https://github.com/eliottcassidy2000/abstract-structures/blob/37143c205ddfa677e5b30a3cc7bd85d9aa4f41d2/concepts/same-address-descent/fourfold-collar-and-rearranged-collatz-joins.md) and the [many-parent inverse-ray law](https://github.com/eliottcassidy2000/math/blob/3403b2c907df9adb402bc4d35289f6e10d1f45de/research/collatz-signed-fresh-join-exact-multiple-parent-collar.md) control one layer. At two layers, independently choosing two short sibling pairs gives the wrong collar. A ternary constraint from one branch removes the cheapest predecessor on the other branch.

Let T be accelerated positive odd Collatz. A complete eligible two-generation fork consists of a target z, two parents x<y, and two parents of each of x,y, requiring all seven vertices to be distinct and nonmultiples of three. The **smallest ratio of largest to smallest vertex is 149/7**. Equality occurs at the fork
```
              11
          7        29
        37 149   19  77
```
where every arrow points toward the target. More strongly, every such fork of ratio less than 64/3 belongs to the single family with x≡7 mod 36. At its three forks, the halving exponent pairs (lower parent first) are respectively (1,3), (4,6), (1,3).

## Proof: the upper branch prescribes the lower branch

Let a<b be the exponents of x,y mapping to z. They have the same parity because 2^a z and 2^b z are 1 mod 3. Hence y≥4x+1. The larger parent of y has exponent f≥3, since it has a distinct smaller sibling of the same exponent parity.

Assume the collar ratio is <64/3. If b−a≥4 then y≥16x+5 and even the exponent-three parent of y exceeds (64/3)x. If f≥4 then the larger parent of y is ≥(16(4x+1)−1)/3>(64/3)x. Both contradict the collar. So y=4x+1 and its exponents are 1 and 3.

These two parents are integers only when y≡2 mod 3. Their eligibility excludes y≡5 and y≡8 mod 9, respectively, since 2^1·5≡2^3·8≡1 mod 9. Thus y≡2 mod 9 and x≡7 mod 9. The parents of x must use even exponents. Crucially exponent 2 is unavailable: (4x−1)/3 is divisible by 3. So the two exponents are at least 4 and 6, and its larger parent is at least (64x−1)/3. Any exponent greater than 6 would exceed the collar outright. The ratio to x is at least (64−1/x)/3, with x≥7, giving 149/7.

If a≥2 then z≤(3x+1)/4 and the ratio of the exponent-six grandparent to z is at least (256x−4)/(9x+3)>64/3 for x≥7. Thus a=1 and b=3. Odd z now means x≡3 mod 4, which with the ternary condition gives x≡7 mod 36.

Conversely, for every positive x≡7 mod 36 take
```
z=(3x+1)/2, y=4x+1,
parents of x: (16x−1)/3, (64x−1)/3,
parents of y: (8x+1)/3, (32x+7)/3.
```
They are positive odd integers prime to 3 by the residue tests just given. Their order for x≥7 is x<z<(8x+1)/3<y<(16x−1)/3<(32x+7)/3<(64x−1)/3. Their collar ratio is (64−1/x)/3, proving the claimed family and sharp finite example.

## Interpretation

A single parent menu can be parameterized by a ternary inverse slot, as in the [archived inverse-ray table](https://github.com/eliottcassidy2000/math/blob/41127e2f7ad39a85c018a5267cc8f0ae619d5c44/05-knowledge/results/inverse_ray_ternary_addresses_20261004.md). The two menus are not independent: the same modulo-nine mark decides whether both upper grandchildren exist and whether the cheapest lower grandchild is dead. This is a concrete seam obstruction, compatible with the [marked multiband compiler](https://github.com/eliottcassidy2000/math/blob/e7d679eb8927762064d41165a7c08d104d13f4f45de/research/littlewood-collatz-marked-multiband-finite-exact-cylinder-count.md) but not captured by multiplying separate sibling caps. It excludes this full reverse-tree pattern in four consecutive dyadic bands; it does not preclude a single genuine cycle in those bands.

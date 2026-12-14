# Every primitive Pythagorean tangent has a sharp square-sum layer

Fix D=2C positive and nonsquare. Let (a,b,h) be a positive primitive Pythagorean triple, so h is odd and a,b are units mod h. For x²+y²−z²=D write S=ax+by and V=bx−ay. For all sufficiently large S, every conflict satisfies **V²≥2S+1+h²D**, and equality occurs in exactly one congruence class of V modulo 2h. The equality layer contains `sqrt(2M/max(a,b))+O_{a,b,D}(1)` conflicts with max(x,y)≤M. In particular this promotes the [3:4 center-23 slice](https://github.com/eliottcassidy2000/math/blob/1f39cec4cf726df9974b0bf88213f71f81721426/research/square_sum_center23_pythagorean_parabolic_conflict_layer_20261214.md) to every primitive triple, including the [Berggren ternary tree](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md) (O04).

Take z nonnegative and k=hz−S. Orthogonality gives V²=2kS+k²+h²D. When k=0, nonsquare D forbids V. If −S≤k≤−1, the right side is at most −2S+1+h²D, negative eventually. Thus k≥1 and k=1 is closest. The sharp layer is one class: V odd and V≡−b/a mod h. All divisions in congruences below are by units where indicated.

For the sharp first layer, set k=1. The exact integrality of the inverse
```
x = (aS+bV)/h²,   y = (bS−aV)/h²,   z = (S+1)/h
```
reduces to S≡−(b/a)V mod h² (the y congruence then follows from a²+b²=h²), S integral, and S+1 divisible by h. Substituting 2S=V²−1−h²D and completing the square gives `(V+b/a)² ≡ 1+(b/a)² ≡ 0 mod h²`, equivalent to V≡−b/a mod h, even for composite h. This implies V²≡−1 mod h and hence S+1≡0 mod h. Since D is even, integrality is simply V odd. Both signs of large V in that single arithmetic progression yield positive roots; x≠y eventually because a≠b and the leading terms are quadratic in V. Finally `max(x,y)=max(a,b)V²/(2h²)+O(|V|)`, so the allowed V interval has radius h sqrt(2M/max(a,b))+O(1); counting on spacing 2h gives the displayed asymptotic. At (3,4,5) and D=46 this is the layer V²=2S+1151.

For any fixed k the exact guard is: form S=(V²−k²−h²D)/(2k), require that S be integral, S≡−(b/a)V mod h², and S+k≡0 mod h. These conditions are jointly sufficient by the same inverse formulas with z=(S+k)/h. The reason the nearest layer collapses so far is that k=1 does not lose divisibility information when completing the square. This is a line-by-line statement, not a uniform height bound as the tangent grows, not a claim about the density of nonperiodic independent banks, and not a Gilbreath result.

## Addendum: the same arithmetic progression problem on every tangent

The [growing-band calculation for 3:4](https://github.com/eliottcassidy2000/math/blob/9dab423a0e32afc849d55aa9427b06fc18480a46/research/square_sum_center23_growing_parabolic_band_count_20261214.md) actually has the same layer parameter on every primitive tangent. Pick **any odd** integer B≡b/a mod h² and write q=(1+B²)/h², which is an even integer. For each k≥1, the exact parameter is
```
U² ≡ D (mod 2k),    V=hU−kB,
S=(V²−k²−h²D)/(2k).
```
To see this, merge integrality of S and S≡−BV mod h² into divisibility of V²−k²−h²D+2kBV by 2kh². Complete the square: (V+kB)² must equal h²(D+k²q) mod 2kh², forcing h|V+kB. Since q is even, division by h² gives exactly U²≡D mod 2k. Conversely these steps reverse, and S+k≡−BV+k≡k(B²+1)≡0 mod h takes care of z. The positivity conditions hold for all sufficiently large |U| at fixed tangent and k.

Since U must be even, put U=2u; the congruence becomes 2u²≡C mod k. **Which layers exist is independent of the Pythagorean direction**, not just whether the nearest one exists. If ρ_C(k) is the number of solutions u mod k, the fixed layer contains ρ_C(k)·sqrt(2M/(k max(a,b)))+O_{a,b,h,C,k}(1) conflicts through root height M: the endpoints grow like aU²/(2k), bU²/(2k), and the U progression has ρ_C(k) classes mod 2k. This estimate is for fixed k and does not by itself justify a growing layer sum.

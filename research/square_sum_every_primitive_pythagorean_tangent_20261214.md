# Every primitive Pythagorean tangent has a sharp square-sum layer

Fix D=2C positive and nonsquare. Let (a,b,h) be a positive primitive Pythagorean triple, so h is odd and a,b are units mod h. For x²+y²−z²=D write S=ax+by and V=bx−ay. For all sufficiently large S, every conflict satisfies **V²≥2S+1+h²D**, and equality occurs in exactly one congruence class of V modulo 2h. The equality layer contains `sqrt(2M/max(a,b))+O_{a,b,D}(1)` conflicts with max(x,y)≤M. In particular this promotes the [3:4 center-23 slice](https://github.com/eliottcassidy2000/math/blob/1f39cec4cf726df9974b0bf88213f71f81721426/research/square_sum_center23_pythagorean_parabolic_conflict_layer_20261214.md) to every primitive triple, including the [Berggren ternary tree](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md) (O04).

Take z nonnegative and k=hz−S. Orthogonality gives V²=2kS+k²+h²D. When k=0, nonsquare D forbids V. If −S≤k≤−1, the right side is at most −2S+1+h²D, negative eventually. Thus k≥1 and k=1 is closest. The sharp layer is one class: V odd and V≡−b/a mod h. All divisions in congruences below are by units where indicated.

For the sharp first layer, set k=1. The exact integrality of the inverse
```
x = (aS+bV)/h²,   y = (bS−aV)/h²,   z = (S+1)/h
```
reduces to S≡−(b/a)V mod h² (the y congruence then follows from a²+b²=h²), S integral, and S+1 divisible by h. Substituting 2S=V²−1−h²D and completing the square gives `(V+b/a)² ≡ 1+(b/a)² ≡ 0 mod h²`, equivalent to V≡−b/a mod h, even for composite h. This implies V²≡−1 mod h and hence S+1≡0 mod h. Since D is even, integrality is simply V odd. Both signs of large V in that single arithmetic progression yield positive roots; x≠y eventually because a≠b and the leading terms are quadratic in V. Finally `max(x,y)=max(a,b)V²/(2h²)+O(|V|)`, so the allowed V interval has radius h sqrt(2M/max(a,b))+O(1); counting on spacing 2h gives the displayed asymptotic. At (3,4,5) and D=46 this is the layer V²=2S+1151.

For any fixed k the exact guard is: form S=(V²−k²−h²D)/(2k), require that S be integral, S≡−(b/a)V mod h², and S+k≡0 mod h. These conditions are jointly sufficient by the same inverse formulas with z=(S+k)/h. The reason the nearest layer collapses so far is that k=1 does not lose divisibility information when completing the square. This is a line-by-line statement, not a uniform height bound as the tangent grows, not a claim about the density of nonperiodic independent banks, and not a Gilbreath result.

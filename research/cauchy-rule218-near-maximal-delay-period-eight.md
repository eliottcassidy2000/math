# Rule 218: every fixed near-maximal delay band has period eight

[Hardy counted the actual maximizers](https://github.com/eliottcassidy2000/math/blob/82cf4006109abcf047ce1a5cd0d1522dba8be9df/research/hardy-rule218-odd-span-maximizers-period-eight.md) at odd occupied span. The same shift gives a bijection of **all seeds no more than s rows below the sharp delay**, for every fixed nonnegative s. Concretely, let H be the sharp first-111 row for the odd span n, as in the [all-span theorem](https://github.com/eliottcassidy2000/math/blob/15d50d2cd3a2bef996cd266eb0c2313969da52d4/research/hardy-rule218-sharp-finite-span-delay-all-widths.md). If H≥2s+4, the bijection from n to n+8 shifts the left group by 0, the middle group by 4 and the right group by 8. It preserves the occupied weight and commutes with reflection. Equivalently it preserves membership in every delay band of depth at most s, hence the *exact delay deficit* for all seeds in the band. Rule 218 reacts one row after the Rule 90 triple.

| Allowed deficit s | n≡7 | n≡1 | n≡3 | n≡5 |
|---:|---:|---:|---:|---:|
| 0 | 1 | 2 | 8 | 22 |
| 1 | 1 | 8 | 29 | 90 |
| 2 | 63 | 168 | 433 | 1,085 |
| 3 | 257 | 693 | 1,794 | 4,504 |

The base spans in each row are 15+8s,17+8s,19+8s,21+8s. Subtraction gives the exact-deficit counts. For example at n≡7 there are *no seeds exactly one row short* under the stated size condition. The first nonempty lower band has deficit two.

## Why only two local gates survive

Normalize the endpoints to 0,D with D=n−1. Put K=H−s and m=2K−3. The uniform closest-pair bound says any opposite-parity gap below m produces a triple by K−1. Thus every odd pulse lies between m and D−m. Write c,e for the first and last odd pulses. The width calculation gives D−2m≤4s+6, while H≥2s+4 gives 2(m−1)≥4s+6. Their forbidden neighborhoods overlap, and every even pulse must therefore lie in an exterior group: at most c−m or at least e+m. The two exterior groups have initial separation at least 2m>2K, so through time K−1 a three-site window cannot meet both exterior cones. Each possible triple up to that deadline is tested on just one ordered pair of groups.

An exterior group and the middle group with facing gap >m cannot create a triple before K. At facing gap m there are just the two outward distance-two gates, at time K−1. By the [ordered-rail test](https://github.com/eliottcassidy2000/abstract-structures/blob/c3d564b6a8a69d61cc7b030ae2ceddb6166a4877/abstract-concepts/rule218-separated-parity-rails-sharp-clock.md), **both** outward bits must equal (K−1) mod 2 to avoid a triple. Thus for odd K each must be absent; for even K each must be present. Increasing n by eight increases H and K by two and m by four, preserves the middle width and all distance-two gate bits, and is invertible on the three groups. Reflection exchanges the exterior groups and complements middle coordinates, which commutes with these shifts. This proves the claims.

For replay, take Hardy's candidate generator and replace `function candidates(n)` with `function candidates(n,s=0)` and `H=J(g)` with `H=J(g)-s`. In that generator H now means K. Enumerating the 16 base palettes gives the table; simulating their admitted seeds confirms that no row before K contains 111. At s=0 the weight counts (written as polynomials in z) are z³, 2z³, 3z³+5z⁴, 4z³+14z⁴+4z⁵ respectively. The reflection-fixed counts are 1,0,2,2, so the reflection-quotiented numbers of maximizers are 1,1,5,12. These are results for the public additive comparison, not the Rule 30 or Gilbreath conjectures.

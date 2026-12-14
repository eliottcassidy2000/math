# A ten-position return grammar raises the all-wheel cold-sign base above 1.20479

The [finite-wheel integer weights](https://github.com/eliottcassidy2000/math/blob/deae40c54336f82e2c48aaebe9594b39d7a1551f/research/gilbreath_cold_sign_wheel_integer_weights_20261214.md) give an upper bound for actual-prime cold sign words. The matching lower question for *all-prime-admissible words* is different. This extends [Weil's four-position grammar](https://github.com/eliottcassidy2000/math/blob/20f9391cbdf358d445d15bec85adb273077c7712/research/weil_gilbreath_all_prime_cold_sign_entropy_four_positions_20261214.md), whose base is 2^(1/4).

Take correction positions S={0,1,3,4,6,9,10,13,15,16}. A step on marked pairs (x,y) goes to (y,2y−x±1), with the new position in S. Work with return paths from A=(0,1) to itself. The following four hubs and deterministic paths are enough; keep only the listed paths:
```
A 01 -> A 01        01,11,10,00,01                      length 4
A 01 -> B 13        01,13                               length 1
B 13 -> C 43        13,34,44,43                         length 3
B 13 -> D 16:15     13,36,6:10,10:13,13:15,15:16,16:16,16:15  length 7
C 43 -> A 01        43,31,10,00,01                      length 4
C 43 -> C 43        43,33,34,44,43                      length 4
D 16:15 -> A 01     16:15,15:13,13:10,10:6,6:3,3:1,1:0,0:0,0:1 length 8
D 16:15 -> D 16:15  16:15,15:15,15:16,16:16,16:15         length 4
```
Two digits without a colon denote the two single-digit coordinates; colon notation separates longer coordinates. Paths out of any branching hub have different first signs. Therefore complete sign words are unambiguously parsed, and each marked walk counts once.

If u marks a single comparison, the first-return series is u⁴+(u⁸+u¹⁶)/(1−u⁴). Thus with x=u⁴ the complete-return series is
```
(1−x)/(1−2x−x⁴).
```
At lengths j=4m its coefficients satisfy a_m=2a_(m−1)+a_(m−4), with initial values 1,1,2,4. Comparing to the positive geometric solution gives growth per comparison λ, where λ¹⁶−2λ¹²−1=0 and 1.20479<λ<1.20480 (exact substitution of those rational endpoints). There are Θ(λ^j) distinct lifted sign words at these lengths.

## One common lift, and a hot endpoint at no wheel cost

At length j choose a common positive drift M>16 divisible by every odd prime up to j+3. If the correction positions are x_0=0, x_1=1, …, the full label offsets are 2iM+2x_i. Consequently the half-gaps are M+x_(i+1)−x_i. All lie within 16 of one another's baseline, and each cold change is exactly ±1 in half units.

After a return to (0,1), append correction position 6. The new half-gap deviation is 5 instead of 1, giving a first hot half-height 4. No new correction position was introduced. Modulo 3, 5, and 7, the set S misses respectively 2, 2, and 5. All larger odd primes are automatic for the correction set because it has ten points. The drift therefore makes the whole menu, including the first hot endpoint, admissible at all primes; primes larger than the total label count require no drift condition. No member is claimed to occur on consecutive primes.

This is a return-word counterpart to [the exact marked two-arc gate](https://github.com/eliottcassidy2000/math/blob/f12d95b7349cec0c5b1f700a18aa7889593a1752/research/heraclitus_gilbreath_primorial_alternating_first_hot_exact_arc_gate_20261214.md): keep the offset inside a small set, rather than allowing a product wheel to forget its integer lift. It gives no growing-length sieve estimate or prime-2 wall bound.

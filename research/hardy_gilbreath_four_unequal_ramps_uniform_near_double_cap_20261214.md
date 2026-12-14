# Unequal Pell mountains give four ramps at every sufficiently large cap

[The equal-height four-ramp Pell construction](https://github.com/eliottcassidy2000/math/blob/45e94da926758490805b2a5dba6ec5c5f2cf5b/research/gilbreath_four_ramps_pell_hasse_cold_delay_20261214.md) reaches 2B−4 along a sparse subsequence. Allowing the two peaks to differ gives **at least 2B−O(√B) cold comparisons for every sufficiently large even cap B**, with all-prime wheel admissibility. This is not a claim about actual consecutive primes.

Use a mountain with half-gaps 1,2,…,b,…,3,2 (omit its last 1), followed by the analogous mountain of peak c, then half-gaps 1,5. Each cold comparison has half-height 1; the last has half-height 4. The number of cold comparisons is 2(b+c)−4 and the full-gap cap is 2 max(b,c). Sufficient arithmetic conditions are
```
b,c ≡ 1 mod Q,       b²+c²−z²=1
```
for an integer z and the fixed odd primorial Q through 1024.

**Why the word is admissible.** The first mountain's raw offset total before the next 1 is P_b=2b²−2. The four full quadratic images have square-image centers
```
−1/4,  P_b−1/4            (plus squares),
2b²+1/4,  P_b+2c²+1/4    (minus squares).
```
The doubled differences from a plus center to a minus center are 4b²+1, 5, 4c²+1, and 4(b²+c²)−3=4z²+1. At a prime p≡3 mod4 none can vanish, so opposing orientations never fill the field by meeting at one center. For p≡1 mod4 plus and minus are the same square image at a common center, so merge duplicates. After removing repetitions there are at most four distinct linear character tests for a hole. Expanding their product and applying the [squarefree Weil bound](https://www.pollack-math.net/equidistributionsequel.pdf#page=7), the number of misses is at least (p−17√p)/16−4, uniformly over the chosen centers. Here 17=6+8+3 is the sum of degree-minus-one across all subsets of size at least two; exclude at most four centers separately. For p>1024 this leaves more than one miss, so the final hot offset cannot fill the wheel.

At odd p≤1024, b≡c≡1 and the shift P_b vanishes; only the two images n(n+1) and 2−n(n−1) remain, plus the final hot offset P_b+P_c+2+10=2b²+2c²+8≡12. At 3,5,7 the first two images omit respectively {1}, {3,4}, {1}, with none of these only holes consumed by 12. At p≥11 the [opposed quadratic count](https://github.com/eliottcassidy2000/math/blob/02c902f3f94fd06c05511908d89b51217b389d9d/research/heraclitus_gilbreath_quadratic_mountain_cold_delay_near_unit_slope_20261214.md) leaves at least two misses. Mod 2 all offsets are even.

**Close unequal heights at each cap.** Take positive u,v from
```
v+u√2 = √2 (3+2√2)^j,
```
so v²−2u²=−2, u is odd, gcd(u,v)=1, and u/v=1/√2+O(v^−2). Restrict j to multiples of the finite order of the Pell matrix modulo Q; then v≡0 mod Q, and consecutive allowed values of v grow by at most a fixed multiplicative constant depending only on Q. Given B, choose v of size comparable (with fixed constants) to B^(1/4). Choose a parameter h in the progression
```
h≡1 mod vQ,     h≡−1 mod 2u,
```
which is soluble since gcd(vQ,2u)=2. The step is O_Q(v²). Put
```
d₁=u(h−1)/v,    d₂=v(h+1)/(2u),
b=h+d₁,         c=h+d₂,           z=h+d₁+d₂ .
```
Both d_i are integers divisible by Q, and 2d₁d₂=h²−1. Hence b,c≡1 mod Q and b²+c²−z²=1. As increasing functions of h, both peaks have slope 1+1/√2+O(v^−2); their difference is O(h/v²+1). Take the largest h in its progression with max(b,c)≤B/2. The step leaves at most O_Q(v²) unused height, and the other peak is only O(B/v²+1) lower. Thus both are ≥B/2−O_Q(√B), giving the claimed delay. The constants are not intended for practical small caps.

The construction avoids forcing the peaks to be the same Pell numerator, which is what made the original cap sequence sparse. It applies to admissible integer offset words, not to realized long cold runs on primes.

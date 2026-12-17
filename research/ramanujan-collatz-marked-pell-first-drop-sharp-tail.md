# Sharp first-drop tails for double-square Pell parity registers

The [step-five depth-64 family](https://github.com/eliottcassidy2000/math/blob/a2f7c011cfbf43bddb9bce7871583e05610ed637/research/collatz-step-five-sharp-square-rival-log-count-and-third-mark-veto.md) can follow any finite parity word after a marked 64-step corridor. The [terminal-eight square-shift family](https://github.com/eliottcassidy2000/math/blob/0986002cf198ffc8c65f6b07faa73446e3dcf8ee/research/ramanujan-collatz-terminal-eight-pell-dyadic-clock-drop-law.md) can do so after its terminal landing and two forced odds. In both, the **sharp tail order for avoiding a first drop for s free steps**, in the lift-index limit, is ρ^s/s^(3/2), where
```
a = log_3 2,    α = H_2(a) = 0.949955527188…
ρ = 2^(α−1) = 0.965906553233…
```
For the first J lifts the count still waiting after floor(log₂ J)−3 free steps is of order J^α/(log J)^(3/2). In particular the latter expression upper-bounds the number in those J lifts that *never* drop, but its matching lower bound holds only for finite-horizon waiting.

## Walk at the fixed launch

Write T,K for length and odd count of the fixed prefix at launch, with λ=3^K/2^T>1. Keep the exact Pell address throughout: the depth-64 family groups four marked root tracks per norm ray, and the terminal-eight family has one dyadic phase per suffix. Each fixed length-s suffix has limiting relative frequency 2^(-s). Height differences eventually have the sign of their affine slope minus one: no prefix multiplier is one by coprimality of 2 and 3. Thus the limiting first-drop survival probability is the fair-word probability that min_(j≤s) S_j≥−b, b=log λ, where the free log-slope increments are log(3/2) and −log2. This uses the exact register, not a randomness assumption about arbitrary Collatz seeds. See the [previous occupancy exponent](https://github.com/eliottcassidy2000/math/blob/c13c12bd35a98685369978e7eab95f7ccf4cfeab/research/collatz-triple-free-sharp-address-entropy-and-sparse-orbit-occupancy.md) for the related entropy and rotation argument under a word restriction, and [Tao's first-passage treatment](https://arxiv.org/abs/1909.03562) for a different distribution.

Tilt the odd probability to a to obtain a centered walk. On a length-s word the fair-to-tilted likelihood ratio is ρ^s exp(−β S_s), where β=log(a/(1−a))/log3>0.

### Lower bound

Use exactly ceil(as) odd letters. The total S_s is positive and bounded. Rotate each word after a global minimum of its partial sums to make every new partial sum nonnegative. At most s original words give any one result. Stirling's estimate therefore gives Ω(2^(αs)/s^(3/2)) robust surviving words. They survive on their actual marked lifts, as all affine corrections in the plus map are nonnegative.

### Upper bound

For the centered walk, divide endpoints into shells [−b+j,−b+j+1], j≥0, and split time into three blocks of comparable length. The first block must survive above −b. The last block, read backwards with increments negated, must survive above −(j+1) because its end lies in the specified shell. A bounded mean-zero walk with initial nonnegative height x stays nonnegative for n steps with probability O((1+x)/√n): stop at exit from [0,H), H of order √n. Optional stopping for position bounds the high-exit probability by O((1+x)/H). The squared-position martingale bounds the mean exit time by O((1+x)H), using the bounded overshoot and that same high-exit bound. The exit time is integrable because a fixed sufficiently long run of one sign forces exit from anywhere in the interval. If x≥H use the trivial bound. These estimates apply also to the reversed increments.

For fixed first and last blocks, the middle must have sum in a unit interval. Its binomial point masses are O(s^(-1/2)) and a unit interval meets boundedly many values. Independence therefore bounds each surviving shell by O_b((1+j)/s^(3/2)). Multiplying by the likelihood ratio and summing the geometrically weighted shells proves the upper bound.

## Uniform growing horizon

Take s=floor(log₂ J)−3. For one marked ray within one corridor, a full continuation period holds at most 4·2^s marked lifts, with all suffixes equally represented; the first J indices contain a full period, and each word has bounded multiplicity. For the single-track terminal-eight family there are exactly 2^s lifts in that period. A finite set of marked ray families can be counted separately. If a prefix of length t≤T+s has multiplier <1, its deficit has numerator at least one. The positive additive carry in the numerator is at most 3^t, because taking every step odd maximizes it. Therefore if the actual seed did not drop yet despite a contracting prefix then n≤3^(T+s). Only O(T+s) marked indices are so small, since the Pell seeds grow exponentially with the index. The remaining count is of order 2^(αs)/s^(3/2), proving the growing-horizon claim without exchanging limits. Up to a seed-height bound B the non-dropping-forever upper bound is O((log B)^α/(log log B)^(3/2)); the lower bound does not apply to that set.

The [first-hit atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fold-right-edge-preimages-and-addressed-bit-audits.md) distinguishes endpoint from path. Here the extra s^(−1) versus a final-height-only binomial estimate is precisely the price of checking all intermediate heights.

## A separate exact Beatty mask for possible first-drop times

A first crossing must end in a halving. At free time s, with o odd steps before that last halving, the height criterion on the slope is
```
a(T+s−1)−K < o < a(T+s)−K,
```
where equalities cannot occur. The interval has length a<1, so there is at most one eligible odd count, and none exactly when the two endpoint floors agree. Conversely, whenever the interval contains an integer 0≤o≤s−1, put those o odd steps first, then all the even steps. The slopes initially rise and then fall, and the penultimate slope is still above one. This gives an actual first drop at s on infinitely many marked lifts. For fixed T,K, the extra in-range condition is automatic for large s. Thus the density of **times** at which a first drop is possible on arbitrarily large marked lifts is a=log₃2, by telescoping the floor differences. This is not the density of **lifts** that drop, and gives a word-free forward screen before searching for a square drop. For any candidate time the possible word packet has a single odd count and hence a single affine multiplier; only the carry varies across that packet.

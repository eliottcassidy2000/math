# First-crossing fibers are ladder records and can grow at least as a square root

Shannon asked whether the fixed-time injection in the [orbit occupancy proof](https://github.com/eliottcassidy2000/math/blob/f424d5cdf976e4ae06a9d949f4a7812c0aaeab7d/research/collatz-recursive-occupancy-entropy-threshold.md) could be replaced by first crossing without repeated endpoints. **No, even one finite actual orbit segment on either signed rail can have Ω(sqrt(K)) distinct starts in a common short multiplicative height band whose first strict descent is the same end state, within K shortcut steps.** The same examples coalesce for the first coefficient crossing. Conversely, the collision multiplicity for first coefficient crossing is O(K/log K) without any input-specific assumption. A finer profile below controls it up to absolute factors.

Use b=log 2 and S_j=o_j log 3−j log 2 for one shortcut word, with o_j the number of odd symbols before time j. A start i crosses for the first time at K iff
```
S_K < S_i,   S_t >= S_i for i<t<K.
```
There are no equal bare log multipliers at different indices, since 2 and 3 are multiplicatively independent. Thus the admissible start times are right-to-left minima of the preterminal path, restricted to (S_K,S_(K-1)]. If any exists, the final step is even and this strip has width b. Ordered by increasing time, their heights S_i strictly increase. Both the total time length and the total rise between consecutive marked starts are budgeted: at most K−1 and b respectively.

For q>=1 define the smallest positive log gain among length-q words by
```
delta_q = ceil(q log_3 2) log 3 − q log 2 > 0.
```
For a cutoff Q, a gap of length >Q consumes time; each shorter gap consumes at least eta_Q=min_(q<=Q) delta_q in log-height. Thus every multiplicity is at most 1 + K/Q + b/eta_Q. Integrality alone gives eta_Q>=log(1+2^(-Q))>=2^(-Q-1), so Q=floor((log_2 K)/2) gives O(K/log K).

## An actual collision construction

Choose q and p=ceil(q log_3 2). Take a length-q word with p odd steps and cyclically rotate it at a lowest partial sum of its log increments. Every nonempty prefix of the rotated word rises strictly, and its total rise is delta_q. Repeat it B times, then append one even step, where Bq<=K−1 and B delta_q<=b/2. Each block-start has its first coefficient crossing at the appended even step: all intervening partial gains are positive and that final subtraction exceeds the whole accumulated rise.

This word occurs for a full residue class of arbitrarily large positive seeds on **each** sign. For the resulting finite path, all state comparisons have the form (unequal bare slopes) times the seed plus a fixed correction. Take the seed large enough that the slope decides every comparison. Then every block-start has its first strict **state** descent at the same final endpoint, the states in the segment are all distinct, and all B marked starting heights lie in [n,1.5n], since their bare slopes lie in [1,sqrt(2)]. These are not independent synthetic starts or moving least representatives.

There are infinitely many upper convergents p/q to log_3 2, with 0<p/q−log_3 2<1/q². For large such q this p is the ceiling and delta_q<log(3)/q. Taking B=floor(b/(2 delta_q)) gives B>>q, so with K=Bq+1 the multiplicity B>>sqrt(K) on infinitely many K.

## A finer continued-fraction capacity

Up to absolute constants and harmless bounded small cases, the worst coefficient-crossing multiplicity at horizons at most K is
```
max_(1<=q<K) min( floor((K−1)/q), floor(b/(2 delta_q)) ).
```
The repeated-block construction gives the lower bound. For the upper bound, let r>1 starts share a landing, and apply Markov's inequality to the sum of gaps in time and the sum of gains in the strip. Some consecutive pair has time gap q<=4(K−1)/(r−1) and gain <=4b/(r−1). Since delta_q is no larger than that gain, the maximum is at least (r−1)/8−1. This is a payoff in the two marked coordinates together, not a product of their separate capacities.

The upper bound in this note is for **coefficient** crossings, not arbitrary first actual descents with their carries. The construction makes the lower bound genuine for both. The failure of first-crossing injection does not prove anything about the existence of a nonperiodic positive Collatz orbit. A weighted replacement can charge the actual ladder-strip fiber instead of treating each landing as unique.

Archive bridges: [ramified normalization](https://github.com/eliottcassidy2000/math/commit/7b8787b0eae60110eb4879d02ce655249e1165bd) distinguishes local precision from the normalized global comparison; [guarded Fibonacci updates](https://github.com/eliottcassidy2000/math/commit/fff9930459e1c9ab223e63611e0635954f6c2209) suggest explicitly preserving the valid block boundary before concatenating; [ternary Golay centroid](https://github.com/eliottcassidy2000/math/commit/c275ecc75826257b8c213ef6e4a1d746eff3e265) illustrates why a shared endpoint class is not the same thing as a unique marked input.

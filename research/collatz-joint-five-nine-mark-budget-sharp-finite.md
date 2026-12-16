# The joint mod-5/mod-9 budget is sharp for arbitrarily long finite integer trajectories

Use the named odd-to-odd table hop from the [deep-mark loss bound](https://github.com/eliottcassidy2000/math/blob/8bd77dd766db17ec9657e53e3fef7e8325b6779f/research/collatz-persistent-mod-three-occupancy-and-deep-mark-losses.md). For odd n on the epsilon rail put m=4n+epsilon and a=v_2(3n+epsilon). The new table mark is
```
m' = (3m+epsilon(2^a+1))/2^a.
```
Call a hop 5-marked or 9-marked if both endpoint marks are divisible by 5 or 9 respectively. Both marks cannot occur at one hop: the first requires a=2 mod 4, the second a=3 mod 6. There is also an ordered restriction: **a 5-marked hop cannot be immediately followed by a 9-marked hop**. Its exponent a is even, so its endpoint table is nonzero mod 3, by the displayed formula. (The opposite ordering is possible.)

For a nonrepeating fixed orbit, with f5,f9 the fractions of the respective marks through N odd hops, the joint necessary bound is
```
f5 + 2 f9 <= log_2 3 − 1 + O(1/N)
```
with constant allowed to depend on the seed. Indeed a−1 supplies one unit for a 5-mark and two for a 9-mark. The cumulative exponent sum is at most N log_2 3 + O(1), by the convergent signed height product and positivity of the current height. More precisely any cost left over after these named marks is charged to the excess of this same exponent sum.

## Nothing stronger follows from this CRT state space and a finite no-descent test alone

For any nonnegative target proportions p,q with p+2q < log_2 3−1, there are arbitrarily long **actual finite nonrepeating integer segments** on either rail with mark frequencies tending to (p,q), and with every post-initial shortcut height strictly above its initial value. Thus the closure of the finite regime attains the full weighted triangle, even though immediate ordered 5-to-9 transitions are forbidden.

In the plus rail modulo 45, the following three cycles attain the three pure local budgets:
```
a=1:    15 -> 24 -> 15                 neither mark
a=2:     5 -> 5                         all 5-marked
a=3:     0 -> 18 -> 36 -> 9 -> 27 -> 0   all 9-marked
```
They lie in a common directed component even when every hop must pay exactly the cost of its mark. For instance 15 -> 35 -> 5 uses a=2 twice; 5 -> 9 uses a=1; 9 -> 27 -> 0 uses a=3 twice; and 0 -> 24 -> 15 uses a=1 twice. All formulas follow by reducing the table recurrence; on the minus rail negate all table residues (not the positive seeds).

Start in the first cycle, and spend proportions 1−p−q, p, q of the long word in these cycles in that order, using the bounded connectors. The first cycle steadily accumulates positive bare log multiplier, the last two steadily spend it. The strict budget ensures every nonempty odd-hop prefix has positive total log multiplier for all sufficiently long chosen blocks: it increases on the initial repetitions, and has a positive linear margin at the end of the spending phase. Intermediate shortcut states inside an odd hop are at least as high as its final odd state.

Finally realize each finite clock word by positive integers. If its exponents sum to A, its shortcut parity prefix is the concatenation of the blocks 1 followed by a−1 zeros, with one final odd bit. It determines one dyadic residue modulo 2^(A+1). The initial table residue modulo 45 fixes an independent n residue modulo 45, so the Chinese remainder theorem gives an infinite progression of starts. Pick one sufficiently large: each intermediate affine value with a positive multiplier margin exceeds the initial value, even after its carry. Distinct shortcut times have distinct rational slopes 3^o/2^t by unique factorization, so only finitely many starts could cause repetitions between two times. Avoid those starts. This proves the finite claim on both rails.

The sharpness is deliberately finite and does **not** claim these blocks can be concatenated indefinitely at a single positive integer. It isolates why improving the joint bound for an actual escaping orbit requires finer arithmetic or genuine fixed-seed information.

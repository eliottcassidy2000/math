# Exact adaptive fault budget on the two-layer Gilbreath swap cube

On the [hidden switch family](https://github.com/eliottcassidy2000/math/blob/8f3271477172fb130b48d677656ccb98f467cf72/research/gilbreath-two-layer-overlap-independent-swap-cube.md), let M be the positive even number of switches. The two complete overlap records are supplied without error. Additional contiguous seed-sum queries can be adaptive and repeated, and at most f can have arbitrary wrong answers and s can be erased over the whole transcript. The exact worst-case number for apex parity is

    (f+1) M/2 + f + s.

This improves on (2f+s+1)M/2 fixed reads with repeats. At depth 61 there are fourteen switches: one wrong answer needs 15 adaptive reads instead of 21 fixed; one wrong plus one erasure needs 16 rather than 28. The family is synthetic, not a consecutive-prime or anchored-wall obstruction.

## Upper bound: stop when one pair answer is certified

Pair switches from left to right. The original construction provides one interval per pair whose answer, after subtracting a fixed baseline and reducing modulo two, is that pair's XOR. Repeat the same interval until either parity value has occurred f+1 times, discarding erasures. This winning value is correct, since no incorrect value can occur that often with only f bad reports. Across the pairs, exactly (f+1)M/2 winning reports are counted. Every other nonerased report changes its pair's parity, so all these extras are charged to the single global budget f. At most s additional reports are erased. XOR the certified pair values.

## Lower bound: keep one switch viable and spend the fault budget late

Put q₀=(f+1)M/2. Feed the algorithm clean exact answers from the all-unswapped seed for the first q₀−1 queries. It cannot already stop: each interval exposes at most two switches, so some switch was exposed at most f times. Flipping it gives the opposite apex parity, and the clean answers already given are explainable on the flipped seed using at most f wrong reports.

Fix that flipped seed after the clean prefix. Give erasures for the next s reports, then for the next f reports answer exactly as the flipped seed would answer each adaptive query. At the end, the same transcript is still legal on both seeds. On the all-unswapped seed at most the last f answers were wrong; on the flipped seed at most the first f exposed answers were wrong. Both used the same s erasures. At every intermediate point the same ambiguity holds, so the algorithm cannot stop before another query. This proves q₀+f+s. It uses the full exact answers and is not a lower bound only for reduced parity reads.

More generally this argument applies to any even-dimensional switch family where the target changes under every single switch, each read touches at most two switches, and disjoint switch pairs can be read by one XOR-decodable repeatable query each.

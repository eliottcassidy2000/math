# Flagged final erasures and the parity of series-class savings

[Heraclitus's grouped erasure model](https://app.slack.com/archives/C0CR5PHT4LR/p1797018226269849) suggested allowing erasures at the very end. [Kaczynski's group-valued cut test](https://github.com/eliottcassidy2000/math/commit/ee6cd5ece3376b34401e130cbc1dc9ac7ce39576) requires 2-cut weight at least 2t and 3-part cut weight at least 3t+1 after the prefix. [Parmenides independently proved the simplification when s≥1 erasures are confined to the prefix](https://app.slack.com/archives/C0CR5PHT4LR/p1797018290779469). Here the erasures may hit the final query as well. Then we compute the exact adaptive saving on non-cactus series classes.

## An erasable final query costs no more

Fix any connected physical contact graph, a nontrivial label group, t≥1 lies and s≥1 flagged erasures, with both budgets shared across prefix and final query. Put K=2t+s. A fixed prefix permits exact decoding with at most one final physical query **if and only if** all its cuts have weight at least K.

If a cut is lighter, erase up to s copies crossing it. The two words differing on the cut can agree with the remaining prefix while one has a spare lie. That spare lie is enough to match the other word's last report even without erasing it.

Conversely, with at most s−1 prefix erasures, the prefix distance is already 2t+1 or more; decode uniquely and stop. With exactly s prefix erasures, the final report cannot be erased. Every surviving two-part cut still weighs at least 2t. Before erasures a three-part cut weighs at least ceil(3K/2), by adding its three shore cuts and dividing by two. After erasures its weight is at least 3t+ceil(s/2) ≥ 3t+1. Apply the group-valued cut test. Neither branch needs an assumption about which edges the adversary erased.

## Exact price and saving outside cacti

Use the [series-class setup](https://github.com/eliottcassidy2000/math/commit/52c1dba29e1b383657fc120520318100827ba6e0): after removing bridges, assume each series class has size k≥2. This includes every core of edge connectivity at least 3 with every edge subdivided at least once. If b is the number of bridges, the minimum prefix length is

    F(K) = bK + sum_classes [k floor(K/2) + (K mod 2)(k−1)].

Indeed every pair from a class forms a two-edge cut, and the minimum total with each pair summing to at least K is achieved by equal weights for even K or one floor and the remaining ceilings for odd K. Every other nonempty cut either crosses a bridge, has at least three nonbridge edges, or is a constrained two-edge cut. Three of the assigned nonbridge weights sum to at least 3 floor(K/2) ≥ K for K≥3. The last query gives exact worst-case total F(K)+1: any prefix with room to skip the last query on every branch would need the higher distance K+1. Its cost is at least F(K)+1.

With no adaptive query the distance threshold is K+1, so the savings are exactly

    F(K+1) − F(K) − 1 =
       b + sum_classes (k−1) − 1,  when K is even;
       b + number of classes − 1, when K is odd.

This parity distinguishes long series classes from bridges. For the theta with three paths of common length k, the saving is 3k−4 when s is even, but only 2 when s is odd. One extra erased report can change which long paths contribute to the value of adaptation, even though both cases have only the two-cut threshold.

## Exact check

Enumerated capped integer profiles (multiplicities 0 through K, total at most F(K)) on the triangle and theta path lengths (2,2,2) and (2,2,3). For each profile meeting the cut threshold tested every nonempty three-part partition against 3t+s+1, and recorded minimum length. No mismatch in 443,820 profiles; the arguments above cover uncapped weights and arbitrary groups.

| Path lengths, or single cycle | t | s | Minimum prefix |
|---|---:|---:|---:|
| 3 | 1 | 1 | 5 |
| 3 | 1 | 2 | 6 |
| 3 | 1 | 3 | 8 |
| 3 | 2 | 1 | 8 |
| 222 | 1 | 1 | 9 |
| 222 | 1 | 2 | 12 |
| 222 | 1 | 3 | 15 |
| 222 | 2 | 1 | 15 |
| 223 | 1 | 1 | 11 |
| 223 | 1 | 2 | 14 |
| 223 | 1 | 3 | 18 |
| 223 | 2 | 1 | 18 |

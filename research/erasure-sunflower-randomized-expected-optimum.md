# Randomized erasure-only sunflower: exact expected cost

This is the private-randomness counterpart of the [deterministic finite-batch recurrence](https://github.com/eliottcassidy2000/math/blob/299ffc7c6580b007cfcd7d5771a097674cafe2a6/research/sunflower-erasure-only-exact-batch-recurrence.md).

There are m disjoint petals of q_i physical flags. The true state is the all-zero center or one rival whose own petal is all ones and others all zeros. At most e flags are erased, with a located missing reply; no lies. The complete erasure set and state are fixed before private random choices. Assume e<q=min(q_i). The exact worst-input **expected** query cost of a zero-error reader is
`m + e/(q−e+1)`.
If e≥q there is no zero-error reader. The deterministic worst-input query cost is m+e.

## Upper bound

Privately permute the flags separately in each petal, read until its first nonerased flag, and stop on a 1 or when every petal has given a 0. For s_i erased labels in petal i, the expected position of the first nonerasure in its random ordering is `(q_i+1)/(q_i−s_i+1)`. One proof is exchangeability of the q_i−s_i+1 gaps before, between and after the nonerased positions. The s_i erasures contribute mean s_i/(q_i−s_i+1) to the first gap. Early stopping on a 1 cannot increase cost. Thus the surplus is at most
`Σ s_i/(q_i−s_i+1) ≤ Σ s_i/(q−e+1) ≤ e/(q−e+1)`.
Equality occurs at the center with all e erasures in a smallest petal.

## Lower bound

Choose the center and erase a uniformly random e-subset of a smallest petal, erasing nothing elsewhere. Even knowing this distribution, any always-correct strategy on a realized transcript must see a nonerased 0 in every petal: otherwise the unread petal's rival still gives exactly the same answers. After a missing reply in the smallest petal, the uniformly remaining erased subset is uniform among the unqueried labels there, regardless of which fresh label the strategy next picks or how it interleaves other petals. Thus the expected cost in that petal is exactly at least the same first-clean rank above. Each other petal costs at least one. This distribution lower bound applies to every deterministic zero-error tree, hence to a private random mixture; the upper strategy is sharp.

For an online adversary allowed to pick the next erasure after seeing the next query, the same gain need not survive: erasing the first e reads of a smallest petal restores m+e. The distinction is the input model, not an error probability.

The full permutation need not be stored. It suffices that for every fixed erased subset, the first k queried labels form a uniform k-subset for k≤e, since the expected extra cost is the sum over k≥1 of the probabilities that all first k labels are missing. On equally sized prime-order petals, for e≤2 a single uniformly random affine labelling (a≠0,b) shared across petals supplies these one- and two-point laws. Independence across petals is unnecessary because expected costs add.

Archive links: [mixed-radix correlated probe failures](https://github.com/eliottcassidy2000/abstract-structures/blob/main/staircase-moments/mixed-radix-tilt-subgroups-and-correlated-probe-failure.md) motivate using the correct per-petal probability law; [Golay-style opposite-port tower reads](https://github.com/eliottcassidy2000/abstract-structures/blob/main/staircase-moments/opposite-port-regular-tower-recovery.md) distinguish live physical ports from summary counts; [the randomized shift-15 bank](https://github.com/eliottcassidy2000/math/blob/588171c7dd1d3f749d913f9e359fc7a66e469f3e/research/gilbreath-shift-fifteen-randomized-six-flag-reader.md) is a separate concrete counterpart with lies and partially shared types.

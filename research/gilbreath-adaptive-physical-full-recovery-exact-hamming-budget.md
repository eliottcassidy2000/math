# Physical feedback attains the exact Hamming budget

In the [single-front cold collar](gilbreath-dyadic-handoff-physical-dual-endpoint-bank.md), after reading all n spend bits once, the exact adaptive number of extra named-cell reports to recover the *whole spend word* against one wrong report is

    q(n) = min { q : n ≤ 2^q − q − 1 },   n≥3.

This uses only the n front-prefix cells and the independent cold-edge copy of the complete prefix. The [total-first strategy](https://github.com/eliottcassidy2000/math/blob/7c8bb39bea40bd37ca1efea80e4f2d1db251082f/research/gilbreath-dyadic-single-front-adaptive-physical-tap-budgets.md) gives the spark: to improve full recovery, do not spend the first check on the total. Cut successive chunks whose sizes leave enough time to resolve a lone positive.

## Lower bound

Fix the observed spend word. It could have been right, in which case there are q+1 distinct possible continuation transcripts (no wrong tap or one wrong tap at a chosen time), or it could differ at one of n sites, each leaving no report error. The n latter cases must decode to different words and cannot share any transcript with the former case. Pad any short execution by a virtual continuation that cannot change the already-decoded output, so this count applies also to variable-depth trees. Hence 2^q≥n+q+1.

## Physical protocol

Normalize every parity tap by its prediction under the observed spend word. When the wrong report was at spend index i, a front-prefix ending at t reports 1 iff i<t (indices start at zero). If the observed word is right, at most one normalized tap reports 1.

On the all-zero branch, check increasing prefixes. At round j add a consecutive block of c_j≤2^(q−j)−1 sites, partitioning the n positions with these capacities. Skip unused rounds or empty blocks. When a check is positive, only the current block or the no-bad-spend case can be true. Either way there is no remaining report error. Binary search this ordered list of c_j sites followed by the no-bad-spend sentinel, taking at most q−j queries. Cuts within the block use fresh internal prefix cells. The last cut, separating the entire block from the sentinel, uses the next prefix cell after the block endpoint t rather than rereading t. If t=n, use the independent cold-edge copy of the total. This next-prefix substitution works because sites after t are already impossible on that branch. A transcript with no positive identifies the observed spend word as correct.

Total capacity is Σ_(j=1)^q (2^(q−j)−1)=2^q−q−1. The deadline at the first positive is the same accounting move as the archived [run search](https://github.com/eliottcassidy2000/abstract-structures/blob/c8aba872f7ff4b0f2fe827ebfb45e4a01d88c529/abstract-concepts/single-front-adaptive-named-cell-run-search.md), but here the block sizes are chosen before the first positive so no information needed for full recovery is lost.

Examples: n=8,9,11 need four extra taps; n=16,17,26 need five; 27 needs six. In particular one past a dyadic width, n=2^d+1, d≥2, full recovery needs d+1 taps, two below [the fixed physical threshold bank](https://github.com/eliottcassidy2000/math/blob/66409f68e01799fb86099274b5f88ae880e75515/research/gilbreath-one-past-dyadic-physical-handoff-sharp-taps.md). This remains a fault budget under the cold-collar hypothesis, not a prime-wall proof.

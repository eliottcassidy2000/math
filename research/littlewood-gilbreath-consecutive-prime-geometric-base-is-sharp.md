# The exact geometric base for a subset-proof Gilbreath construction

The [positive divisible-run theorem](https://github.com/eliottcassidy2000/math/blob/68ad249eb7658dc1b6c5c7bf60b29d36f2c0b4a0/research/gilbreath-positive-divisible-runs-at-all-finite-depths.md) uses geometric offsets to ensure that every possible consecutive-prime subset from [Banks–Freiberg–Turnage-Butterbaugh](https://arxiv.org/abs/1311.7003) has positive increasing signed differences. At depth D the sharp integer geometric base for this *universal-subset* mechanism is **D+2**, not a number greater than 2(D+2). In fact no increasing sequence of subexponential span can supply the same universal sign guarantee. This refers to the offset design, not to the least possible span of an actual prime run.

## All subsets work at the sharp base

Set R=D+2≥2 and choose offsets h_j=C R^j with C positive and divisible by 2Q and by all primes at most the chosen tuple length. For any increasing indices j_0,…,j_r and any r≤R, order the terms of their forward difference starting with the largest index. Pair consecutive terms:

    +R^(j_r) − r R^(j_(r−1)),
    +binom(r,2) R^(j_(r−2)) − binom(r,3) R^(j_(r−3)),
    …

Within any pair the ratio of the larger-index positive coefficient to the negative term is controlled by R: binom(r,2a+1)/binom(r,2a)=(r−2a)/(2a+1)≤r≤R, and successive chosen exponents differ by at least one. Every pair is therefore nonnegative. If r is even there is a leftover positive term; if r is odd and r≥3, the second pair is strictly positive, because its binomial ratio is strictly smaller than R. For r=1 the first pair is strictly positive since R≥2. Thus all the required signed differences are strictly positive. This improves the earlier absolute-value bound by pairing the terms before estimating.

The same admissibility proof as in the earlier construction applies: below the tuple length all offsets coincide in each prime modulus, and larger primes cannot be filled. After the consecutive-prime theorem selects a fixed subset infinitely often, each row to depth D is the corresponding signed difference divided by 2. The rows are positive, strictly increasing, and Q-divisible. For tuple length k the exponent-only span factor is now at most R^k rather than (2R+1)^k; the admissibility multiplier C is separate. The local cap is fixed for this family, so the repeated runs can occur arbitrarily high while their local gaps are o(log² p). This does not assert any Cramér bound globally or give a lower bound on the largest run at an effective height.

## A universal-subset sign guarantee cannot have polynomial span

Suppose an increasing, unbounded real offset sequence x_0,x_1,… has strictly positive r-th forward difference on *every* ordered (r+1)-point subset, for one r≥2. Hold the first r−1 indices fixed and use j−1,j as the last two. The result is

    x_j − r x_(j−1) + A > 0,

where A is a fixed alternating sum of the first r−1 values. Let c=A/(r−1). Eventually x_J>c, and iteration gives x_(J+t)−c > r^t(x_J−c) for t≥1. This proves the exponential obstruction. It also shows why bases smaller than r cannot work: on sufficiently late consecutive last two indices the fixed early terms cannot pay for the −r coefficient. For all orders through R, the construction above attains rate R exactly. These bounds do not constrain a method that chooses its offsets *after* knowing the successful subset or uses a weaker sign guarantee than all subsets.

The [curried Pascal atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) suggests keeping the terminal coefficient and the whole signed response instead of just the absolute mass. Unlike a binary parity contact, this construction keeps mountain-shaped integer magnitudes. It still does not address the prime-2 leading wall or give the height-dependent estimates needed by [the deterministic Gilbreath reduction](https://arxiv.org/html/2607.08712v1#S1.SS4).

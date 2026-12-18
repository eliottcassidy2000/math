# A linear growth threshold for high consecutive-prime runs in every short interval

This sharpens the deterministic threshold in the [geometrically spaced high-run construction](https://github.com/eliottcassidy2000/math/blob/e38acf67c534ccf095365620f252faff9911f675/research/weil-gilbreath-fixed-depth-unbounded-increasing-prime-runs.md), then combines it with the [short-interval guarded-cluster argument](https://github.com/eliottcassidy2000/math/blob/92dc75cd121351371a4de83ee0b1299143d1c072/research/littlewood-gilbreath-fixed-depth-short-interval-hot-seam.md). No left-wall result follows.

## The sharp signed-fold threshold

Let x be positive, with x_(i+1)≥λ x_i, λ>1. At depth r≤λ the magnitudes of the binomial terms of the signed forward difference, read right-to-left, decrease:
```
T_j = binom(r,j) x_(i+r−j),
T_(j+1)/T_j ≤ (r−j)/((j+1)λ) ≤ r/λ.
```
Grouping consecutive terms in the alternating sum (or applying the finite alternating-sum bounds) gives
```
(1−r/λ) x_(i+r) ≤ Δ^r x_i ≤ x_(i+r).
```
Thus all signed differences up to order r are nonnegative, and the absolute folds D^r equal the signed ones there. If λ>r, consecutive entries at depth r have ratio at least λ−r. This replaces the sufficient exponential factor in the earlier triangle-inequality estimate by a linear one.

Both statements are sharp as uniform statements on arbitrary positive input. To approach the height lower bound, keep the last two input values 1 and λ and let all earlier ones tend to zero with successive ratios at least λ. The signed output tends to λ−r. If λ<r, this is negative, so a universal signed identity through order r is impossible. For ratio sharpness, use r tiny entries followed by 1, λ; then the two depth-r outputs tend to 1 and λ−r, respectively. If integer inputs are desired, rescale and approximate with rational values at ratios strictly above λ and pass to the same limit. These sharpness claims refer to signed identity and guaranteed ratio, not to a proof that the actual primes attain the extremizing templates.

## Actual primes at fixed depth, length, height, and growth

Fix a depth R, a run length L, a height H, a modulus q and a growth factor ρ≥1. Use K fixed forms, sufficiently many for [Alweiss–Luo](https://arxiv.org/abs/1707.05437) to supply at least R+L+1 prime values in *every* affine input interval of length C X^(21/40). Let M be divisible by 2q and every prime ≤K, with M>2H. Offer offsets M B^j, j=0,…,K−1, where the integer B satisfies B−1>R+ρ. As in the earlier high-run construction, CRT guards every unlisted offset inside the candidate span with a distinct larger prime. For any sufficiently large interval of length C X^(21/40), the fixed admissible forms yield ≫ X^(21/40)/(log X)^K good translations, and the prime values within an offered window are genuinely consecutive. The fixed candidate span is absorbed into C. Different translations can produce the same starting prime at most K times.

For *every* surviving subsequence, the successive gap ratios exceed B−1. The last gap in each depth-r window is at least λ^r times the first, where λ=B−1. The lower bound above is therefore at least (λ−r)λ^(r−1) times the first for r≥1, and exceeds H. The ratio of successive depth-r entries exceeds ρ, and all entries are divisible by q. Each row 0,…,R contains at least L such consecutive entries. Taking disjoint blocks loses only another fixed factor. This puts published high-run examples in every sufficiently large short interval with an explicit lower count, rather than merely somewhere in a dyadic interval.

The depth, ratio, and height remain fixed while X grows. The guards and all analytic thresholds still depend on them. This local construction does not estimate the moving depth required for a cap-two handoff.

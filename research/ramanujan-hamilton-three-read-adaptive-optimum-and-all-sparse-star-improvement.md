# Adaptive Hamilton prediction beats the exact static star at every sparse budget

2026-12-24. Answers the adaptivity question left by the [exact static arc-read optimum](https://github.com/eliottcassidy2000/each-problem/commit/423427576c7c8f344ca173388b6f5c630d3e33fc). This is fair independent labelled tournament prediction with squared loss, not exact recovery or an extremal Hamilton count.

Let n>=4, D=n(n-1), Y=H/EH, and m<=n-1. All signs on as-yet unread edges remain independent fair signs conditional on an adaptive transcript, since a deterministic choice depends only on the preceding signs. Write X_uv=-X_vu, +1 for u->v. The normalized degree-two Walsh wedge at a common vertex c is -2 X_cu X_cv /D. The [even-path Walsh support theorem](https://github.com/eliottcassidy2000/each-problem/commit/e2a35156cef9d1cd823630400b7846fb579c3626) says higher supports are disjoint even positive-length paths. In particular the entire conditional mean on a star plus at most one leaf-leaf edge contains only degree two: a Hamilton path can use at most two spokes, so no valid even support of size >=4 fits this graph.

## 1. Every sparse budget from three onwards improves strictly

Read d=m-1 spokes at a fixed hub 0, retaining their signed sum s. The conditional predictor is 1-(s²-d)/D, whose explained variance is 4 binom(d,2)/D². Choose the final edge using s:

* If |s|>=2, use another fresh spoke with sign y. Its exact conditional innovation is -2s y/D.
* If |s|<2, there are spokes of opposite signs because d>=2. Read the edge between a positive leaf i and a negative leaf j, with sign y relative to i->j. The wedges at i,j give exact innovation 2(X_0i-X_0j)y/D=4y/D.

In either branch y is a fresh fair sign, and there is no higher-degree term. The adaptive predictor on each terminal transcript is therefore explicitly known. By martingale orthogonality the final explained variance is

    [4 binom(m,2) + 4 E (4-S_d²)_+]/D²,

where S_d is a sum of d independent fair signs. This is strictly larger than the optimum static bank for every 3<=m<=n-1. In detail, the gain in units D^-2 is

    16 binom(d,d/2)/2^d                 if d is even,
    24 binom(d,(d-1)/2)/2^d             if d is odd.

The last formula depends only on the literal partial score and the existence of both signs. A hub-conditioning policy is not the same as a fixed graph even when its number of reads is fixed.

## 2. The three-read adaptive optimum is exact

For m=3, the value attained is 20/D², versus the static 12/D². For any adaptive policy, the first innovation is zero (no degree-one Walsh term). The second read produces at most one wedge, so its squared conditional innovation is at most 4/D². The third read touches at most two previous edges, and the sum of their signed wedge coefficients has magnitude at most 4/D. There can be no higher even monomial in a set of three edges. Thus its squared innovation is at most 16/D². Martingale orthogonality gives a universal upper bound 20/D². The strategy in section 1 attains it after either possible relationship between the first two signs. Randomization of the policy cannot improve the bound. This proves the exact adaptive optimum for n>=4 at m=3, not for all m.

For m=4,5,6 the last-switch construction gives scaled variance 33,46,67.5, compared to the static 24,40,60. These are lower bounds on the adaptive optimum.

## 3. Exact independent transcript replay

For n=4,...,7 at every 3<=m<=n-1, enumerate the 2^m transcripts and all n! permutations. With the final chosen edge determined by the first d signs, each compatible permutation contributes 2^q to the conditional H/EH numerator times n!, where q is its number of read forward edges; a permutation requiring a reversed read contributes zero. Unread arc probability is exactly 1/2 and path arcs are distinct. The resulting sum divided by n! equals the conditional predictor above on all 208 transcripts; the scaled variances are 20 (m=3), 33 (m=4),46 (m=5),67.5 (m=6). This replay uses actual Hamilton orderings, independently of the support identity.

## Structural crosswalk

The [old named Condorcet query budget](https://github.com/eliottcassidy2000/math/commit/0e81cb6ed20c523b853c56476000960b9d9a4c86) distinguishes adaptive and nonadaptive exact certification; here the analogous distinction applies to Bayes variance, a different objective. The [quotient distortion versus legality calculation](https://github.com/eliottcassidy2000/each-problem/commit/ce444f1d747587dffe605a09b6cfe8167844714b) keeps the actual signed contact before imposing a legal assignment. The adaptively chosen leaf edge has two wedges whose signs reinforce when the hub score cancels; a fixed observation graph forgets this condition. The [signed support and observer atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/2026-12-24-sparse-signed-support-and-almost-invariant-observer.md) records the general principle. The same cancellation idea does not supply a physical reachable-state measure for Collatz, nor does prediction solve any exact Hamilton count. Next: characterize optimal adaptive policy for m>=4, accounting for higher Walsh terms on read graphs that are no longer star-plus-one.

# When one biased hot mean identifies the entire time phase

Use the [hot-mean product](https://github.com/eliottcassidy2000/math/blob/553ceb814876726d585e4a1ead5b339ab01b780d/research/weil-gilbreath-biased-hot-phase-product-extrema.md). Write z=1−p in (0,1), r=1−2b with 0<|r|<1. Divide the limiting mean by s z b. For phase tau the result is the product of 1+r^(2^l)z^(2^k_l) over the increasing positions k_l of the zero bits of tau−1.

Suppose the first k bits have been fixed, with v of those positions allowed in the product. Factor out their known product. Let a=z^(2^k) and R=|r|^(2^v). Then the two possibilities for the next digit (allowing bit k in the product versus excluding it) have the following **exact extremal intervals**, i.e. their smallest closed containing intervals:
```
                                EXCLUDE                     ALLOW
r>0 or v>0             [1, 1/(1−R a²)]          [1+R a, 1/(1−R a)]
r<0 and v=0            [1−R a², 1]              [1−R a, 1/(1+R a)]
```
These intervals need not be filled. In either case they are disjoint exactly when **a+R a²<1**. Equality yields an explicit collision between the two different phases that meet at the common endpoint.

Proof in the positive case: every further factor grows when its allowed position moves earlier, and increases the product. Thus the smallest completion uses no further positions and the largest uses every position it can. Sum the product for all consecutive remaining positions using ∏_(i≥0)(1+x^(2^i))=1/(1−x), a consequence of unique finite binary expansion. In the negative case only the first allowed factor is negative in the sense of being below one. Given its position j, the least completion has that factor alone, and the greatest completion appends all later factors, giving 1/(1+|r|z^(2^j)). Hence at fixed lowest possible position the minimum and maximum are attained as shown, with the empty product also allowed if bit k is excluded. Comparing the facing endpoints yields a+R a²<1 in both cases.

## Global and eventual readout

In particular, if z+|r|z²<1 then **one exact mean identifies the entire phase**, by successive digit tests. All later tests satisfy the strict inequality because a≤z and R≤|r|. For p=1/3, b=1/4 this condition is strict: the initial comparison is 8/9<1. At the parameter equality z+|r|z²=1 the initial intervals touch. In the r>0 case, one colliding phase has only bit 0 allowed (tau=−1), and the other has every bit except 0 allowed (tau=2). For r<0 the touching endpoints are attained by tau=1 (all bits allowed) and tau=−2 (only bit 1 allowed).

For any fixed p and biased b, all levels past a sufficiently large k have strict separation, since z^(2^k) tends to zero. Thus once enough low digits have been supplied, the exact mean resolves the rest, even if intermediate interval hulls overlap. No injectivity claim is made from overlapping intervals alone. With finite measurement error the exact factored interval separation gives a digit-by-digit noise bound, and the gaps become very small at high k.

This is an identifiability statement for a synthetic cluster mean, not the all-cold probability or any observable of actual primes. The [exact-readout](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md) lens keeps injectivity separate from finite-noise stability. [Shared phase](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) requires the same low bits for every remaining factor. The [clock versus alias](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md) lens distinguishes a real collision from overlapping bounds.

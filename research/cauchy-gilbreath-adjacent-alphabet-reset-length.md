# The exact reset length for adjacent control symbols

[Littlewood's moving-cut theorem](https://github.com/eliottcassidy2000/math/blob/fe9a5f8bbacef3f147b3f02caa9d2513341439a8/research/littlewood-gilbreath-controlled-reset-alphabet-gcd.md) gives the minimum attainable image size for a fixed alphabet but does not make the synchronizing word shortest. For the adjacent alphabet {r−1,r}, r≥2, the exact shortest reset from the full cap [0,r−1] is **2r−3 symbols**, whether success means a singleton anywhere or specifically zero. An optimal word is (r−1) followed by r−2 copies of the two-symbol block (r,r−1).

## A named bottleneck forces the length

Write f_b(x)=max(x−b,b−x−1). The symbol r reverses [0,r−1] and never shrinks an image. The symbol r−1 can identify only the physical pair {r−2,r−1}, and hence can shrink by at most one. Immediately after an r−1 symbol the image is contained in [0,r−2], where the same symbol is a bijective reflection, so between any two shrinking symbols there must have been at least one r. This proves that at least r−1 shrinking symbols and r−2 separators are necessary. For attainment the first r−1 symbol produces [0,r−2]. On a prefix, applying r then r−1 acts as f_1, taking [0,h] to [0,h−1] when h≥1. Repetition achieves the bound and ends at zero.

## Exact survival under any word: first visits of a named cut

Use internal cuts i=1,…,r−1. Until killed at zero, the two symbols act on the cut labels modulo r as
```
r:      i -> -i
r-1:    i -> -1-i
```
(the absolute value rule is the same on these alive cut labels, and equality with the fold is the kill). For an arbitrary control prefix, forget kills temporarily and compose the displayed permutations to an affine map i→σi+c. Put z=−σc mod r. Precisely the initial cuts that have appeared among the successive z's are dead; reappearance has no additional effect. An r symbol reverses σ and leaves z fixed. An r−1 symbol advances z by −σ and also reverses σ. Thus the number of surviving **original adjacencies** is r−1 minus the number of distinct nonzero sites visited; for a subinterval, restrict to its named cuts. This is not the same as image cardinality: two surviving initial cuts can map to the same image cut. The exact size of the image is one plus the number of **distinct transported labels** of surviving initial cuts, because the consecutive initial states sweep the whole consecutive image with steps of size at most one. For this adjacent alphabet the affine permutation is injective on every surviving cut, so no two alive cuts coalesce as labels; here the two counts agree. In particular all states merge exactly when all their original cuts have been visited.

This is a finite control law, not a prime recurrence result. The [first-hit Collatz receipt](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md) is a useful structural analogy: keep the **first** marked visit and do not count a revisited state as a new repair. The same distinction matters for the [physical Rule 30 collar](https://github.com/eliottcassidy2000/abstract-structures/blob/ed03434675e312f9972902499b24a4b13d237e4d/abstract-concepts/rule30-physical-seven-layer-reset-right-rim.md), where a controlled reset and its occurrence are separate claims.

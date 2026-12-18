# Recovering a physical affine tape once its rational phase is known

The [rational phase decoder](https://github.com/eliottcassidy2000/math/blob/b202da6b201a97ebe3b355123b22ad18e7d0ef41/research/gilbreath-wheel-rational-phase-weighted-crt-decoder.md) recovers D=(V−U)/h but cannot in general identify the gap heights. There is a sharp side-information threshold: in the fixed ordered mask-23 tape, knowing the common block total T=4(U+V) and the positive drift h suffices, and knowing T when h is unknown leaves a single interval of scale parameters with explicit congruences.

Write D=a/b in lowest terms with b>0, and require distinct positive even heights and a positive even drift. Since (V−U)/h=a/b, set h=bj and V−U=aj with positive integer j. Put S=T/4. The only possible lifted heights are
```
U=(S−aj)/2, V=(S+aj)/2, h=bj.
```
They are positive even exactly when S is an even integer, |a|j≤S−4, and aj≡S (mod 4). The drift is even exactly when bj≡0 (mod 2). Any extra required drift condition, such as 30|bj, is another linear congruence in j. This gives an exact arithmetic progression intersected with an interval: CRT (including gcd tests) counts all lifts without scanning them. If a=0 there are no distinct-height lifts. If the drift is known, j=h/b is fixed, yielding unique heights whenever the tests pass. A single phase ratio without the block total cannot fix either the common translation or the scale.

Conversely if the **peak** rather than total is known, say max(U,V)=L, the lifts are determined by U,V=(L−|a|j,L) in the sign order of a. Require L a positive even integer, 1≤j≤(L−2)/|a| and |a|j even, together with bj even or the desired drift congruence. Under the exact height-18 classification (initial pair 12,18) even this interval collapses to at most one candidate after requiring difference six. The phase then uniquely determines h if it exists. These are marked reconstruction statements, not guarantees that arbitrary reconstructions pass the small-prime wheel or occur in actual primes.

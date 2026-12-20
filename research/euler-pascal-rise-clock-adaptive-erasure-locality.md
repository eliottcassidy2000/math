# The adaptive erasure frontier survives tiny local intervals

The [one-erasure adaptive span frontier](https://github.com/eliottcassidy2000/math/blob/5f7fdb97886ab50db33a02908d6b62933c94916f/research/gilbreath-pascal-rise-clock-adaptive-erasure-span.md) can be sharpened by capping individual interval length on the same 12-bit fixture:

| Maximum length | Fewest attempts | Best worst-case span at that attempt count |
|---|---:|---:|
| 1 | impossible | impossible |
| 2 | 6 | 7 |
| 3 or more | 5 | 8 |

In particular the globally optimal worst-case span 7 survives with length 2. To save one attempt, one interval reaching a third coordinate is indispensable. This contrasts with [fixed banks against a silent wrong answer](https://github.com/eliottcassidy2000/math/blob/fcfde4df652ba0def8eb53042b4fecdeef4ea133/research/euler-pascal-rise-clock-noisy-bottleneck-span.md), where length 2 is impossible at every bank size.

For length 1, erasing coordinate 12 conceals the terminal-toggle witness, which differs from the actual word only there. The explicit six-attempt and five-attempt upper strategies in the linked adaptive proof already use maximum lengths two and three, respectively. Their span optima are global, so it remains only to rule out five attempts at maximum length two, even with no span constraint.

Replay the linked adaptive recurrence, filtering E at construction by `r-l<=2` in its zero-based inclusive/exclusive variables. Compute its `solve(0n,5,10,[])` once and verify that it returns null. Span 10 is a redundant limit when each of at most five attempts costs at most two. The recursion checks both erase and admitted-success branches; once the sole erasure is spent, it exactly solves the remaining fixed set-cover instance. On the actual accepted branch all successful answers equal their reference; answers disagreeing with the reference can be rejected immediately because errors other than announced erasures are excluded. The cost includes the erased attempt.

This strengthens the finite parity readout only. No claim is made about the raw prime-gap row.

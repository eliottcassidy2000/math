# Terminal order for the e=2 clock is read by the binary digit sum

At fixed p≥5 in the minimal-field e=2 rotation family, write F=AGL₂(F_p) and J for the fixed complete companion. The [ordinary timer recurrence](https://github.com/eliottcassidy2000/math/blob/d1602d837d126cb9de383c6e2752f1f86b4b9825/research/shannon-perfect-rotation-e2-ordinary-countdown-affine-binary-carry.md), with [the final deposit correction](https://github.com/eliottcassidy2000/math/blob/de1e3918392c02cdf5fa60f7a0c3f7f38a4c31d3/research/euler-e2-timer-last-block-delay-and-carry-clock.md), gives the completed group J×(F^T⋊P), with P one Sylow two-action per distinct binary size in T.

Write s₂(T) for the number of ones in the binary expansion. The Sylow two-action on 2^a leaves has order 2^(2^a−1), by its binary wreath recursion. Multiplying the actions for occupied sizes shows that P is a Sylow 2-subgroup of S_T (its order is 2^(T−s₂(T)), the two-part of T!), and
```
|G_terminal(T)| = |J| · |F|^T · 2^(T−s₂(T)).
|G_terminal(T+1)|/|G_terminal(T)| = |F| · 2^v₂(T+1).
```
The second identity is the exact trailing-ones law, s₂(T+1)−s₂(T)=1−v₂(T+1). In particular the terminal order strictly increases even though the [same first complete rung can have arbitrarily many heights](https://github.com/eliottcassidy2000/math/blob/66aba311e0022e1b595d975b058835e63b497699/research/riemann-e2-completion-collision-ruler-plateau.md). The endpoint sizes have linear log growth with a digit-sum fluctuation, unlike the [split ternary cubic endpoint law](https://github.com/eliottcassidy2000/math/blob/47d4829ab845683e70ea7c9fb00f1de40e82a836/research/shannon-split-ternary-terminal-group-order-cubic-law.md).

There is also a very short terminal decoder: after removing J's fixed contribution, the nonabelian composition ledger has exactly T copies of PSL₂(F_p); F supplies one per leaf and P supplies none. If exactly one ledger entry may be missing, record the parity of T and it distinguishes the two adjacent candidates. One-erasure ambiguity can actually occur for adjacent heights on the same plateau, for example T=2 and 3 which both first become complete at rung six.

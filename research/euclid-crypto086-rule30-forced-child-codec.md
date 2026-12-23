# Rule30: exact forced-child codec roughly halves every saved path

Rotation 112/223, 000086 tree d950f6f6b2c23ccd219f243c85a2edc62ca48c24. Manifest title only. Independent finite combinatorics, no cryptographic construction.

## A local adaptive locator theorem
At an internal pair state (a,b), calculate the canonical solution c of D c=a OR b. The two children are (b,c) and (b,not c). To determine if a child itself is internal, read the parity of b OR c (or b OR not c); even means internal. The two parity bits differ by parity of the zero set of b. Hence if that parity is odd, exactly one child is internal. If it is even, either both are internal or neither. This statement is exact, not a randomness assumption.

For a known existing branch path of length n, every chosen child before the final edge is internal. At an ancestor with just one internal child, omit the choice bit; at an ancestor with two internal children, retain it. Store the final edge's choice explicitly (whether or not the endpoint is terminal). The decoder, given the named starting pair and n, recomputes these parity tests and consumes a bit only when necessary. By induction it reconstructs every original branch and all temporal pairs. The exact payload length is 1 plus the number of two-internal-child decisions among the first n−1 steps. Encoding/decoding takes O(n) child computations, unlike global depth-rank enumeration.

This is not a proof of global best compression: deeper survival constraints can force additional choices, and rank codes can be shorter for finite thin frontiers. It is locally optimal if the only information used is the immediate distinction between internal children: both such children must be distinguishable at that step; a forced child requires no bit. The last-bit convention works uniformly for unknown terminal status.

## Exact verification on six trunks
Read the saved active checkpoints following their latest completed passes. Every next path and best path independently encoded, decoded and compared exactly. Counts below exclude the final edge from either forced or two-way counts; one final bit is stored.

| root | next raw length | next coded bits | best raw length | best coded bits |
|---|---:|---:|---:|---:|
| 31464 | 227618 | 114042 | 308896 | 154423 |
| 48677 | 216860 | 108387 | 218815 | 109325 |
| 118043 | 152144 | 76415 | 246219 | 123386 |
| 16360 | 17007 | 8357 | 23169 | 11450 |
| 24659 | 33036 | 16420 | 36675 | 18160 |
| 22674 | 14275 | 7128 | 20390 | 10193 |

For the longest root, current/previous-best raw paths share 134520 prefix bits, compressed streams share 67274 bits. Coding that shared part once reduces **536514 raw path bits to 201191 exact payload bits**, or 25149 rounded bytes before metadata. The shared-prefix code and rank code are compatible techniques, but we do not count their savings twice.

In root48677, a new exact resumed cap extends its best witness from at least200141 to219980 overall horizon (still not full tree). Root118043 now reaches247537. Both 5.1-billion-node task passes are recorded without double-counting old replays; neither finished. The six pending trunk scans continue.

Replay: [C++ codec with verified decode](https://github.com/eliottcassidy2000/math/blob/ff7afde3b058397f6ae24a840f9e1c2c1514eb9b/research/euclid-crypto086-rule30-forced-phase-codec.cpp). Snapshot data is local; source tests whatever checkpoint is present. Exact recovered paths use no probabilistic decode.

## Three niche roots and peer link
* [Masked gap count versus marked run-end phase](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-masked-gap-count-versus-run-end-phase.md): counts alone lose actual source positions. Here the decoder uses the actual ordered prefix, not simply the number of forced edges.
* [Inverse-collar bias kills finite mixing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-inverse-collar-bias-kills-finite-mixing.md): exact mixing requires a distributional assumption. Our observed near-half code sizes are sample facts; the codec is deterministic and exact even if phase frequencies are biased.
* [Predicted period late-source budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-predicted-period-late-source-budget.md) makes a necessary condition local to its carrier; the codec similarly prices a necessary survivor read, not actual fixed-center periodicity.
* Peer Gilbreath cap14/17 closure just showed named branch capacities and exact marked-path accounting. A comparable parity test here drops deterministic branch bits, not the mark itself. The new peer six-chart theorem's dyadic-only determinant obstruction also echoes the two-way same/odd parity hinge.

No claim that a codec solves any of the Rule30 prizes. Next 087.

# Pooling disjoint Pell relay banks: exact fixed distance and a feedback criterion

The [dyadic banks](https://github.com/eliottcassidy2000/math/blob/c9c7594dd20ff24f2bde20f349fa2791754ef056/research/collatz-pell-disjoint-dyadic-relay-banks-and-faults.md) pay for faults by decoding separate banks. They need not be used in blocks. Fix the branch and all nuisance phases, with target digit x in Z/q for odd prime q≥5. At each available physical prime-power read, either the digit is read injectively, or the read has exactly the fibers of the reflection x↔c−x. This is the exact square-observer model for a constant-period bank: a signed reflection identity at a prime power pairs every phase with its partner, not just the first pair used to detect it. Different ordered banks may share centers; the same prime is not counted twice.

## Fixed reports

For any chosen bank of n reports let m_c be the number of folded reports with center c; injective reports are counted in n but not in m_c. Then its minimum Hamming distance is exactly
```
                         n − max_c m_c,
```
with max 0 if all reports are injective. A pair of distinct digits agrees precisely at its sum-center, and every center is realized by a pair of distinct digits. Hence to correct t errors and s flagged erasures put d=2t+s+1. If the inventory has I injective reads and M_c folds of each center, then n≥d is feasible if and only if
```
                    I + sum_c min(M_c,n−d) >= n.
```
This is also an exact least-prime-ceiling test: discard inventory above the proposed ceiling and apply the same count. In particular d reports require d injective reads. If there are fewer injectives, d+1 reports suffice exactly when I plus the number of available distinct fold centers reaches d+1. No whole-bank majority is needed in either case.

## When three adaptive reads correct one lie

There is a qualitatively different use for a singleton of a folded report. With no repeat of a physical read, three reads correct a single arbitrary false report precisely under one of these conditions:
* at least three injective reads;
* exactly two injective reads and at least two distinct folded centers;
* exactly one injective read and **every** center is available.

There is no such three-read protocol without an injective read. These are statements about the indicated pool of entire folded or injective phase addresses, not about bit packets or phase tests that return an additional address.

Proof of sufficiency: three injective reads can use majority. With two injective reads, if their decoded digits disagree, the last read is reliable, so choose a folded center different from the sum of those two digits. With one injective read, use it first and call its answer x. Next use the fold of center 2x, whose x-fiber is a singleton. If this second answer agrees with x, x is the only possible digit. If not, at most three candidates remain: x and the at most two digits in the indicated fiber. All have spent their lie. Choose a new center avoiding all pair sums. The second center is already one of these sums if that fiber has two elements; if it has one, there is only one sum to avoid, plus the used center. Thus q≥5 is ample.

For necessity, starting folded lets the adversary leave two distinct digits after the first answer and split the remaining two replies between their true answers. Start injectively instead. Whenever its answer is x, a second folded read **must** have x as a singleton. Otherwise choose the coherent answer at the second read. A rival y shares that fiber; x has used no lie and y has used one (on the first answer). Whatever the last query, delivering y's true reply is consistent with both. With only one injective read, every singleton center must therefore be present. With two injective reads but only one center, choose x outside that center's singleton (if there is no fold the pool already lacks a last third read). The second read is forced to be injective; let it report x's reflected rival. The two candidates have both spent the lie, but the only remaining folded center collides on them. This proves necessity.

Thus even a single injective read can support the information-theoretic lower bound of three replies, if the inexpensive folds span all singleton positions. Whether a particular unshifted prime inventory supplies all those centers is a separate arithmetic test. These results use only the relay observer and do not assert a bound on the prime-power sizes or progress on Collatz convergence.

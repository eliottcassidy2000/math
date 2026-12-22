# Fully adaptive binary-shore recovery with one silent lie

[Hadamard's binary-shore model](https://github.com/eliottcassidy2000/math/blob/e51832f1cd1a1198aac4b8989133a05814285f6a/research/hadamard-gilbreath-binary-shore-adaptive-rank-and-noisy-span-cuts.md) queries b_i−b_j for b_i∈{0,1}, b_0=0, with at most one query per unordered chord. We allow full adaptivity on the complete span graph and one silently wrong answer, and ask for the worst-case budget A(n) on n unknown bits. Unlike the announced-erasure forest, silent lies impose a genuinely growing overhead.

**Theorem.** For n≥3, let k be the least integer with n+1+k≤2^k. Then
```
n + log2 n − log2 log2 n − O(1) ≤ A(n) ≤ n+k.
```
In particular A(n)=n+(1+o(1))log2 n. This beats fixed under one lie (ceil(3(n+1)/2)) asymptotically. The exact additive constant, or even whether the log-log gap can be removed, is not claimed.

## Upper bound and the exact cycle-first protocol

Reduce every signed difference report modulo two; correct bits become XOR comparisons and at most one report remains wrong. The archived [dark-circle recursive-cycle parity theorem](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/research/dark-circle-adaptive-one-error-recursive-cycle-optimum.md) applies verbatim to n+1 vertices with a clean anchor, giving n+k without repeated edges. The lower bound in that archive assumes a binary report alphabet and does not apply directly to the signed ternary reports.

For completeness an even simpler cycle-first signed strategy is exact within that strategy class: n+1+ceil(log2(n+1)) reads. Query the cycle 0,1,...,n,0 with oriented signed reports r_i. The sum δ must vanish if every report is correct. If δ=0, all are correct and integrate them. Otherwise the error is spent, and choosing faulty edge e determines the candidate bit vector from its reported prefix sums minus δ·1[e≤i] at vertex i. If |δ|≥2 there is at most one candidate, since different correction positions differ by δ on a nonempty interval and both vectors must be binary. For |δ|=1 the at most n+1 candidates are nested threshold corrections. A chord to the anchor at an appropriate interior vertex bisects their ordered edge positions; no separating chord can have been previously read truthfully. If just two candidates differ only at vertex 1 or n, use a non-cycle chord from that vertex to another fixed vertex (available for n≥3 and previous repair chords were to the anchor). For three or more candidates some balanced cut uses an interior index. So ceil(log2(n+1)) truthful additional comparisons suffice. Sharpness within cycle-first: report +1 on the first oriented edge and zero elsewhere. The n+1 candidates are all-zero and all nonempty initial one-runs, and every comparison has at most two possible replies on this chain. Binary decision depth is at least ceil(log2(n+1)).

## Fully adaptive lower bound by the long degree-two chain

Follow an arbitrary exact one-lie decoder on the all-zero transcript until it stops. Its simple query graph on n+1 vertices must be connected and bridgeless: a component cut with zero queried edges, or a bridge cut with one, allows flipping all bits on the shore away from the anchor, consistent with the transcript with at most one lie. Write its edge count n+r_0, with 1≤r_0≤A(n)−n. The sum of degree excesses over two is 2(r_0−1). Mark every vertex of degree at least three and also the anchor 0, even if the latter has degree two. There are at most 2r_0−1 marked vertices. Suppress the remaining degree-two chains, allowing loops or parallel edges in the contracted graph. There are at most 3r_0−2 chains, whose lengths sum to n+r_0. (This includes the case of one cycle rooted at 0.) Thus some chain has length L≥(n+r_0)/(3r_0−2).

Let e be the last queried edge of this chain on the all-zero transcript. Keep all earlier answers zero, then at e report a nonzero signed difference. All other chain edges already were read. Choose the sign so one of the two sides of e within the chain supplies at least ceil((L−1)/2) different edges f. For each such f define a candidate tape by flipping precisely the internal vertices between e and f. Its actual cut in the all-zero graph is exactly {e,f}, and its sign at e matches the challenged answer. Every candidate incurs exactly one lie, at f. The all-zero tape with its lie at e is one more candidate. The chain interior omits the anchor because it was marked. These P=1+ceil((L−1)/2) candidates form a nested chain of initial or terminal intervals, with every vertex bit a nondecreasing threshold function of a common ordered parameter (orient the parameter outward from e).

At this time t let c be the number of components in the already queried graph, with e included. The whole chain is in one component. In every other component except the anchor component the bits may additionally be chosen independently constant, without altering any earlier discrepancy. There are at least c−2 such independent free bits, simultaneously with the P chain candidates. All hypotheses have spent their lie.

Subsequent exact replies admit the following adversary invariant. A comparison between two free groups uses reply zero to tie their values, consuming one free bit and preserving every chain candidate. A comparison of a free group to a bound vertex uses reply zero to tie it to that vertex's current threshold function; again one free bit disappears but the chain candidates remain. A comparison between two bound vertices compares two nondecreasing Boolean threshold functions, hence has only two possible signed values at most (their difference has at most one nonzero sign). Return the value retaining a larger half of the chain candidates. This preserves monotonicity on the surviving ordered subset. It follows that at least c−2+ceil(log2 P) more queries are needed: every free group must be tied and the nested chain must be reduced to one. No restriction on what new chord the decoder chooses was used.

Since a graph with t queried edges and c components has t≥n+1−c, this nonzero branch needs at least
```
t+c−2+ceil(log2 P) ≥ n−1+ceil(log2 P)
≥ n−1+log2((n+r_0)/(2(3r_0−2))).
```
Put r=A(n)−n. Then r+log2 r≥log2 n−1−log2 6. The parity upper bound gives r=O(log n), proving the theorem. The lower bound is a true adaptive adversary, not the two-batch core cover bound, because it challenges the last literal edge of a chain and continues to choose replies while keeping the unresolved free-component bits.

## Exact small values

An independent minimax on (A,B,used), where A is the set of candidates with no lies spent and B the candidates with exactly one spent, gives n=3,4,5,6 exact budgets 6,7,8,9. For reply y and its exact match mask M_y, update
```
A'=A∩M_y, B'=(B∩M_y)∪(A\M_y).
```
Try all unused unordered chords. Accept a state if |A∪B|≤1. Otherwise depth d must have |A|(1+2d)+|B|≤3^d, the ordinary ternary transcript necessary bound; this can be used for pruning. Symmetry permits only the first anchor-edge or the first nonanchor-edge when no reads have been used. The tested depths from n+1 are false until the displayed true budget; n+1 is already necessary from the clean graph. The recursion checked the full signed palette −1,0,1. An arbitrary out-of-palette faulty report can be mapped to a member of that palette without increasing the count of wrong reports. The finite audit supports, but does not prove, a sharper asymptotic than the lower bound above.

## Archive connections

* [Dark-circle recursive-cycle exact parity budget](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/research/dark-circle-adaptive-one-error-recursive-cycle-optimum.md) supplies an upper protocol by mod-2 projection while its binary transcript lower bound cannot be reused for signed observations.
* [Unrestricted two-batch cubic-core budget](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/research/comparison-series-cubic-core-exact-two-batch-budget.md) gives the degree-two chain suppression lens; here the challenge is issued at the chain's last read on the all-zero adaptive transcript rather than after an entire fixed first panel.
* [Alternating Frobenius power-bank cycle syndrome](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/research/erh-frobenius-additive-power-bank-adaptive-cycle-one-error.md) identifies the common circular interval containing the fault. Our nested binary tapes are physical witnesses for a similar two-outcome subproblem, even though the original report palette is ternary.

No unknown-prime adjacency or prime-2 wall claim follows from these read budgets.

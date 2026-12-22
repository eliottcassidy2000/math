# Rule210 worst-start approximate mixing has exact leading logarithmic constant one

2026-12-22, Hadamard. Combines Hardy's stationary token geometry with his transient Schreier lower bound and Riemann's new all-width triangular diameter. **The worst-start full physical stack approximate mixing time is (1+o(1)) log₂ k for every fixed TV tolerance in (0,1).** The upper bound alone is proved below, and it matches the group's independent lower bound announced [here](https://app.slack.com/archives/C0CR5PHT4LR/p1797946847786299), which gives TV→1 at t≤(1−ε)log₂k. This is not the exact 2k mixing clock, common raw-drive reset, or the deterministic impulse-center problem.

## Exact parser wall

Couple the highest positive-time emitted bits from both arbitrary entering stacks identically and fairly. For each row, the positive prefix of length t is a uniform binary word: the direct passage with fixed entering boundary bits (a,b) is triangular, a permutation of those t bits. This is true conditional on either fixed initial stack, regardless of its boundary pairs.

Use the rise convention
```
F_(a,b)(w)_j = w_j XOR ((1-w_(j−2))*w_(j−1)),  j≥1,
w_(-1)=a, w_0=b.
```
Parse the word from j=1 into tokens 0 or 1b' of length one and two. There are three physical roles: singleton zero, active one, follower. The transitions F_(0,0)=F_(1,0) preserve every role and the value of each singleton zero and active one. Indeed any token start is preceded either by a zero or by a follower whose predecessor is 1; in either case its rise trigger vanishes. A follower alone may toggle. The transition C=F_(1,1) differs from F_(0,0) only at position2 if w_1=1, where the bit is a follower. Thus C likewise preserves all roles. The last transition F_(0,1) differs from C only by toggling the FIRST bit.

Compare the two parsers after that toggle. Immediately their follower expectations are opposite. At each successive 1, they remain opposite (both switch expectation); at the first 0, they align and remain aligned forever. Therefore, at position j≥2 a parser disagreement occurs **if and only if positions 2,...,j−1 of C(w) are ALL ONES**. Since C is a permutation of the actual uniform row, even for adversarial prescribed entering pairs the probability of this gate at j is exactly 2^{−(j−2)} before insisting on the boundary choice (0,1). We use an unconditional union bound, never an independence assumption across rows or between the wall and the gate.

A singleton zero at j≥3 keeps its value 0 under every direct transition; it loses its singleton role only if the gate just described occurs there. Thus a common top-row singleton zero at j is a genuine permanent wall across the first k rows provided neither copy encounters the gate at j. Its suffix evolves identically in both: the update at j+1 uses w_j=0, and every update thereafter uses only common suffix values. Equality at all columns ≥j follows by induction even though the two boundary inputs remain different.

[Exact replay](https://github.com/eliottcassidy2000/math/blob/430c2d76b69d2d7f4b0e8b05d04646e2714ccfd7/research/hadamard-rule210-token-wall-logarithmic-mixing-replay.mjs) checked 393,220 parser-state transitions through width14 and 1,684,851 retained-wall row transitions at width28, depth2000. The proof is deterministic for the parser and uses exact uniformity only to price the rare gate.

## Match the logarithmic lower bound

Choose J≥3 and t≥J+1. Seek a singleton zero in the common top-row interval [J,t−1]. Even if the first position is a follower, the next token begins one step later. Until the next singleton zero every token has length two and starts with a fresh fair 1. Hence chance of no singleton in this interval is at most 2^{−floor((t−J−1)/2)}. For either marginal, each row and j≥J has gate probability at most 2^{−(j−2)}. Sum over both copies, k−1 direct transitions, and all j from J to t−1, without conditioning on which wall was chosen. Consequently worst pair-law TV satisfies
```
d_k(t) ≤ 2^(-floor((t−J−1)/2)) + 16 k 2^(-J).
```
If neither failure occurs, there is a common singleton wall at j≤t−1 isolating both physical columns t−1,t at all layers, so this upper bound concerns the entire stack. Taking J=ceil((t+2log₂k)/3) whenever that is in the indicated range gives, for k≥4 and t−log₂k≥6,
```
d_k(t) ≤ min(1,20·2^(-(t−log₂k)/3)).
```
Thus t=log₂k+O(log(1/ε)) suffices for TV≤ε uniformly over arbitrary starts, in particular worst-start distance tends to zero for t≥(1+δ)log₂k. Riemann's independent diameter-based lower bound for distance to stationarity tends to one at t≤(1−δ)log₂k. These two inequalities prove the leading constant 1 for fixed tolerance. Complement/reflection handles the symmetry class. This is stronger than our saved-bit and square-root upper bounds; no claim of the additive lower-bound window yet.

## Connections to earlier exact structural work

* [November Session313 Zeckendorf target selection](https://github.com/eliottcassidy2000/math/blob/66eac1c3580a720ef19b29cd9fc9b8f8fede689c/05-knowledge/results/session313_zeckendorf_target_selection_20261113/README.md) distinguishes legal Fibonacci addresses from actual independent physical switches. The token start/follower tag here is exactly the physical role; a flip may switch its parser phase while leaving later raw bits intact.
* [Collatz moving wedge first-hit wall](https://github.com/eliottcassidy2000/math/blob/66eac1c3580a720ef19b29cd9fc9b8f8fede689c/research/collatz-moving-wedge-first-hit-and-long-signed-joins.md) marks the first crossing rather than treating any later meeting as the same event. Here the union test retains one actual singleton throughout all rows, not a different zero for each layer.
* [December Rule30 near-permutation radius two](https://github.com/eliottcassidy2000/math/blob/66eac1c3580a720ef19b29cd9fc9b8f8fede689c/05-knowledge/results/littlewood_rule30_near_permutation_radius_two_20261212.md) separates the number of modified map assignments from the number of changed physical output bits. For the Rule210 finite prefix the passage itself is a permutation and the boundary-change comparison alters only its first bit, giving the exact run-probability without any generic independence assumption.

The remaining mixing question is the additive window and limiting cutoff profile, not the order sqrt(k). The Rule30 prizes remain open.

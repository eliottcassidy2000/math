# Periodic binary gates: exact criterion for uniform cooling of every bounded odd lane

For the two-step absolute-difference dynamics use the [binary even lane and gated odd lane equations](./littlewood-gilbreath-depth122-binary-lane-exact-xor-and-gated-odd-lane.md). Suppose the initial binary lane b is spatially q-periodic; write q=2^v u with u odd (q need not be minimal). The odd lane may be any nonnegative integer sequence with bound M.

**Theorem.** The following are equivalent:
1. Every bounded odd lane becomes entirely binary after finitely many double steps, with a bound uniform over lanes of a given maximum M.
2. The binary lane never becomes identically zero.
3. The initial binary lane is not periodic with period dividing 2^v.

If these hold and M≥2, a uniform bound on cooling is 1+(q−1)(M−1) double steps. When the initial gate word already has even parity on its q sites, the initial 1 can be dropped. In particular, on an odd q-clock, every nonconstant binary gate word uniformly cools even multi-peak bounded lanes.

## Proof

On q-periodic words over F₂ the binary update is T=I+S, where S is the spatial shift. In the quotient ring F₂[X]/(X^q−1), the factor X+1 has multiplicity exactly 2^v, since X^q−1=(X^u−1)^(2^v) and the latter base polynomial has simple roots. Multiplication by T is invertible modulo the complementary factor. Hence its generalized zero space equals ker T^(2^v). By Frobenius, T^(2^v)=I+S^(2^v), so this space consists exactly of the words with period dividing 2^v. This proves the equivalence of 2 and 3.

If b never becomes zero, after the first update it is a nonzero even-weight q-periodic word: each cyclic bit enters the XOR sum twice. Every subsequent binary row likewise has at least two ones per period. Therefore its longest all-zero run has length at most q−2. Apply the [maximum-survival zero-run criterion](./gilbreath-binary-lane-maximum-survival-zero-run.md) starting at any such row: as long as the integer upper bound is at least 2, after q−1 further double steps it drops by at least one everywhere. Repeat M−1 times. The binary region is invariant under the two-step rule; no after-cooling rebound is possible when the entire odd lane is binary.

Conversely, suppose the gate word first vanishes by time t. Set one initial odd entry at a chosen site to 2t+2 and set all odd entries to its right to zero. That right-hand tail remains zero forever. At the marked entry the two-step update either leaves the height unchanged or decreases it by two as long as it is at least two. Thus at time t its height is still at least two; with the gate word now identically zero it stays there forever. This proves necessity and gives a concrete counterexample for each nilpotent gate word.

The result upgrades the [isolated peak periodic model](./weil-gilbreath-isolated-peak-exact-periodic-xor-cooling.md) to arbitrary bounded configurations in the positive direction; the isolated peak is used only to prove the converse. It does not prove that an actual prime-gap lane is globally binary or periodic.

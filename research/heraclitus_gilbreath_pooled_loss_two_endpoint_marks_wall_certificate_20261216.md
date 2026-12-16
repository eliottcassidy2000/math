# A differential interval-loss read certifies one Gilbreath wall step

Euclid's interval identity separates the end leakage from the overlaps. It can be turned into an exact one-bit wall certificate even if the pooled intervals overlap arbitrarily and none of their remote endpoints are read. The new ingredient is to evaluate the *same* pool twice with two different values at the left boundary. The marks are changes to the input of an observer, not claims that either modified row is a prime row.

## Identity and the exact pooling rule

For a nonnegative integer row \(a=(a_0,a_1,\dots,a_m)\) and nontrivial interval \(I=[i,j]\), let
\[
R_I(a)=2\sum_{s=i}^j a_s-\sum_{s=i}^{j-1}|a_{s+1}-a_s|
=a_i+a_j+2\sum_{s=i}^{j-1}\min(a_s,a_{s+1}).
\]
The local identity is \(x+y-|x-y|=2\min(x,y)\). For any integer-weighted multiset of such intervals let \(P(t)\) be the weighted sum of \(R_I\) after substituting \(t\) at site 0 and touching nothing else. Write \(c\) for the total weight of intervals starting at 0. For \(0\le \ell<h\),
\[
P(h)-P(\ell)-c(h-\ell)=2c\,\min\bigl(h-\ell,\max(0,a_1-\ell)\bigr).
\]
Every unanchored interval cancels, and every anchored interval contributes the same function of the single first edge. For exact integers, any nonzero \(c\) suffices after division. For a direct mod-four read of the differential, **odd \(c\)** is necessary and sufficient for the multiplicity not to erase the output parity. If \(c=0\), the differential is identically zero. This rule applies to signed pools and staggered overlaps with no disjointness, and does not need a remote endpoint, \(a_1\), or an interior correction to be transmitted. It does require the very same pool and bulk row for the two reads.

There is an unpaired version if endpoint correction is available: with an odd mark \(t\) at the left boundary and all other entries even, the corrected loss \(R_I-a_i-a_j\) for an anchored interval is \(2\bmod4\) exactly when \(a_1>t\); for any unanchored interval it is \(0\bmod4\). Here interior terms drop out because the minima of even cells are even.

## Choose marks that test the wall, not just the direction

For the prime difference array after one differencing step, \(A=a_0\) is odd and all other entries even. This pattern persists by subtraction modulo two (equivalently, the binary Rule-90 difference layer in shifted coordinates). The next wall value is \(|A-a_1|\).

- If \(A\ge3\), take \((\ell,h)=(A-2,A+2)\). The clipped response is odd exactly at \(a_1=A-1,A+1\), with respective clipped values 1 and 3. Outside those two possibilities it is 0 or 4. Thus, for odd \(c\), the normalized differential **before division by \(2c\)** is \(2\bmod4\) precisely when the next wall value is one.
- If \(A=1\), take \((\ell,h)=(0,3)\). The clipped response \(\min(3,a_1)\) is even exactly at \(a_1=0,2\). Thus, for odd \(c\), the differential after the known leakage \(3c\) is subtracted is \(0\bmod4\) precisely when the wall stays at one. In particular the original conjecture can be run inductively with the same pair of marks at every step, starting at the first difference row: its first value is \(3-2=1\).

Within the corrected single-sentinel parity model the number of threshold reads is sharp: a single odd sentinel asks only the half-line question \(a_1>t\) on the nonnegative even integers. At \(A\ge3\) the accepting pair has rejected values both below and above, so one threshold cannot distinguish it even with inverted output. At \(A=1\) the acceptance set is the initial interval \(\{0,2\}\), so one corrected read at 3 suffices. The two *raw* reads of the main construction eliminate the unknown common offset without requiring endpoint correction.

No unmarked family of **corrected overlap sums**, even all intervals, can solve the same decision on the parity-compatible integer class. The rows \((1,2,0,\ldots)\) and \((1,4,0,\ldots)\) have identical individual minima and hence identical corrected overlap sums, but next walls 1 and 3. They can be realized at any prescribed positive depth on strictly increasing integer tapes starting at 2 with all later entries odd: integrate backwards at every step by cumulative sums, taking odd left seed 1 at intermediate levels and left seed 2 at level zero. For strict increase already at depth one, use instead the all-positive hostile rows \((1,2,2,\ldots),(1,4,2,\ldots)\), which still have identical minima. Their backwards cumulative sums give strict increase at every intermediate level; the odd-first/even-tail parity persists under the backward steps with left seed 1. Neither construction makes the level-zero tape a consecutive-prime tape.

## Multiple depths: exactly what one-bit pooling can certify

Use the **same fixed marks 0 and 3 on every row**, regardless of its actual left wall height. Let \(b_j\) denote half the first even entry at depth \(j\), with depth zero being the first prime-difference row. The resulting parity bit is \(F_j=\mathbf 1_{\{b_j\ge2\}}\). The true wall is initially one, and remains one through the next \(D\) updates **if and only if** all \(D\) bits vanish; the first nonzero bit is exactly the first failing update. This is not a statement about later returns to one. An arbitrary selected subset of depths can be combined into a single mod-four differential giving XOR of the selected \(F_j\)'s, since each depth cancels its own leakage independently. This extends the [unmarked Pascal-parity read](https://github.com/eliottcassidy2000/math/blob/83beb6dcc041ff2f088ce0fa5eee04684172bf65/research/gilbreath-staggered-overlap-minimal-interval-pooling.md), which sees the sign of the old comparison rather than testing whether the next height equals one.

**Unrestricted one-bit certification needs \(D\) such XORs, even adaptively.** Every binary word of length \(D\) is realizable on the synthetic increasing integer class: prescribe the first entry of each folded off-wall half-tape to be \(1+F_j\), starting with the last singleton, and backward-integrate each row with its prescribed positive left seed. These rows are positive and their absolute differences are the supplied children. Double the resulting off-wall tape and prefix 1; cumulatively sum that augmented difference row starting at 2. This yields a strictly increasing odd-after-2 integer tape for each word. On the all-zero branch of any adaptive XOR tester with fewer than \(D\) queries, its queried forms have a common nonzero kernel vector, giving exactly the same answers along that branch. \(D\) singleton queries attain the bound.

**With at most one failure, the exact budget for both certification and location is \(\lceil\log_2(D+1)\rceil\).** Label the \(D\) depths by distinct nonzero binary words of that length, one pool per label coordinate. The answers are the label of the unique failure, or zero for none. The same number is necessary since there are \(D+1\) candidate states. Even for decision only, a fixed nonadaptive bank needs just one parity check under this sparsity promise: the XOR of all depths. Neither guarantee supplies sparsity on actual prime tapes.

This separates the one-bit interface from the [oriented quadratic telescope](https://github.com/eliottcassidy2000/math/blob/3ba4809ce5172b1131454d316e1ebc690ba74830/research/gilbreath-staggered-quadratic-overlap-wall-certificate.md), which certifies any supplied tape with one **unbounded integer** pool, not one XOR. It also provides an oriented repair after the [two-width overlap reconstruction](https://github.com/eliottcassidy2000/math/blob/11d11d4faff67ab893faa240136588091eea6a35/research/ramanujan_gilbreath_two_width_overlaps_and_oriented_wall.md), without asking it to uniquely recover the original entries.

## Transfer and scope

The [two-boundary mixed-carry calculation](https://github.com/eliottcassidy2000/math/blob/4253f06c096e81ad5e33c0bc68868080498e4fc5/research/gilbreath_two_boundary_overlap_mixed_carry_actual_primes_20261214.md) turns an absolute-value mixed difference into an interval overlap length; the present differential is the overlap length of \([\ell,h]\) with \([0,a_1]\) after cancelling known linear leakage. This is an exact transfer of the hinge operation. The [dyadic overlap-query result](https://github.com/eliottcassidy2000/math/blob/4253f06c096e81ad5e33c0bc68868080498e4fc5/research/gilbreath-adaptive-dyadic-tape-exact-overlap-checks_20261215.md) instead recovers a *binary tape* despite one lie; it does not supply this integer hinge read. The comparison shows explicitly where the parity of a local overlap carries information beyond the row's bare Rule-90 parity pattern.

What remains open is to prove the required differential bit for every actual prime row without already evaluating a sufficiently local integer comparison. The result is an equivalence and a measurement compression, not a proof of Gilbreath.

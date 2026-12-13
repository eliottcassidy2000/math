# Gilbreath without a height cap: block reduction and a sharp Pascal debt gap

This concerns the nonnegative half-gap array $X_{t,i}$ after prime 3, or any nonnegative integer tape, with $X_{t+1,i}=|X_{t,i+1}-X_{t,i}|$. The target for the prime tape is $X_{t,0}\in\{0,1\}$. The new results are the two-largest-tip formula and its joint saturation version in Sections 2 and 3. This is not a proof for primes. See [Chase–Hunter–Tao](https://arxiv.org/abs/2607.08712) for the prime-gap normalization and the different deterministic inverse theorem conditioned on a prime-gap bound.

Atlas inputs: [clean cuts and numerical trace](https://github.com/eliottcassidy2000/abstract-structures/blob/7f6ed4c6c62b28778f3ba855bd90f12f79548b11/concepts/guarded-computation/gilbreath-disjoint-tiles-clean-cuts-and-color-state.md), [marked four-vertex XOR contact](https://github.com/eliottcassidy2000/abstract-structures/blob/ac0a2cdfb616e31c7989ec2b631e2ab70a6e9c7f/abstract-concepts/gilbreath-marked-k4-contact-reset.md), [cap-two block inverse](https://github.com/eliottcassidy2000/abstract-structures/commit/208452b6644e650afd0befd38df4d75c382959bc), and the older [curried Pascal boundary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md). We keep the XOR gadget for parity, but lift the numerical comparison as a separate state. No cap, disjoint ancestor tiling, or absence of interior injections is assumed.

## 1. Restart reduction, in wall-parity coordinates

This is a re-indexing of the concurrent [uncapped restart criterion](https://github.com/eliottcassidy2000/math/blob/85e0eda73fe1d28e59ac64f439b60200f9cea716/research/fermat_gilbreath_marked_k4_even_block_restart_20261213.md). Let a finite run of wall parity start at time (a), with length (L), and write $x_j=X_{a,j}$ for (0 ≤  j<L). The same assertion applies to each prefix of an infinite run. The Pascal map $w_t=\bigoplus_j {t\choose j}(x_j\bmod 2)$ is self-inverse over (F₂) on every initial interval (the product entries are ${t\choose j}2^{t-j}$). Thus a zero block has base parity $0^L$ and a one block has base parity $10^{L-1}$. Each XOR is precisely the cut switch on the two marked input vertices of the archived $K_4$; the anchor edges retain the inputs. Dropping vertex marks or the numerical heights is not an inverse for integer dynamics.

* **Zero block:** it is safe exactly when $x_0,\ldots,x_{L-1}$ are all zero. If the first nonzero base entry is (x_j), then the first failure is exactly at (a+j), with value (x_j) unchanged. All earlier wall cones have only zeros, and the first nonzero has one path along the outer edge. This is the direct base version of the preceding odd-row reset reduction; no cap or contact superposition is needed.
* **One block:** first require (x_0=1). Put (u=(x_1/2,…,x_{L-1}/2)), an integral tape by the parity calculation. The adjacent trace supplied to the wall at times (a,…,a+L-2) is exactly (2(D^s u)_0) at time (a+s). With a still-good wall, (|1-2v|=1) exactly for (v=0,1). Consequently the one block is safe exactly when the entire shorter wall of (u) is binary. If its first bad value is (v) at depth (k), the original first bad value is (2v-1) at time (a+k+1). This is an integer scale reduction, not a rule on the unmarked four-state quotient.

The universal clipped-strip trace from the disjoint-cone note is stronger than needed here: a zero block asks for a nonzero base entry, while a one block asks only for the binary-wall predicate on a half-scale suffix. In the all-even region the earliest nonzero cannot be hidden, even at a height greater than two; in the odd region the operation is genuinely a smaller absolute-difference problem, not XOR.

## 2. Exact top-end spectrum from a prescribed numerical wall

The one-point formula was independently reached by [Shannon's first-integer-toll analysis](https://github.com/eliottcassidy2000/math/blob/a485bd3330807df4fc9d35677b91022bba0829df/research/shannon_gilbreath_first_integer_toll_20261213.md). That note also gives a hole below the second-largest value; Section 3 here is the extension to simultaneous saturated observations and weighted objectives.

Fix a nonnegative integer wall (w_0,…,w_j), not necessarily binary. Define

$$
M_{t,i}=\sum_{k=0}^i {i\choose k}w_{t+k},\qquad t+i\le j.
$$

Then $M_{t,i+1}=M_{t,i}+M_{t+1,i}$. To recover a triangle from its wall, each column is recovered from the previous by choosing the plus or minus at each row:

$$
X_{t,i+1}=X_{t,i}+X_{t+1,i}-2X_{t+1,i}\epsilon_{t,i},
$$

where $\epsilon_{t,i}=1$ means a strict horizontal descent, allowed only if $X_{t,i}\ge X_{t+1,i}>0$; a zero-sized choice is identified with plus. Every such construction is legal by the absolute-difference identity. In particular (M) is simultaneously the cellwise maximum and is attained by choosing every plus.

Subtraction and iteration give an exact debt at the far top tip:

$$
M_{0,j}-X_{0,j}
=2\sum_{i=0}^{j-1}\sum_{t=0}^{j-1-i}
{j-1-i\choose t}\,X_{t+1,i}\epsilon_{t,i}.
$$

There is no cancellation: a descent incurs a positive debit weighted by the number of onward Pascal paths. The archived marked $K_4$ computes the parity gates; it cannot recover this comparison debit, because the two inverse branches agree mod two.

The **second-largest distinct feasible tip** is $M_{0,j}-\Delta$, where

$$
\Delta=\min_{\substack{i+t<j\\ M_{t,i}\ge M_{t+1,i}>0}}
2{j-1-i\choose t}M_{t+1,i}.
$$

If the set is empty then the maximum is the only possible tip. For the lower bound on loss, take a descent in the first column in which any strict descent occurs; the previous columns are still (M), and all later debits are nonnegative. For attainment, take exactly one descent at a minimizing edge, then choose plus everywhere else. This remains legal even though the values used at later plus steps have changed.

For a numerical wall $w=(5,3)$ the only tips are 8 and 2: 6 has the right parity and lies below the maximum but is impossible. More generally, for a candidate binary prime wall use its known Pascal parity as (w). Exceeding the maximum, or falling strictly in the gap immediately below it, certifies a numerical failure in that cone without assuming any column cap. This is only a necessary test for wall safety: the distinct tapes ((1,0,3),(1,2,3)) have walls ((1,1,2),(1,1,0)), respectively. Every coordinate of the failing tape is individually feasible under the candidate wall ((1,1,0)), and the tips agree. One cannot independently glue feasible projections. For a binary wall beginning with 1 and with a later 1, the gap is exactly 2: if the first later 1 is at index $k$, the edge in row 0, column $k-1$ has parent and child maximum both 1, and edge weight 1. If no later 1 exists, the tip is uniquely 1. Thus, on the original left boundary starting at 1, this second-tip gap by itself does not improve the parity-refined upper bound; the distinct payoff is a positive debt calculus for marked numerical restarts and joint constraints. For comparison, within a safe one block the largest possible base is ((1,2,4,…)), attained, whereas a safe zero block admits only the all-zero base.

## 3. Joint saturation forbids whole ancestor cones of debts

This corrects the independent-projection failure. Mark any set of numerical observations $(t_\ell,i_\ell)$ known to equal their maxima $M_{t_\ell,i_\ell}$. An inverse edge $(t,i)$ is forbidden to descend if it has a Pascal path to any marked maximum, namely if
$$
i<i_\ell,\qquad 0\le t-t_\ell\le i_\ell-i-1
$$
for some $\ell$. This is an equivalence, not a relaxation: its positive coefficient in the exact debt identity forces it to have zero debt; conversely, if there are no descents in that union then all the marks equal their maxima. A descent forbidden by one mark cannot be compensated by another edge. Any maximum at a top coordinate forces **every** earlier top coordinate to its own maximum. Thus the wall candidate $(1,1,0)$ excludes the false tape $(1,0,3)$ jointly: the last coordinate 3 is maximal, but the middle 0 is not (its maximum is 2).

More generally target any nonzero nonnegative weights on cells, and add the corresponding shifted debt identities. Give an edge the sum of its Pascal influence coefficients weighted by those target weights. Under the marked maxima, discard forbidden edges and ignore zero-influence ones. The exact gap from the maximum objective to its second distinct value is the minimum of twice the all-plus child height times this combined coefficient, over the remaining edges where the all-plus parent is at least that positive child. The criterion includes an empty minimum and remains constructive. To prove it, take a descent in the first column containing a descent of positive influence; all dependencies of its child and parent have positive influence to the same target by concatenation, so their columns have no earlier descents and agree with $M$. Other debits are nonnegative. A single minimizing descent then realizes equality while honoring every marked maximum. This transfers the old marked-cut rule to a **weighted order on whole inverse cones**, rather than another one-bit contact decoder.

## 4. Checks and next obligation

The two block formulas were exhaustively checked on all tapes over ({0,1,2,3}) of lengths 1 through 7 (21,844 tapes, 83,740 parity blocks). For each of the 254 binary wall words of lengths 1 through 7, exhaustive inverse column generation matched the maximum and the second largest (or its absence). To reproduce: enumerate each binary wall; iterate the column rule retaining distinct columns, with both signs when the minus is nonnegative; sort the final one-cell column values; compare the two largest with Section 2. For the block check, directly difference each tape; partition its left boundary by parity, then apply Section 1 from the base row of each block and compare the first bad index.

For the conditional weighted extension, a deterministic finite check generated all 677 legal triangles across the 60 binary wall words of lengths 2–5, then tested 1,920 marked-objective instances. For each of 32 instances per wall, choose a subset of marked cells and one to four weighted target cells, retain only legal triangles meeting every marked maximum, and compare the two largest distinct objectives with the restricted-gap formula. All cases matched.

The missing arithmetic result is a restriction on the actual scaled suffixes at the start of long odd-wall blocks, or on the true initial even base in a zero-wall block. The Pascal gap provides a falsification test and a sharp scale for one-sided estimates. A prime argument needs compatible joint states (or a stronger controlling invariant), not just a per-coordinate size bound, parity distribution, or a stationary cap.

# A single terminal mark remains rigid beyond the four-height wall

**Proved for finite and infinite nonnegative integer difference arrays.** The observed wall prefix determines a finite base prefix, not the infinite tail. This extends [Hadamard's exact cap-three terminal-mark fiber](https://github.com/eliottcassidy2000/abstract-structures/blob/b4427acff5cafaa3c53711237a9349e2c641b093/abstract-concepts/gilbreath-cap-three-wall-fiber-one-mark-collapse.md) by using [the sign-free horizontal/vertical content lemma](https://github.com/eliottcassidy2000/math/blob/ec7e0a9f73968deb33af3886a0d88d2920753a01/research/fermat_gilbreath_modular_wall_restart_and_content_20261213.md). It does not impose any cap or extremal terminal mark on the prime array.

Fix a cap H≥3 and a wall prefix (c,1,...,1,e) with c=1 or 2, j≥2 the age of the terminal mark, and e even. Write m for the largest odd ≤H.

| Initial height | Cap | Largest possible even mark e | Base words at this mark |
|---|---|---:|---|
| 1 | any H≥3 | m−1 | only (1,0,...,0,m) |
| 2 | H=3 | 2 | only (2,3,...,3,0) |
| 2 | H=4 | 2 | (2,3,...,3,0) and (2,1,...,1,4) |
| 2 | even H≥6 | H−2 | only (2,1,...,1,H) |
| 2 | odd H≥5 | H−3 | classified below; H−1 is impossible |

## The two-wall constraint

Write the middle top block as A_i=2B_(i−1)+q for 1≤i≤j−1. Pascal inversion gives q=0 if c=1, q=1 if c=2; the terminal top entry has the opposite parity. Every left-wall value of the B triangle is binary. In fact the earlier comparisons of the left wall with this block are with heights 0 or 2, and the top B_0 is already 0 or 1 from the first comparison. This also proves sufficiency of the binary left wall for the earlier prefix 1s.

Let W_t be the rightmost entry of D^t(B). If W_k is the last nonzero entry of this right wall, then D^k(B) is constant W_k: reflect the horizontal/vertical content lemma and apply its all-zero case to the rest of that right wall. Its leftmost height is binary. Thus **the last nonzero right driver is always exactly 1**, regardless of how large the earlier right drivers were. In particular a final reflection off a large even height, followed only by zeros, is impossible.

## Terminal even extrema

For c=1 the terminal top entry is odd. Its odd right-edge lineage evolves by h↦|h−2W_t| for every t in B's right wall; its terminal odd height immediately before the last comparison with the old wall 1 is e+1. If e+1=m, an odd cap never allows a reflection to create m. For even H a reflection could create m only from h=1 with 2W=H. Use the last reflection: every later update only subtracts, and attaining m then requires all later W to be zero. This contradicts the last-nonzero rule. So there were no reflections at all; the only possibility is initial odd m and W identically zero. This is the unique stated base.

For c=2 the terminal top entry is even. First combine it with the last odd entry of the middle block, obtaining h_1=|A_j−(2B_last+1)|. The remaining odd updates see 2W_t for t≥1. Their even inputs are at most m−1, so no reflection can create m. To end at m requires h_1=m and W_t=0 for all t≥1, i.e. B constant in {0,1}. In an odd cap the pair yielding m must be (middle odd m, terminal even 0), so this is possible only for H=3. In an even cap the pair can instead be (middle odd 1, terminal even H), which is allowed. The other possibility (middle odd m, terminal even 0) is allowed in even cap only for H=4. This proves the first four rows and rules out H−1 for odd H≥5 and c=2.

When H is odd ≥5 and c=2, the next allowed terminal odd height is H−2. It is achieved by the base (2,1,...,1,H−1), so the largest even mark is H−3. There is an exact characterization at that mark:
* B is constant 0 and the terminal top entry equals H−1.
* At H=5 only, B may instead be constant 1 with terminal top entry 0.
* The terminal top entry is 0, the last B entry is (H−1)/2, and W_1,...,W_(j−2) contains a single 1 and nothing else nonzero. In this last case the left wall of B must still be binary.

To see exhaustiveness, a last reflection in the lineage after h_1 that could reach H−2 must have incoming h=1 and W=(H−1)/2≥2. Then every later W must be zero. This is forbidden by the two-wall constraint. With no reflection, h_1 must be H−2 with no toll, or H with one unit of W toll. These are precisely the displayed cases.

The same reasoning for c=1 and odd H≥5 gives the *second-largest even mark* H−3: either the terminal top entry is H−2 and B is all zero, or the terminal top entry is H and B has binary left wall and a single 1 in its entire right wall. This characterizes the first split of the inverse fiber without assigning any probabilities to prime gaps.

## Verification

Exhausted 852,696 words: both c=1,2, each H=3,...,10 and every word length 2,...,6, restricting to binary-one interiors of the observed wall. Cross-checked the all-cap single-base marks and the parity-of-cap split. The proof uses the exact right-wall cutoff, not this bound on the test sizes.

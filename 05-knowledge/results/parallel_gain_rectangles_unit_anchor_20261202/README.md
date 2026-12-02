# A unit baseline lift preserving both reflected tournament gains

2026-12-02. Final overnight pass. The [common-board compiler](../reflection_protected_gain_rectangle_20261202/README.md) made two responses independent but did not let us choose the starting height. Here is an exact instance of transporting both gains from one absolute height to its next odd neighbor, a reproducible smallest-order census in the specified mirrored family, and a signed-Collatz consequence.

## A parallel pair of rectangles with an exact +2 bridge at each corner

Use an increasing spine on 0,...,15 and one apex. As before a bit 1 at i means apex→i, 0 means i→apex; the fixed endpoint bits are 1 at 0 and 0 at 15. Express a board by the integer bit mask of its apex row. All boards therefore have exactly one Hamiltonian cycle. Let A flip sites 7,8, exchanging 0,1 for 1,0. Define two rectangles as follows:

| rectangle | initial mask | B contacts | H(00) | H(10) | H(01) | H(11) |
|---|---:|---|---:|---:|---:|---:|
| low | 10517 | 6,9 (both 0→1) | 36235 | 36427 | 36335 | 36527 |
| high | 13069 | 5,10 (both 1→0) | 36237 | 36429 | 36337 | 36529 |

A and B have gains 192 and 100, respectively, on both boards. The four high counts are exactly the four low counts plus 2. A's physical contacts remain unchanged across the bridge, but B's must be chosen according to the displayed rectangle. More explicitly, on the B=0 side the bridge toggles {3,4,9,11,12}; on the B=1 side it toggles {3,4,5,6,10,11,12}. These contact sets ignore the A-state entirely. This is one adaptive baseline move with a single control bit, not one physical arc and not the same collection of edits on both B states. The intermediate boards during a bundled move are not required to preserve either gain.

The count formula, by the [Grinberg–Stanley identity](https://arxiv.org/abs/2307.05569) and the shared apex, is
\[
 H(b)=1+\sum_{i<j}b_i(1-b_j)w(j-i),\quad
 w(1)=2,\quad w(d)=2^{d-1}\ (d\ge2).
\]
This gives the table directly. The mixed response of two bit changes u,v on disjoint sites is −sum u_i v_j w(|i−j|); reflection changes its sign when the first change is antisymmetric and the second symmetric. The fourth counts thus have an algebraic check independent of path enumeration.

### What the exact census says

The search family fixes the increasing spine and endpoint bits as above, allows any length, and marks two distinct mirror pairs of interior sites under i↦L−i. The first pair is a forward 01→10 swap, and the second toggles either 00→11 or 11→00. Require both gains nonzero. We compare all starting corners over all boards within the indicated maximum order, with equality of the ordered signed gain pair and starting heights differing by exactly two. The first such match is at maximum order 17. At that order, the replay finds eight pairs of *marked witnesses*, not eight necessarily inequivalent tournaments: starting from B's other corner reverses its gain, and reverse-complement of the row preserves H with mirrored contacts. Allowing negative first gains would not lower the minimum, because re-rooting both rectangles after their first move negates that gain and preserves the baseline difference.

Two different words with the same contacts can trivially collide in gains. For example, if the first marked pair on L=2c+1 is c−1,c+2, then a swap on c,c+1 is invisible to both measured moves: for A both distances are 1 and 2, which have equal weight, and for B the mixed sum vanishes by reflection. But that swap cannot supply a baseline lift of 2 when c≥3. The forced spine endpoints alone yield 2(w(c+1)−w(c))=2^c in its gain, and the swapped sites contribute another 2; all other contributions are nonnegative. The found lift in the table uses a different mechanism, carrying a gain to a new mirrored pair rather than asking one adjacent swap to do all the work.

## A shared signed-Collatz fork

All four lower heights h are 3 mod 4 and their matched upper heights h+2 are 1 mod 4, since both protected gains are divisible by four. With the shortcut maps T+ and T−, applying the odd step to both endpoints always produces first-step gap 3. But T+ sends the lower output to odd and the upper output to even; T− exchanges these parities. Consequently the next shortcut step transports the two responses by slope 9/4 on the lower rectangle and 3/4 on the upper for T+, and by slopes 3/4 and 9/4 respectively for T−. In particular the transported numerical gains are (432,225) versus (144,75), with the assignments reversed for the other sign. Negation converts T− on positive values to T+ on the corresponding negative values. The images are numerical frames, not claims that all eight images are tournament heights (some are even).

## Overnight synthesis and the remaining inverse

The [signed resonance](../bsd_signed_collatz_tournament_resonance_20261202/README.md) and [finite rank stencil](../bsd_local_disk_rank_stencil_20261202/README.md) identify the central zero as an alternating component, and prove finite rank recovery when the specified disk is free of other zeros. The [reflection compiler](../reflection_protected_gain_rectangle_20261202/README.md) protects both gain readings. This final step proves one can change their common starting height by a unit in the odd spectrum without losing those readings, if a contact may migrate. The converse is not established: there is no general prescription for taking an input absolute target H and finding a compatible lift. Nor is there any preservation of Euler factors or identification of analytic rank with algebraic rank. For Chan–Pak the next proof target is a repeatable baseline-changing rewrite, better if it fixes both marked supports, with sufficient freedom to reach a prescribed height rather than this finite certificate.

Replay: node replay.js checks all eight explicit boards by independent Hamilton path and cycle subset DP, verifies the actual bridge contact masks and the signed fork, and enumerates every marked candidate through order 17 within the specified family.

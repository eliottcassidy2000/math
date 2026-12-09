# Put the proof in the tournament, not in the path count

Two explicit carriers for [Collatz descent packets](README.md) keep different information. A named square-sum ring uses essentially the fewest vertices possible for raw bits. A stronger count-neutral carrier lets **12 distinct unmarked strong tournaments per seven vertices** transmit a digit while the first two return counts stay coprime. This directly repairs the forced-prime-factor problem of the earlier neutral \((657,8832)\) switch. The carrier adds no unverified descent arrow and does not imply Chan–Pak.

This uses the [old marked strong-order intervals and neutral chords](../chanpak_return_ring_order_intervals_20261209/README.md), [conditional metagraph buckets](../metagraph_even_odd_center_buckets_20261209/README.md), [square-sum at 15 and the Ferrers mark](../square15_ferrers_singer_syndrome_20261209/README.md), [the first-25 square wedge](../zsigmondy_strong_packets_square_wedge_20261208/README.md), [the unit-distance micro/macro model](../session140_collatz_hexagonal_geometry_20261102/README.md) and [the \(3+1\) center chart](../central_words_and_decimal_holes_20261209/README.md). The appearance of \(H=89\) is a concrete link to the prior 89 count, not a consequence of its decimal residue \(-11\bmod100\).

## 1. Delay the encoding until the geometry is present

Choose \(N\) with a named square-sum Hamiltonian cycle on \(1,\ldots,N\), and impose all \(N\) corresponding edges as a directed cycle. The remaining \(\binom N2-N\) chords are independent bits, with lexicographic ordering along a named origin and direction. Thus a payload of \(L\) bits fits as soon as this number exceeds \(L\) plus any framing bits. The tournament is strong for every payload. A square-sum ring at \(N=32\) gives \(464\) literal bits at the chosen onset. More generally the size-only control for a named ring has leading cost \(\sqrt{2L}+O(1)\) vertices (with a logarithmic length header): there cannot be more than \(2^{\binom N2}\) oriented boards on fixed labels, even with no required ring. If instead arbitrary Hamiltonian starting points are identified, use canonical rotation or retain its \(O(\log N)\)-bit mark. This is a capacity result, not a claim that counts stay fixed. The next carrier sacrifices rate to get the exact count and unmarked decoding.

A certificate packet belongs only once its numerical guard and strict lower target are verified. Changing unused chords does not smooth over an invalid residue. Referring back to the same certified target in the proof DAG is distinct from orienting a non-square chord of the carrier.

## 2. One ternary port and a twelve-symbol coprime bank

There are twelve pairwise nonisomorphic strong seven-vertex atoms with
\[
 (H,R_2,R_3)=(89,1240,8595),\quad (89,1240)=1,\qquad
 R_j=j^7+20j^5+56j^3+12j .
\]
Here \(R_j\) counts ordered covers by \(j\) paths with empty slots allowed. The polynomial follows from the three evaluations: all nonleading exponents are 5,3,1 by the odd-cycle packing formula. The common directed spanning cycle in every atom is \(0\to1\to\cdots\to6\to0\).

| Base-12 digit | Chord mask | Outgoing masks in vertex order |
|---:|---:|:---|
| 0 | 28 | 50, 12, 9, 17, 38, 78, 31 |
| 1 | 56 | 34, 28, 9, 17, 37, 78, 31 |
| 2 | 60 | 50, 28, 9, 17, 36, 78, 31 |
| 3 | 148 | 18, 76, 9, 17, 38, 79, 29 |
| 4 | 185 | 38, 92, 8, 17, 37, 78, 29 |
| 5 | 195 | 14, 100, 8, 18, 39, 77, 29 |
| 6 | 214 | 26, 108, 9, 16, 38, 77, 29 |
| 7 | 227 | 14, 116, 8, 18, 37, 77, 29 |
| 8 | 296 | 34, 20, 25, 19, 33, 78, 31 |
| 9 | 376 | 34, 60, 25, 17, 33, 76, 31 |
| 10 | 466 | 10, 108, 25, 16, 35, 77, 29 |
| 11 | 896 | 2, 68, 57, 19, 35, 75, 29 |

The finite certificate does not rely on accepting different masks as different classes. It checks pairwise nonisomorphism by backward adjacency consistency over all same-score bijections, and exact slot counts by an independent path subset recurrence. The first three symbols give a physical **ternary face**. Mask 28 changes by the \((1,4)\) chord to 60, and 60 changes by the \((0,4)\) chord to 56. Applying both edits to 60 gives mask 24, which has \((H,R_2)=(83,1144)\), so the fourth corner is not a code symbol in this face. This is a real three-state local buffer, not a declaration that the full choice cube has arity three. The number of 5-cycles is 16, 20, 20 for masks 28, 56, 60, while the disjoint-triangle-pair counts are 6, 4, 4. Thus \(2c_5+4d_{33}=56\) while the cycle arrangements change.

## 3. Unmarked reading after the return, with explicit prime counts

Arrange \(t\) transitive ballast singletons **before** \(m\ge1\) chosen atoms as an ordinal sum \(A\) (all comparisons forward across blocks). Add two sites \(b,z\) and orient \(A\to b\to z\to A\). The only outdegree-one site in the resulting tournament is \(b\): every interior vertex has an outgoing arc in \(A\) (in its strong atom or into a later one), as well as an arc to \(b\); \(z\) beats the whole interior. Thus the seemingly private encoder marks \(b,z\) are recoverable from the actual unmarked tournament. Delete them; the strong components list the ballast followed by the exact code symbols in order. This proves \(12^m\) genuinely nonisomorphic strong hosts at the **same order and same count**, not just distinct relabelings of one cube.

By the return identity of the inherited note, \(H(\mathcal F_1(A))=H(A)+R_2(A)\). Briefly, a cycle using the new return uses both terminal vertices and a path on an odd number of interior sites, while the remaining interior packs independently; the even and odd weighted split sums of a nonempty interior agree by cancellation of their signed odd-packing expansion. The cycle weight two gives \(R_2\). Both counts multiply under ordinal sums. Therefore the exact common count and order are
\[
 q(m,t)=89^m+2^t1240^m,\qquad N=7m+t+2.
\]
Use fixed \(t=23\) for a simple sequence of eligible sizes starting at 32, or vary ballast to adapt to a chosen check. If a square-sum Hamilton cycle is supplied, relabel the ascending cycle of the code around it. All unique-port and slot facts are preserved. At order 32 and order 38 the following explicit rings verify the micro/macro handoff (the final term joins the first):


- **32:** 16, 9, 27, 22, 14, 2, 23, 26, 10, 15, 1, 8, 28, 21, 4, 32, 17, 19, 30, 6, 3, 13, 12, 24, 25, 11, 5, 31, 18, 7, 29, 20.
- **38:** 18, 31, 33, 16, 9, 27, 37, 12, 24, 25, 11, 38, 26, 10, 15, 21, 28, 36, 13, 23, 2, 34, 30, 19, 6, 3, 22, 14, 35, 1, 8, 17, 32, 4, 5, 20, 29, 7.

At \((m,t)=(1,23)\), \(q=10\,401\,874\,009\) is prime, so already at order 32 a single code can choose among twelve distinct strong realizations of one prime. At \((m,t)=(4,8)\), \(q=605\,238\,785\,302\,241\) is prime. Both statements are certified by trial division in the replay. At this order 38 use two base-12 digits, then two more: \(27=(2,3)_{12}\) and \(59=(4,11)_{12}\). The literal code \((2,3,4,11)\), on the listed square-sum ring, decodes the starting value and the first stopping depth. Computing the shortcut to that depth yields 23, whose suffix certificate is in the main note. The code does not need a separate storage slot for the duplicate low bits of 27 or the already certified tail below 23. [The full seven-board packet](EXAMPLE-27.json) encodes each pair in the 27-to-1 chain at this same order and prime count. The replay decodes each board from its unmarked arc structure, without using the square labels as hints; it checks that the decoded child is the next certified seed. One can transmit the full affine-word mode in more cells when verification by boundary arithmetic rather than repetition is desired.

**What changes for Chan–Pak.** Repeat sufficiently many atoms and their coprimality can avoid *any finite list of prime obstructions* while keeping an arbitrarily long proof. Namely take \(m\) a sufficiently large multiple of the lcm of \(p-1\) for the listed odd primes, and \(t=0\). Then \(q\equiv2\) if both bases are units at \(p\), and \(q\equiv1\) if one base vanishes. This repairs the forced \(3\)-power of the earlier switch; it does not assert infinitely many prime outputs. At a prescribed target \(q\) the inverse test in this carrier is exact: \(q-89^m\) must be a positive power of two times \(1240^m\), with the chosen size constraints. There are only \(O((\log X)^2)\) different outputs from this two-parameter carrier below \(X\), so it cannot give a Chan–Pak tail. It does supply the missing composable feature: given a realized count in this family, one can attach and retune a recursive Collatz witness without changing that count or forcing it to be composite. The related unmarked count problem and the proof-label problem are separate variables, not competing definitions of the same integer.

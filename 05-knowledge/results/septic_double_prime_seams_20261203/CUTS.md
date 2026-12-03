# Recognizing the shortest Fermat edits by ordinary cut entropy

**FINITE-EXACT.** On the 14-vertex tournament with 458759 directed Hamiltonian paths, one labelled cut recognizes the target count under a promise that the board is the source or a nearest endpoint of count 65539 or 458761. Two adaptive cuts recover the actual four edited arcs if an edit has occurred. Three cuts fixed in advance do the same and can also recognize the unedited source. Each bound for recovering the edit mask is sharp for the stated information. [Board and shortest-edit certificates](TOURNAMENTS.md)

Use the vertex labels of the board certificate. Write a cut as the integer whose set bits give its selected vertices. The reading is
\[
E(S)=\operatorname{rank}_{\mathbb F_2} A[S,\bar S]
     +\operatorname{rank}_{\mathbb F_2} A[\bar S,S].
\]
Let the seven-address rotation act on vertices 0 through 6 and fix every remaining vertex. In the next table the listed mask generates seven labelled edit sets under this rotation. Only four arcs are flipped in each mask.

| Orbit | Representative unordered vertex pairs | Hamiltonian paths | Reading on vertices 7,8,9,10,11 |
|---|---|---:|---:|
| A | (0,1), (0,6), (5,13), (7,12) | 65539 | 5 |
| B | (0,1), (5,11), (5,12), (7,12) | 65539 | 7 |
| C | (0,8), (5,12), (8,12), (2,3) | 458761 | 8 |
| Source | empty | 458759 | 6 |

The five-vertex cut is fixed by the rotation. Applying the rotation to a board preserves both ranks on this cut, which explains why any one reading applies to all seven translates. For example, A and its first translate flip different arcs and both give 5. All seven boards in an orbit are isomorphic. Any collection of isomorphism invariants therefore has the same limitation even if queries are chosen adaptively. Recovering the physical arc labels requires a labelled probe that breaks the rotation symmetry.

## Exact query costs

| Promise on the state | Number of labelled candidates | Minimum fixed probes | Minimum adaptive probes |
|---|---:|---:|---:|
| A shortest endpoint | 21 | 3 | 2 |
| Source or a shortest endpoint | 22 | 3 | 3 |
| Some subset of the four representative edits in A, B or C, with that representative specified | 16 | 2 | 2 |

For the 21 endpoints take first cut 5732. Its readings 9, 10, 11, 12 prescribe second cuts 1516, 1134, 4710, 1206, respectively. The resulting 21 ordered response pairs are distinct. The verifying script prints the decoder in orbit order A, B, C and then in translation order 0 through 6. Fixed cuts 6939, 3190, 79 distinguish all 22 boards.

Inside a single four-dimensional cube of partial flips, fixed cuts (4275,166) work for A, (3968,3126) for B and (1433,179) for C. Rotating both cuts along with the mask proves the same for every translated cube.

**Optimality.** The 8191 nontrivial cuts up to complementation exhaust every distinct cut measurement since exchanging the two sides preserves the rank sum. Each cut partitions the candidate states by equal readings. On each of the five candidate families above (endpoints, endpoints plus source and each of the three cubes), the maximum number of parts of one cut is six. For a pair of fixed probes, the two sets of indistinguishable unordered pairs intersect in at least four pairs on either of the 21- and 22-state families, and the minimum four is attained. For adaptive probes, each part of the first partition needs a second cut that is injective on that part. Exhausting these finite partitions gives 3568 distinct partitions on the 21 states and 3795 on the 22. The extra source leaves every first partition on 22 states with at least one part on which all second probes fail.

These are decoders for a calibrated finite list. They classify a presented board among specified candidates. They do not select a prescribed target from the source alone without the edit catalogue.

**Reproduction.** Run `python3 05-knowledge/results/septic_double_prime_seams_20261203/cuts_check.py`. It computes both binary cut ranks, Hamiltonian counts for orbit representatives, all cut partitions, the fixed and adaptive lower bounds, and the displayed decoding certificates.

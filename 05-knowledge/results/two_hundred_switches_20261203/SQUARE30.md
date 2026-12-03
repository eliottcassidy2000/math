# Four square-sum flips and two synchronized repairs

## The original 35-vertex tournament at 2,447

**FINITE-EXACT.** The earlier [17,099 to 17,129 repair](../square345_pollock_20261203/DISTANCES.md#a-four-flip-tournament-for-the-second-case) uses 15 core sites and a downstream transitive suffix of length 20. Give the following ten sites permanent integer labels and assign the remaining labels from 1 through 35, in increasing order, to the remaining sites in physical order.

| Physical sites, numbered from zero | Integer labels |
|---|---|
| 0, 11, 13, 14, 6 | 21, 28, 8, 1, 15 |
| 10, 7, 12 | 14, 22, 27 |
| 23, 15 | 29, 7 |

In initial orientations the four reversed arcs are
\[
 14\to22,\qquad 27\to22,\qquad 8\to28,\qquad 29\to7.
\]
Their sums are 36, 49, 36, and 36. The marked vertex labelled 21 acquires precisely the directed pentagon
\[
 21\to28\to8\to1\to15\to21,
\]
with sums 49, 36, 9, 16, and 36. Exactly 28 old ordinary marked pentagons survive. Before the switch none of these was wholly square-supported; afterward the displayed cycle is the unique square-supported marked pentagon. This reuses precisely the cycle closed by 28 and the separate edge added by 29 in the prior square-sum graph. The mark at label 7 rises from rank 5 to 6, contributing 15 to the five rows. Counting ordinary paths on all arcs gives 17,099 and 17,129, the latter equal to seven times 2,447.

**The original square-labelled switch has a compatible predecessor.** On these same 35 physical sites and labels one can perform
\[
 17{,}087\longrightarrow17{,}099\longrightarrow17{,}129=7\cdot2447.
\]
Keep the four original suffix marks and core mark 0. Their rank tuples are \((8,11,13,20,34)\), \((5,14,15,18,34)\), and \((6,14,15,18,34)\), giving tetrahedral gains 6 and 15. For the first stage use the left chain at \(k=3\) and a nine-site right dual with outmasks \((330,508,505,432,97,193,392,273,48)\), rooted at 3. Its profile is \((591,1315,67)\); hence \(9(591+1315)-67=17087\). Append one downstream sink and align its fifteen core sites by the physical permutation in the checker. The first transition changes nine core and ten suffix arcs. Its marked pentagon count goes 27 to 28, with seven old cycles surviving. The next transition is precisely the four square-sum reversals above. Their square labelling was held fixed across all three hosts; the first nineteen edits are unrestricted. The lower boards of heights 2,441 and 2,447 in the checker have the same marked endpoint products as the initial and final upper boards, 67 and 64.

A separate labelling realizes these same four edited arcs and marked cycle with all ten constrained labels at most 15. That prefix is sharp because the square-sum graph through 14 is a tree. For the present labelling, retaining 28 and 29 instead identifies the original two integer births. The intermediate height 17,099 is not a multiple of seven. A separate schedule with upper increments of 14 and lower increments of 2 preserves the ratio at **every reported intermediate pair**, ending at the same two targets. [Alternative sharp prefix and intermediate septuple schedule](../catalogue210_and_prime_repair_relays_20261203/REPAIRS.md)

## A necessary row test for composition

Write \(F(j)=\binom{j+1}{3}\) with positive rank \(j\ge2\) and require \(H=1+2\sum_{i=1}^5F(j_i)\). The two earlier final row edits were \(3\to4\) and \(5\to6\), with gains 6 and 15. Completing both edits on separate fixed marks and preserving the first raised rank forces final marks of ranks 4 and 6. The three other tetrahedra must then total \((H-1)/2-45\). Enumerating two indices \(a\le b\) and testing the remaining value for \(F(c)\), \(c\ge b\), excludes this at all six heights
\[
 2447,17129,\quad 2647,18529,\quad 3761,26327.
\]
This permits repeated ranks, including other marks of rank 4 or 6. The bound on a remaining index is obtained by increasing it until its tetrahedron exceeds the full remainder. Thus a literal reuse of those two independent row edits cannot end at any of these targets. Compensating rank changes do work.

## Simultaneous lower and upper repairs

**FINITE-EXACT.** In each pair of hosts, the lower transition gains 6 in ordinary height. The two upper transitions gain a total of 42, so the factor seven holds at the starts and finishes. Each host keeps five fixed, positive, distinct row marks. The marked pentagon count increases by two on each host, one at each upper step. Both the starting and finishing marked endpoint products agree across the lower and upper hosts.

| Prime | Lower ordinary heights | Upper ordinary heights | Shared endpoint product, start and finish | Directed pentagons at the marked core vertex, lower / upper |
|---:|---|---|---|---|
| 2,447 | 2,441 → 2,447 | 17,087 → 17,099 → 17,129 | 22 → 34 | 10 → 12 / 31 → 32 → 33 |
| 2,647 | 2,641 → 2,647 | 18,487 → 18,517 → 18,529 | 89 → 83 | 7 → 9 / 29 → 30 → 31 |
| 3,761 | 3,755 → 3,761 | 26,285 → 26,315 → 26,327 | 49 → 43 | 17 → 19 / 33 → 34 → 35 |

Here are the actual rank tuples. At 2,447 the synchronized construction uses a different rooted core from the square-labelled 35-site host above.

| Prime | Lower five ranks | Upper five ranks |
|---:|---|---|
| 2,447 | (2,4,5,11,18) → (3,4,5,11,18) | (3,6,11,24,33) → (4,6,11,24,33) → (3,7,11,24,33) |
| 2,647 | (2,4,9,11,18) → (3,4,9,11,18) | (7,12,17,21,34) → (8,9,18,21,34) → (8,10,19,20,34) |
| 3,761 | (2,6,7,14,20) → (3,6,7,14,20) | (3,12,19,27,37) → (3,9,18,26,38) → (4,9,18,26,38) |

For 2,447 the second upper row change contributes exactly \(F(3)-F(4)+F(7)-F(6)=-6+21=15\). The first edit supplies the original gain six, but the second spends those six units on an adjacent lower rank and raises another mark. All rank sums use their physical outdegrees. Below the right port is recorded in dual coordinates with its last site as root. For the left tournament, use the [one-outneighbor chain](../prime_transport_fifth_repair_20261203/REPAIR.md) at \(k=1\) for each lower host and \(k=3\) for each upper host. Its rooted profile is \((h,R,e)=(2^k+1,2^k+1,1)\). The join has one arc returning right to left. For right profile \((h_B,R_B,e_B)\) its path count is \((2^k+1)(h_B+R_B)-e_B\). The product in the table is \(e_Ae_B=e_B\); at intermediate upper sites it is 37, 77 and 82 respectively. Independently counting spanning paths on the unpadded core verifies every height. A core outneighbor of the left root, site zero, carries the pentagon mark. The downstream suffix carries the five row marks and contributes exactly one spanning order. [THM-4866, single-return join](../../../01-canon/theorems/THM-4866-single-cycle-floor-bottom-band-uniquely-hamiltonian-one-arc-lorentzian-joins-and-crevasses.md)

## Recovering the selected switches from cut entropy

Fix each physical start and its list of differing arcs at the next recorded stage. The comparison universe is the complete binary cube that reverses any subset of that list, including partial suffix changes, with all other arcs fixed. For a cut \(S\), read the sum of the two binary ranks on outgoing and incoming arcs across it. Specified queries uniquely identify the desired terminal board among every state of each cube.

| Prime | Numbers of actual flips, lower / upper first / upper second | Numbers of cut queries sufficient in the three cubes |
|---:|---|---|
| 2,447 | 5 / 7 / 10 | 2 / 3 / 2 |
| 2,647 | 7 / 9 / 8 | 2 / 2 / 4 |
| 3,761 | 5 / 11 / 7 | 2 / 4 / 3 |

For example on the 2,647 upper first switch, query \(\{8,9,10,14,15,16,34,45\}\). An entropy of 10 retains four of the 512 states. On \(\{0,5,6,9,12,15,20,26,45\}\) the reading 14 selects the unique 18,517 board. The certificates do not assert a minimum query count or identify the target among edits outside the specified candidate lists. The row identities are required at the reported endpoints; the counts at partially flipped states are unrestricted.

The search generated rooted right candidates from unlabelled tournaments and compared exact profiles and pentagons. Verification needs no generator. Run `python3 -B square30.py` in this directory. Its table gives every right board as explicit outmasks, the fixed row allocations, all cut queries, their readings, and the surviving fiber sizes. The replay checks each actual graph and all 4,288 candidate states across the nine charts.

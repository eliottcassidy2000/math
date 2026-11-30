# A six-vertex seed and two flip squares

**FINITE-EXACT.** Let every smaller label beat every larger label on the vertices $0,1,2,3,4,5$, except for $4\to0$ and $5\to0$. This tournament has 23 directed Hamiltonian paths. The six deletions, fifteen reversals and 64 one-vertex extensions below are exhaustive on this labelled seed. Two explicit move sequences realize $109=105+4$ and give $124=121+3$ and $126=121+5$ as the means of fair choices of a single arc. Eight vertices are minimal for the latter construction with a common middle height 125.

For the census, bit $\binom j2+i$ of the code is one when $j\to i$, for $i<j$. The seed has code $2^6+2^{10}=1088$. When adding the new largest label use its set of wins against the old labels. Distinct labelled choices can give isomorphic tournaments.

## The one-move neighbourhood

Deleting labels $0,1,2,3,4,5$ gives respectively $1,11,11,11,9,9$ Hamiltonian paths. Deleting 0 leaves a transitive tournament, which independently explains the minimum. The reversals have the following individual effects.

| Higher endpoint | Lower endpoints in order | Hamiltonian counts after reversal |
|---:|---|---|
| 1 | 0 | 11 |
| 2 | 0, 1 | 19, 23 |
| 3 | 0, 1, 2 | 23, 33, 23 |
| 4 | 0, 1, 2, 3 | 17, 37, 29, 19 |
| 5 | 0, 1, 2, 3, 4 | 9, 41, 33, 25, 23 |

The one-vertex extensions give the following histogram, grouped by the number of incident-arc assignments attaining each height.

| Multiplicity | Hamiltonian counts |
|---:|---|
| 1 | 37, 39, 45, 49, 53, 73, 75, 77, 93, 95, 103, 105, 111, 115, 133, 145, 151 |
| 2 | 23, 59, 79, 83, 89, 91, 97, 121, 123, 131, 137 |
| 3 | 51, 65, 69 |
| 4 | 47, 81, 101, 109 |

For example, add vertex 6 beating precisely $\{0,1,4\}$ to reach 121. Adding it beating $\{0,1\}$ gives 123. A single reversal of the $4$–$6$ comparison switches between those extensions. Both the appended source and the appended sink keep the count at 23.

Six vertices are minimal for 23. Order five has maximum 15, and padding with sources embeds the smaller spectra. All 32,768 labelled boards on six vertices give 56 isomorphism classes. The four classes at height 23 have minimal codes $1041,1088,1096,1155$, each with 720 labellings. The pairs $(1041,1155)$ and $(1088,1096)$ are converse pairs. Their extension multiplicities at the six specified targets are as follows.

| Seed or its converse | 105 | 109 | 121 | 123 | 125 | 127 |
|---|---:|---:|---:|---:|---:|---:|
| 1041 | 0 | 2 | 0 | 1 | 0 | 0 |
| 1088 | 1 | 4 | 2 | 2 | 0 | 0 |

Thus a seed's height alone leaves its next moves undetermined. The older odd-cycle inventory also distinguishes two equal-height six-vertex tournaments by their incompatible odd-cycle conflict graphs. [MISTAKE-529, the tournament-topos correction](../../../01-canon/MISTAKES.md)

## The same arc gives both a rise of four and a fall of two

From 1088 add 6 beating $\{1,3,4\}$, obtaining 109. Let $e$ be the $2$–$6$ comparison and $f$ the $0$–$3$ comparison.

| Reversals from this board | None | $e$ | $f$ | $e$ and $f$ |
|---|---:|---:|---:|---:|
| Hamiltonian paths | 109 | 105 | 121 | 123 |

Both paths in the square reach the identical labelled tournament. On the side from 105 to 109 there are 79 Hamiltonian paths in common. Reversing $e$ loses 26 directed spanning orders and gains 30. On reversing the other edge first, the corresponding move carries 123 to 121. The mixed difference is $123-105-121+109=6$. This gives a direct four-board test for treating the contribution of one comparison as independent of the other.

## A smallest fork realizing the two even means

From the same 1088 seed, add vertex 6 beating $\{2,3,5\}$ to get 77, then add vertex 7 beating $\{0,2,3,4,5,6\}$ to get 125. Let $a$ be the $3$–$5$ comparison and $b$ the $0$–$6$ comparison.

| Reversals from height 125 | None | $a$ | $b$ | $a$ and $b$ |
|---|---:|---:|---:|---:|
| Hamiltonian paths | 125 | 123 | 127 | 133 |

Choosing either orientation of $a$ fairly while keeping $b$ fixed gives mean $(125+123)/2=124=121+3$. Randomizing only $b$ gives mean $(125+127)/2=126=121+5$. Actual path counts are odd. The overlap on the first pair is 87 directed spanning orders, and on the second it is 113. Thus the displayed 121 serves as an arithmetic reference. Simultaneous reversal gives mixed difference $133-123-127+125=8$.

This fork requires order at least eight. At most six vertices give at most 45 paths. At order seven the unique isomorphism class with 125 paths has flip heights $79,89,95,105,117,121,131,133,147,153,159$. It has neither required neighbour. This minimality concerns the specific fork $123\leftarrow125\to127$; other distributions can also have means 124 and 126.

Run [neighbors.py](neighbors.py) with Python 3, also in optimized mode. The program partitions all six-vertex codes by all vertex relabellings, tests every extension of representatives from each of the 56 classes to cover order seven, and computes heights by subset-and-endpoint recursion. For the displayed squares it enumerates all $7!$ or $8!$ directed vertex orders independently, including the path-set intersections.

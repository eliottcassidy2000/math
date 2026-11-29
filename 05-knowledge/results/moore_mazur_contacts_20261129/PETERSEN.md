# Petersen edges and the three ordinary heights around 377,001

**FINITE-EXACT.** There are adjacent tournaments at **376,999 and 377,001**, and adjacent tournaments at **377,001 and 377,003**, with a Petersen support on ten of their twelve vertices attaining all twenty possible cyclic wedges throughout. For each pair the single reversed arc can itself be a Petersen edge. Twelve is the minimum order for every one of these three counts. Split an eleven-site path after its first five vertices. On a specified split there are at most \(15\cdot45\) possibilities, using the exact maxima at five and six, so \(H\le\binom{11}{5}\,15\cdot45=311,850\). The replay verifies the two small maxima directly. Adding a source preserves \(H\), excluding all smaller orders too. The known sharp maximum at eleven is 95,095. The two edges use separately specified middle tournaments. [THM-4889, the Hamiltonian path spectrum by order](../../../01-canon/theorems/THM-4889-the-hamiltonian-path-spectrum-by-order-and-by-value-exact-censuses-to-order-11-resolved-by-cyclic-triangles-least-orders-strong-windows-level-floors-and-the-zone-law.md) · [C++ certificates](petersen_centers.cpp)

## Where Petersen sits in the earlier 13,963 witness

The inherited ten-vertex tournament \(W\) has outgoing masks \((42,108,113,724,899,472,913,775,527,39)\). Taking its ordered join with three directed triangles multiplies its ordinary path count by \(3^3\), giving 377,001 on nineteen vertices. Each Hamiltonian path traverses the four blocks in order. The Moore equivalence additionally requires that there be 3,250 designated cycles with exactly 92,625 disjoint pairs, no disjoint triple and no disjointness square. In that case the weighted count *on the marks* equals \(1+2(3250)+4(92625)=377001\). [Original fixed-label witness and marked bound](../moore57_marked_strip_trade_barrier_20261129/README.md)

Use the ten unordered pairs of five letters as the Petersen vertices, with disjointness as adjacency. There are \(10!/120=30,240\) such supports on the ten sites of \(W\). The denominator is exact because the five maximum independent sets of the Petersen graph are the four-pair stars at its five letters. Indeed a pairwise-intersecting collection of two-subsets without a common letter has size at most three. Every automorphism permutes the five stars and their intersections recover the pair labels.

On each support count directed cyclic triangles with two Petersen edges. The maximum in \(W\) is **19** across exactly **three** supports. All three have a balanced Petersen orientation, so each loses just one of its twenty directed wedges at the closing arc. The next scores, 18 and 17, occur 14 and 55 times respectively. The [support census](petersen_support.py) prints all three maximal labelings.

A different ten-vertex tournament \(P\) has the same 13,963 paths and attains **20** on the standard lexicographic pair labeling:
\[
 (402,900,841,851,166,143,51,844,624,113).
\]
It accounts for every sharp completion at that height up to a permutation of five letters and global converse. Its marked orbit contains 240 distinct completions, and the [full sharp spectrum](../moore_square_trades_20261129/PETERSEN-SPECTRUM.md) counts precisely 240 at this height on the fixed support. In particular \(W\) and \(P\) are nonisomorphic even allowing converse. Counting Hamilton paths alone loses the information required to decide wedge sharpness.

The four possible placements of the large block in its nineteen-vertex ordered join also separate the two realizations. Among the 171 literal arc reversals of the joined \(W\), the smallest absolute change is 432, directed downwards. For joined \(P\) it is 2,052, directed upwards. Both values hold in all four placements.

For the calculation, an internal flip scales by the product of the other block counts. A flip pointing backwards across several blocks introduces one new edge. Every new directed odd cycle uses it and has a unique increasing decomposition through the intervening blocks. Take nonempty weighted paths beginning at its old upstream endpoint and ending at its old downstream endpoint. In each intermediate block select an arbitrary path, including the empty path, weighted by the path count on its complement. Subtract the product of the signed masses (sign \((-1)^\ell\) for vertex length \(\ell\)) from the product of unsigned masses and multiply by the ordinary exterior block counts. The subtraction selects exactly twice the odd total, giving the gain in \(H\). [Complete four-block census](join_gaps.py) · [Two-block identity](../chanpak_whip_seam_20261115/BACK_CROSS.md)

## Retaining each original ten-vertex tournament inside minimum-order witnesses

Extend a ten-vertex core by vertex 10 beating precisely mask \(a\), then vertex 11 beating mask \(b\) in the eleven-site tournament. Higher mask bits index higher labels. All \(2^{21}\) labeled extensions of **each** core were enumerated. The last column minimizes the positive absolute path-count change over all 66 reversals from every central extension, including reversals of old core arcs.

| Fixed induced core | 376,999 | 377,001 | 377,003 | Smallest nonzero change at 377,001 |
|---|---:|---:|---:|---:|
| \(W\), maximum 19 | 38 | 28 | 40 | 6 |
| \(P\), maximum 20 | 36 | 30 | 32 | 4 |

For \(P\), example attachment masks at the three heights in order are \((21,647),(91,1122),(54,990)\). This realizes each height on twelve vertices with the *same* induced sharp 13,963 tournament. None of these central extensions permits a one-arc change of two. Permuting and reversing covers the other marked sharp cores of count 13,963 on ten vertices.

The same enumerations give maximal contiguous odd intervals around the target. The fixed sharp core realizes **every odd integer from 361,283 through 385,961**, a run of 12,340, among 158,008 total distinct heights. The original core realizes every odd integer from 365,181 through 436,433, a run of 35,627, among 160,082 total heights. The intervals overlap, giving 37,576 consecutive odds with one of the two 13,963 cores. All these heights exceed the order-eleven maximum and therefore have minimum order twelve. Across its full spectrum the sharp core has 938 distinct lower heights admitting a two-count rise by reversing a single contact at an added vertex. The corresponding figure for the original core is 825. Swapping the two added labels shows that checking contacts at the last vertex is exhaustive for reversals incident to at least one of them.

## Exact physical moves at the target

Each row gives the ten outgoing masks of a Petersen-sharp core, the two attachment masks at the central height, and the arc to reverse. Pair vertices are numbered \(0,\ldots,9\) in the lexicographic order \(01,02,03,04,12,13,14,23,24,34\).

| Ten-vertex outgoing masks | \(a,b\) | Reverse pair | New count |
|---|---|---|---:|
| 556,225,946,678,75,976,525,81,219,402 | 527,599 | \(\{2,4\}\) | 376,999 |
| 496,113,51,343,992,904,932,526,646,15 | 208,1921 | \(\{1,11\}\) | 376,999 |
| 182,584,906,49,230,390,557,842,91,313 | 153,1816 | \(\{4,9\}\) | 377,003 |
| 684,165,616,402,295,840,795,372,7,410 | 867,993 | \(\{4,11\}\) | 377,003 |

In the first and third lines the switched sites are respectively \(03,12\) and \(12,34\), disjoint pairs in the five-letter model. Both are actual edges of Petersen. Each reverses without changing the chosen directions on any of the remaining 65 tournament arcs, including both apex attachments. The core heights at the central endpoint are respectively 12,215 and 13,657. The two central twelve-vertex witnesses have different sorted outdegree lists, beginning respectively \(4,4,4\) and \(3,4,5\), so they represent distinct tournament classes.

The compensation can be read from packs of directed odd cycles. At pack sizes \(1,2,3,4\), the upper Petersen-edge reversal changes the counts by \((523,-25,-110,-4)\), contributing \(2(523)-4(25)-8(110)-16(4)=2\). The lower Petersen reversal changes the counts by \((399,-26,-61,-13)\), contributing \(798-104-488-208=-2\). The two apex-contact examples instead give \((35,-66,28,-2)\) and \((227,29,-69,-1)\). Each packing census selects the least remaining site and either omits it or specifies the unique chosen cycle through it. [Grinberg and Stanley](https://arxiv.org/abs/2307.05569)

## One tensor for vertex addition and arc reversal

Let \(E(S,i)\) and \(B(S,i)\) be Hamilton path counts on \(S\) ending and beginning at \(i\). Put
\[
 C_{ij}=\sum_{i\in S,\,j\notin S}E(S,i)B(V\setminus S,j).
\]
An apex beating \(M\) gives the sum of full ending counts outside \(M\), full beginning counts in \(M\), and \(C_{ij}\) for \(i\notin M,j\in M\). The first two terms count paths with the apex last or first. The third splits at the apex's interior position. For a single reversal \(i\to j\) in the original tournament the same tensor gives \(\Delta H=C_{ji}-C_{ij}\). Paths altered by the reversal consist of two pieces on either side of the switched arc. The two endpoints belong to different pieces, so each piece sees identical arcs before and after the change. The [earlier two-apex construction](../moore_two_sheet_returns_and_collatz_20261129/README.md) used the vertex-addition formula to lift the midpoint into a specified residue class.

For reproduction, run the following in this directory.

~~~sh
python3 -B petersen_support.py
python3 -B join_gaps.py
c++ -std=c++17 -O3 petersen_centers.cpp -o /tmp/petersen-centers
/tmp/petersen-centers
~~~

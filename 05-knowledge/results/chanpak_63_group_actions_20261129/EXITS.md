# The first common center for the two sides of 63

**PROVED, with exact finite classifications.** For \(j\ge0\) put \(s=3^j\). There is a tournament with \(63s\) Hamiltonian paths and two arcs whose separate reversals give \(61s\) and \(65s\), respectively, **if and only if \(j\ge3\)**. The heights themselves are all attained already at \(j=0\). Requiring two moves from the same tournament changes the answer for exactly three scales.

| \(s\) | Lower, center, upper | One center with both exits? |
|---:|---|---|
| 1 | 61, 63, 65 | No. Every 63 has one exit to 61, none to 65. |
| 3 | 183, 189, 195 | No. Each exit exists on a different center. |
| 9 | 549, 567, 585 | No. Each exit exists on a different center. |
| 27 | 1,647, 1,701, 1,755 | Yes. Ten is the minimum order, with two converse center classes. |
| \(27\cdot3^a\), \(a\ge0\) | \(1{,}647\cdot3^a,\ 1{,}701\cdot3^a,\ 1{,}755\cdot3^a\) | Yes, on \(10+3a\) vertices. |

For an explicit witness at \(s=27\), label the vertices \(0,\ldots,9\). The outgoing-neighbor bitmasks in that order are

~~~text
894 508 504 944 224 448 392 769 16 374
~~~

The center has 1,701 paths. Reversing the arc on \(\{3,7\}\) gives 1,647. Reversing the arc on \(\{2,3\}\) gives 1,755. Reversing both in this witness gives 1,757. Append an ordered join of \(a\) directed triangles: every path visits each block consecutively, so both exits and their common center scale by \(3^a\). The arcs remain individual physical arcs. At \(s=3\), two explicit eight-site centers with disjoint choices of behavior have rows \((114,60,25,17,32,76,158,63)\) for the lower exit \(\{1,2\}\), and \((14,116,8,18,37,77,157,63)\) for the upper exit \(\{0,5\}\). Joining another triangle gives separate exits at \(s=9\). [Direct witness checks](exit_witnesses.py)

## Why looking through twelve vertices suffices

Suppose all arcs from a tournament \(X\) to a tournament \(Y\) point forward. Write \(h_X,h_Y\) for their path counts. Flip \(a\to b\) with \(a\in X,\ b\in Y\). Write \(e_X\) for the count of full paths ending at \(a\), and \(e_Y'\) for those starting at \(b\). Let \(u_X\) count ordered covers of \(X\) whose second path starts at \(a\), allowing an empty first path. Let \(u_Y'\) count ordered covers of \(Y\) whose first path ends at \(b\), allowing an empty second path. The change in height is
\[
                         u_Xu_Y'-e_Xe_Y'.
\]
Indeed a lost path used the old crossing, and a gained path splits uniquely into \(X_1Y_1X_2Y_2\), with \(b\to a\) between the middle two nonempty pieces. Cutting a full path at the marked vertex gives \(u_X\ge h_X,\ u_Y'\ge h_Y\). Unless \(a\) is a sink, at most half the paths end there: take a path ending at \(a\) and move \(a\) immediately before its first outneighbor. This gives an injection into paths ending elsewhere. Dually, \(e_Y'\le h_Y/2\) unless \(b\) is a source. When both extrema hold, both cover counts equal their full path counts and the flip is neutral. In every other case the gain is at least \(h_Xh_Y/2\). The same argument applies to a cut between consecutive strong components, with all earlier components in \(X\) and all later ones in \(Y\). [Rooted cover construction](PAIRS.md) · [THM-4876, endpoint bounds](../../../01-canon/theorems/THM-4876-deletion-and-flip-increments-of-the-hamiltonian-path-count-an-increment-of-two-forces-at-most-three-paths-the-increment-ladder-thm-013-for-all-orders-and-what-extension-spectra-forbid-for-chan-pak.md)

Both proposed changes have absolute size \(2s<63s/2\). They must lie inside strong components. Moreover the center's unique factor seven must occur in the component containing each flip, since neither \(61s\) nor \(65s\) is divisible by seven. Thus both arcs belong to the **same strong component**. The product of the other component heights divides all three heights and hence divides \(s\). Removing them gives the same two-exit question on a strong center, either at the current scale or an earlier one. The first possible scale must therefore have a strong witness.

At scale one the complete height-63 classification excludes the upper exit. At scale three any strong center of height 189 has order at most ten since the least strong count at eleven is 225. At scale nine any strong center of height 567 has order at most twelve since the strong minimum at thirteen is 625. The strong minima increase with order. [All-order 63 classification](../moore_chanpak_gap63_core_exit_20261129/README.md) · [Busch, Corollary 1](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v13i1n3/pdf)

## Exact finite universes

For all orders through ten, pad a smaller tournament with sinks to ten sites. This preserves both marked flips and their heights. Every ten-site tournament occurs as a one-vertex extension of an ordinary nine-site isomorphism class. Removing the new vertex cannot increase the height: a full path on the remaining vertices extends by inserting the vertex immediately before the first vertex it beats, or at the end if it beats none. Deleting it recovers the input path. It therefore suffices to use the full nine-site census restricted to heights at most the proposed center and to try all 512 ways to attach the new vertex. Count paths by the subset recurrence for the last vertex. The extension count can also be read by splitting a path before and after the new vertex, using a precomputed matrix counting paths on complementary subsets with specified inner endpoints. The two computations agree at every retained center. The table counts labeled extension choices of the listed representatives. Several choices may give isomorphic tournaments.

| Target center | Nine-site parents | Ten-site presentations at target | With lower exit | With upper exit | With both |
|---:|---:|---:|---:|---:|---:|
| 189 | 3,501 | 996 | 168 | 100 | 0 |
| 567 | 23,244 | 2,800 | 192 | 220 | 0 |
| 1,701 | 124,595 | 8,642 | 680 | 412 | 20 |

**The minimum-order structure at \(s=27\).** None of the 178 nine-site classes at height 1,701 has both exits. The 20 ten-site presentations in the last row belong to just **two ordinary isomorphism classes**, converses of each other. To classify the 20 records, sort by outdegree and test every permutation within equal-degree groups. Thus ten is minimal, and the displayed representative and its converse give the complete minimum-order geometry. In that representative the three eligible arcs form a transitive triangle \(2\to3\to7,\ 2\to7\). Its \(3\to7\) arc gives the only lower exit. Reversing either of the two arcs out of 2 gives 1,755, in two classes distinct even after taking converse. Both upward choices share a vertex with the downward choice. Reversing the downward arc together with one upward arc gives 1,757 or 1,673. The six arcs on the two converse representatives are recovered by labeling and reversal. The existence of two opposite changes from a common center does not require the changes to add independently.

For orders eleven and twelve the [strong augmentation](group_extensions.cpp) completes the calculation. A strong tournament has a directed cycle on all but one of its vertices at these orders, so it has a strong one-vertex deletion. Starting from the nine-site strong census, keep every strong child of height at most 585, canonicalizing at each order. Attaching the new vertex in every nonconstant pattern to a strong parent yields exactly the strong extensions. The bound is preserved under deletion by the injection above. At each retained height-567 representative compute the two requested exits on the same labeled tournament.

| Order | All strong classes at height \(\le585\) | Strong 567 centers | With lower exit | With upper exit | With both |
|---:|---:|---:|---:|---:|---:|
| 9 | 11,374 | 92 | 9 | 10 | 0 |
| 10 | 7,202 | 74 | 2 | 2 | 0 |
| 11 | 2,777 | 40 | 10 | 4 | 0 |
| 12 | 457 | 8 | 8 | 0 | 0 |

The elementary cut bound, these finite exclusions, and the explicit 1,701 construction give both directions of the theorem. It concerns the two prescribed exits \(61s,65s\) from one center. Their difference grows with the scale. The result does not prescribe an arbitrary pair of adjacent odd counts.

From the repository root, put the source directory in a shell variable and run

~~~sh
research=05-knowledge/results/chanpak_63_group_actions_20261129
ledger=04-computation/experiments/sierpinski_ocf_20261022/ocf_n9.txt.gz
c++ -O3 -std=c++17 "$research/exits.cpp" -o /tmp/chanpak63-exits
gzip -dc "$ledger" | /tmp/chanpak63-exits 3
gzip -dc "$ledger" | /tmp/chanpak63-exits 9
gzip -dc "$ledger" | /tmp/chanpak63-exits 27 > /tmp/chanpak63-scale27.txt
python3 -B "$research/exit_witnesses.py" /tmp/chanpak63-scale27.txt
~~~

The strong-augmentation build and its nauty dependency are given with the [group computations](GROUPS.md).

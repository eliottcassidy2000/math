# The ten-site 245/217 views and the 31/217 prescribed switches

All chart positions below are zero-based. A row mask at index i has bit j for an arrow i→j. A literal complement partner reverses every **free** chord, not one arc and not the fixed Hamiltonian spine.

## 1. The missing joint bit lives at positions 0 and 3

The two nine-path nodes in the [earlier star-view construction](../metagraph_parity_views_20261203/VIEWS.md) have backward chords {02,35} and {02,46}; reflection changes these to {79,46} and {79,35}. Read the chord 02 at position 0 and the chord 35 at position 3 in the **same** tiling. Write 1 for backward. The node whose partner has 245 paths gives {(0,0),(1,1)}; the one with partner 217 gives {(0,1),(1,0)}, equally weighted. Hence the covariance is +1/4 versus −1/4. Any one position from {0,2,7,9} and any one from {3,4,5,6} works with the corresponding incident chord. These are exactly the sixteen winning unordered pairs for full joint stars. A pair outside this product observes at most one unknown phase and cannot distinguish the two nodes. The cut-entropy table on the labelled representatives can also distinguish them: mask 11 (sites 0,1,3) reads 5 and 3.

Neither of these two nine-path boards has a one-arc neighbor at 31 or 217 (all 45 flips tested on each). The partner with 217 is a whole-board complement outcome, not a shortcut from nine to 217.

## 2. A synchronized pair of real gap-two switches

| Starting board in Hamilton-path order | Upper H | Physical reversal | Lower H |
|---|---:|---|---:|
| (42,4,41,18,39,10) | 33 | 0→3 becomes 3→0 | 31 |
| (14,4,8,18,103,79,143,319,639,255) | 219 | 0→3 becomes 3→0 | 217 |

The second board was obtained by reversing 03 on the literal 217 partner in Section 1. Both arrows are free in these charts. At 33 exactly 8 paths were lost and 6 gained; at 219 the corresponding numbers are 44 and 42. So the same gap and physical arc position do not come from the same marked path counts. At the ten-site upper board 03 is the **only** arc that reaches 217. There is another 31-landing arc at the six-site board; 03 is singled out here by synchronization with the ten-site board. Appending four common transitive sinks to the smaller board gives a width-ten version, but not a strong one. In fact the all-order enumeration below finds no strong board of height 31 on ten vertices.

### Exact inverse from entropy and positions 0,3

Use the [whole-site entropy](../chanpak_absolute_entropy_27_31_33/GEOMETRY.md) E(S)=rk₂(A[S,S^c])+rk₂(A[S^c,S]). Without joint data, even the full labelled entropy table, a common Hamiltonian spine, and the starting height need not predict the chosen switch. The six-row board (10,12,57,16,35,11) has exactly the same labelled cut table as the upper 33 board above. It has the same forward spine and 0→3 in the same direction, and also height 33. Reversing 03 there lands at **29**, not 31. Their observed stars distinguish them.

The exact inverse here assumes the actual two labelled **full stars of one tiling**, not merely the two bits sufficient for the special nine-path family. Together with the known forward spine this leaves four unknown bits at order six and 22 at order ten. Enumerate the unknown bits in Gray order. For a two-site cut, rank of its two outgoing rows restricted to the complementary cut is 2 exactly if both are nonzero and unequal, 0 if both vanish, and 1 otherwise; the incoming test is the same on the two complemented restricted rows. On the small upper board the singleton and pair cuts leave one completion out of 16. On the large upper board they leave six out of 4,194,304. Their heights and the heights after flipping 03 are respectively
(219,217), (171,179), (255,265), (285,273), (285,299), (219,233).
The single additional cut {2,4,5} (mask 52) has entropy 5 for the desired board and 6 for all five rivals. This certifies the inverse and the landing without any isomorphism lookup. The checker also verifies all cuts.

There is a separate cheap *post-edit* check. Any cut whose entropy changes must separate the flipped endpoints, since otherwise its two cross matrices are unchanged. For these two switches, the changed-cut lists have sizes 7 and 64. The only unordered pair separated by every changed cut is {0,3}, in both cases. Two full tables thus independently localize the arc without reconstructing either board. This is not a pre-edit claim.

## 3. No direct 31↔217, but an actual monotone two-flip square

**All orders, using a finite exact certificate.** A tournament of prime height 31 has exactly one nontrivial strong component: counts multiply over the ordered strong components, and each nontrivial one has at least three paths from cyclic shifts of a spanning directed cycle. Every smaller induced tournament has at most as many Hamiltonian paths, by inserting the missing vertex in a canonical possible position into each path; deletion distinguishes the images. Every strong tournament of order ≥4 has a strong subtournament of size one less, by [Moon's cycle theorem](https://dml.cz/handle/10338.dmlcz/127094). Generate all strong tournaments of height ≤31 by one-vertex mixed extensions from a triangle, retaining one representative per minimum Hamilton-path chart mask. The exact counts by orders 3 through 8 are 1,1,6,20,8,0. Four ordinary cores have height 31, two of order six and two of order seven.

An arc inside the core is checked directly. A reversal entirely on one side in transitive padding contributes a separate factor 1+2^k, where k is the number of padding vertices strictly between its endpoints; it cannot supply the factor 7. This transitive-interval formula follows by either not using the reversed closing arc (the one increasing path for k≥1), or splitting the middle vertices arbitrarily before and after that closing arc, each part increasing. For k=0 the swapped adjacent pair remains transitive and the count is 1, also excluding 7. If the edited arc meets the core at one end, keep that endpoint and the padding interval, delete other core vertices, and apply the same lower bound by monotonicity. This excludes ≥9 participating padding vertices (at least 8 internal singleton vertices). If both endpoints lie outside with the core between them, keep only the padding interval: ≥10 padding vertices likewise exclude 217. Uninvolved padding is an ordered join of singletons and can be dropped. Thus the four cores give only 632 marked tests: 72 inside the cores, 208 on the left, 208 on the right, 144 straddling; maximal checked order 16. A capped subset path recursion checks every one and none lands at 217. The symmetry of a physical flip gives the reverse obstruction too.

**Exact distance two.** An eight-site square with base rows (198,212,200,211,229,207,128,0) has 31 paths. Flip a={2,4} and b={5,7}, with corner heights
\[
 (H_{00},H_{10},H_{01},H_{11})=(31,37,209,217).
\]
Thus both one-flip paths to 217 are monotonically increasing, and neither exceeds the cap 217. The 209-path intermediate is strong, as is the 217-path endpoint. The square has nonzero mixed correction 217−37−209+31=2. More strongly, the actual 209-path board, with rows (198,212,200,211,229,79,128,32), is a common switchyard: {5,7} is its unique flip to 31 and {2,4} its unique flip to 217. A joint read of positions 2 and 5 plus the singleton and pair entropy cuts leaves six possible completions of the common spine. Two more cuts, {0,1,2} at entropy 6 and {1,2,4} at entropy 5, isolate the actual board and both landings. Since distance one is excluded at all orders, the exhibited distance two is minimal. Iterating physical 03 realizes two separate reversible two-cycles for the synchronized small-gap examples, not an orbit of the [quadratic Moore-board update](../moore_binary_matrix_automata_20261203/README.md). In particular the one-arc reversible mechanism should not be equated to an exactly capped Moore two-cycle.

Run node audit.js. It recomputes the literal phase counts, complete small and large inverse tests, entropy change supports, the global all-order certificate, and the square.

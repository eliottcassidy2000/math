# Adding 200 before and after a sevenfold vertex insertion

**FINITE-EXACT.** The old nine-vertex 113-path tournament admits five physical flips that raise its path count to 313. The same five flips on its ten-vertex 791-path extension raise the height to 2191. These are the hypotenuses of \((15,112,113)\) and \((25,312,313)\) and their septuples. The commutation takes place on the actual labelled tournaments: throughout, adjoining site 9 with its original contacts gives exactly the corresponding larger board. Exact septupling holds at the two ends.

Start with outgoing masks \((502,508,280,497,480,452,388,4,128)\) on sites 0 to 8. Site 9, when present, beats precisely \(0,2,4,7,8\) (mask 405). Reverse these unordered old-site pairs:
\[
 (0,2),\ (0,3),\ (1,2),\ (4,5),\ (5,7).
\]
Direct spanning-path counts in the four strong tournaments are respectively 113, 313 on the smaller pair and 791, 2191 on the larger. The independent [113-to-791 insertion proof](../triple_15_112_113_20261201/EXTENSION.md) gives the original orientation and nine-site lower bound.

**Five common flips are necessary when the starting order is nine.** The universe comprises every nine-site tournament with a separate possible tenth vertex. For each of the 191536 unlabelled old boards from nauty, compute ordinary paths by subset recurrence. On those of height 113 or 313 test all 512 contact masks to the added vertex. This gives 10 successful masks over the 113 boards and 16 over the 313 boards, counting separately on one representative of each old isomorphism class. For each pair of successful masks try all permutations of the nine old sites which carry one contact mask to the other. Count differing old arcs for each such permutation. The minimum is five. Thus keeping the added site and every one of its arcs fixed rules out two common flips throughout this universe. The claim concerns order nine and a fixed contact mask.

If the contacts may change, reverse just \((3,5),(5,8)\) in the same nine-site start to get 313. Adjoining site 9 with mask 165 now gives 2191. The original mask 405 differs on sites 4,5,8. The alternative mask 417 gives 791 on the same starting board and differs from 165 on only 2,8.


**A common site for recursive substitution is already ruled out by two twins.** Suppose the two endpoint insertions must keep the added vertex and its contacts fixed, and a single old site must accept the same substitution at both ends. Test just duplicating this site into two vertices, with one arc between them and identical external contacts. For each of the 10 successful 113 insertions and 16 successful 313 insertions, test all nine sites and count ordinary paths after duplication on both boards. Keep the cases where the factor of seven survives. Record the pair (number of old vertices beaten by the inserted vertex, indicator that it beats the site being duplicated). The possibilities are
\[
\begin{array}{c|l}
113\to791 &(4,0),(5,1)\\
313\to2191 &(3,0),(4,1),(5,0),(6,1).
\end{array}
\]
The two sets are disjoint. Relabelling the old sites while fixing the insertion and the site to be doubled preserves both readings. Hence **no** nine-site presentation of this commuting square has a common old site that can even be doubled this way while retaining both septuples, regardless of the number of old-site flips. This includes the particular old site which accepts arbitrary tournament substitution at the 113 endpoint by itself. The exhaustive checker computes the doubled boards and this additional table.

## The separate pair 2447 and 2647

The [catalogue](CATALOGUE.md) gives a one-core-flip \(2447\to2647\) with synchronized five-row scores. Its septuple counterpart also needs only one core flip. The 14-site starting core has masks
\[
 (16366,16348,16376,16368,16289,16322,16016,4096,2240,384,896,1664,12032,3968).
\]
Reverse \(13\to8\). Both endpoints are strong and ordinary counts are \(17129\to18529\). In the [one-return-arc formula](PRIMES.md) the left profile is \((71,75,29)\) and the right dual changes from \((69,165,5)\) to \((111,147,13)\), giving \(71\cdot42-75\cdot18-29\cdot8=1400\).

Append a downstream transitive suffix of length 35. Mark the five ranks \((3,5,14,21,34)\) and swap suffix ranks 14 with 15 and 34 with 35. The marks finish at \((3,5,15,21,35)\). Their tetrahedral score gain is \(105+595=700\), and both endpoints satisfy \(H=2S+1\). Label the three physical reversals in their initial orientations by \(9\to16,\ 8\to17,\ 18\to7\), respectively. All three sums are 25. Their six physical endpoints are distinct, so the assignments extend to a bijection onto \(1,\ldots,49\). These are exactly the three [old square-sum leaf contacts](../square345_pollock_20261203/README.md). The 14-site start here and the earlier four-flip repair's 17129 endpoint are separately specified tournaments.

The two-prime pair shares the additive differences 200 and 1400 horizontally. The five-common-flip construction above also keeps the *vertical* insertion literal across that horizontal change; for 2447 and 2647 the lower and upper witnesses have been specified separately.

Run `python3 -B cross200.py` for all ordinary heights, connectivity, changed arcs, suffix ranks, and square-sum labels. To reproduce the nine-site minimum run `c++ -O3 -std=c++20 cross200_min.cpp -o /tmp/cross200-min` and `gentourng -q 9 | /tmp/cross200-min`. The extension count splits paths at the new vertex, using counts of paths ending before it and starting after it over complementary subsets.

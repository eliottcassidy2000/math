# Full SCC-centroid blindness first occurs at nine vertices

Ordered session 141/223, manifest 000100-short-collisions-stb-bound, pinned crypto-notes a9d52cd52f439085d5bcb306a8c318cd258878e9 (manifest only, no attack research). Independent exhaustive tournament theory following 098–099. For every subset size j let x^(j)_v distribute one unit per j-subset uniformly over its induced top SCC.

## Exact regular n9 census
Fix vertex0's outneighbors to labels1..4, then enumerate orientations of the other 28 arcs respecting degree4 via the remaining-degree pruning of 099. There are 46,144 such normalized labeled boards, hence 3,230,080 regular labeled tournaments. To take isomorphism orbits, for each unvisited board choose each of its nine vertices as root0, map its four outneighbors bijectively to labels1..4, its four inneighbors to labels5..8. This generates its normalized orbit; delete that set and continue. The normalized orbit size is 9*4!*4!/|Aut|. Exact census:
- 15 isomorphism classes.
- Aut orders in enumerator order: 9,1,1,1,3,1,3,3,1,1,3,81,1,9,3.
- Five have uniform fourth centroid; four have uniform fifth centroid; exactly four are uniform at EVERY subset size. Every class is uniform at sizes1,2,3,6,7,8,9.
- Three of the four fully flat classes have automorphism orders9,81,9 and are vertex-transitive. The fourth has Aut order3, hence cannot act transitively on nine vertices.

For each nonempty subset S, compute every v's reachable vertices within the induced subtournament by iterating outneighbor union. The top SCC is exactly the set of vertices reaching every vertex of S. Add 2520/|top SCC| at each such vertex (integer scale divisible by 1..9). This makes all centroid comparisons exact integers.

## Explicit counterexample (all levels flat, three vertex orbits)
011110000
001101100
000111010
000010111
010001101
100100011
101001001
110010100
111000010

The only automorphism image lists are the identity, (3,7,4,6,8,1,0,5,2), and (6,5,8,0,2,7,3,1,4), using indices0..8. Its three vertex orbits have size3. The scaled centroid at each vertex, for j=1..9, is
2520,10080,23520,35280,35280,23520,10080,2520,280,
exactly 2520*C(9,j)/9. Thus the entire subset-size-graded geometric signature is blind to a genuine 3-orbit asymmetry.

This is the FIRST size for a fully centroid-flat nonvertex-transitive tournament: size2 uniformity forces regularity and hence odd n. For n1,3,5 the regular tournaments are vertex-transitive (for n5 the unique type is cyclic; directly enumerate degree2 boards). At n7 the complete census 099 contains two flat types, both vertex-transitive, and one polarized type. This also shows that the SCC-face dictionary of 097 cannot be upgraded to an automorphism orbit dictionary using only these mean vectors.

Three roots: the old 9-clock named partner modes invisible to a shore projection, tournament automorphism towers and A000568, and Rule90/Gilbreath distinction between an entire uniform marginal tape and a named structural witness. The result is an exact finite counterexample to an observer's sufficiency, not a counterexample to any open theorem about all tournaments.

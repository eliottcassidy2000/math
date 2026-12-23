# Complete seven-vertex regular tournament SCC-centroid census

Ordered session 140/223; manifest 000099-xor-backdoored-oracles-secure (manifest only, no attack or cryptographic source work). Independent exact labeled tournament census continuing 098's diamond-divergence law and A000568 structural program.

For regular n=7, the labeled census gives exactly 2640 tournaments, split by fourth-centroid defect vector A-3B as follows:
- 960 with zero vector;
- 1680 with sorted vector (-2,-2,-2,0,2,2,2).
The latter gives exactly three negative ports, one central zero port, three positive ports.

These are precisely three isomorphism classes:
1. Cyclic carousel on Z/7 with winning differences {1,2,3}: Aut order7, labeled orbit720, defect zero.
2. Paley on Z/7 with winning differences {1,2,4}: Aut order21, orbit240, defect zero (DRT).
3. A nonzero-defect tournament with adjacency rows
0111000
0011100
0001011
0000111
1010010
1100001
1100100
Aut order3, orbit1680.

All are regular. The first and second are nonisomorphic because their ordinary automorphism orders differ (or DRT property); third differs by the centroid. Orbit sizes sum 2640, exhausting the exact labeled census. Thus there are precisely two centroid-flat isomorphism types and one polarized type, not just a sporadic witness. The polarized type's order-three automorphism acts on its three positive and three negative ports; since an element of order3 cannot fix all vertices and its orbit structure preserves the named defect values, it cycles at least one triple. Both triples cycle: fixing four vertices in a tournament of this type would force the other triple to be a module, whereas direct adjacency of the supplied witness excludes this (or enumerate its 3 permutations).

## Reproduction
Enumerate all upper-triangle edges in lexicographic order. Maintain outdegree d_i and remaining incident edges r_i. Try both orientations and discard a branch as soon as d_i>3 or d_i+r_i<3 for either endpoint. At a full board, enumerate every cyclic unordered triple and each common sink; add 1 to A on its three vertices and +1 to B at the sink. Count the sorted A-3B vector. To compute ordinary Aut of each displayed representative, recursively assign a permutation image one vertex at a time, rejecting any choice that fails adjacency to a previously assigned vertex. Exact integer pseudocode, no floating point or random trials required.

This is a clean finite 3+1+3 tetrahedral-port structure: the first regular order where the fourth centroid distinguishes types, with stabilizer orders 7,21,3. Three historical roots: earlier odd/even A000568 and converse-pair metagraph counts, Paley field/cyclic-chart distinctions, and the 3+1 rooted tetrahedral symmetry pattern. The centroid does not determine even the entire n7 regular class; in particular the flat carousel and Paley remain distinct.

# A natural-number bucket ledger for the tournament metagraph

This ledger describes the entire colored multigraph at each size, including loops and parallel lines, and reconstructs the ordinary class graph before merging converse nodes. It does not claim that a graph-level ledger determines individual tiling words, or that canonicalization can be skipped. It builds on the [orbit-refined parity layers](https://github.com/eliottcassidy2000/math/blob/77980ae1f976fe11bb93f97a6d753381f7cc4277/05-knowledge/results/metagraph_orbit_refined_parity_20261208/README.md) and the [sigma-twin theorem](https://github.com/eliottcassidy2000/math/commit/b805877033388c502e3e472850b453f01ba1aa16).

## Natural-number format and interpretation

At each size, give a class its lexicographically least tournament adjacency word over all relabelings. A merged node takes the lesser of its two converse codes, then the merged keys are ranked 1,2,... . At a non-self-converse node, this choice defines sheet 0 (the lesser class), with its converse sheet 1. At a self-converse node there is only sheet 0.

A vertex row is (i,s,A,M), with i its rank, s=1 or 2 the number of sheets, A its automorphism order, and M the number of tilings presenting that merged node. Here s and A are needed to read off A000568 and Hamilton counts; M can also be recovered as the antipodal degree. In particular
    A000568(n) = sum_i s_i
    H_i = A_i (M_i / s_i).
There is no ambiguous rounding: automorphisms act freely on Hamilton words and each ordinary class contributes H/A presentations.

An edge row is (i,j,a,b,c; B,O,T,X) with i≤j. The mask coordinates count fixed tiles changed, reflected pairs changed at both sites, and reflected pairs changed at one site, respectively. Sort rows lexicographically and omit zero rows. B counts blue edges, O counts mirror loops (reflection swaps their endpoints), T counts pairs of ordinary black twins, and X counts the crossed pairs among T when both endpoint nodes have two sheets. Otherwise X=0. These are natural numbers with 0 allowed and 0≤X≤T. To read the merged graph, forget X and put down B blue edges, O mirror loops, and 2T black edges. A loop has two ends. The familiar full-flip graph is layer (f,r,0), with f fixed tiles, r reflected pairs, and O=0.

Unmerge the graph by these rules:

- A blue edge connects the two single sheets. A mirror loop stays a loop at a one-sheet node and connects opposite sheets at a two-sheet node.
- A black twin between one-sheet nodes gives two edges. Between a one-sheet and a two-sheet node it gives one to each sheet.
- Between two two-sheet nodes, place T−X lines on each parallel pairing and X on each crossed pairing. For a merged loop the crossed placements both go between the two sheets, while parallel placements make a loop in each.

These rules count each underlying line orbit exactly. Changing a node's choice of sheet swaps X with T−X on its incident nonloop two-sheet rows; it makes no difference to a loop. Thus X is the extra number required by this format, not an absolute sign on an unmarked vertex. In general you cannot infer it from T: on a triangle of two-sheet nodes, all parallel twins lift to two triangles, while one crossed twin lifts to a 6-cycle. Adding a pendant black twin at each corner also makes every half-black degree odd, so the parity constraint alone cannot decide between the two abstract lifts. This is a limitation of the recording scheme without X, not a claim that both abstract graphs occur as tournament metagraphs.

## The small readable example

Order four has three merged buckets: transitive (ID 1), the paired source/sink triangle classes (2), and the strong four-class (3). Their vertex rows (i,s,A,M) are
    (1,1,1,1), (2,2,3,2), (3,1,1,5).
The full-flip rows (i,j;B,T) are just
    (1,3;1,0), (2,3;0,1), (3,3;1,0).
So ID 3 receives one blue edge from ID 1, two black twin edges from ID 2, and one blue loop. Its five ends decode H=5. ID 2 has two ends but each of its two classes has H=3, not 2, because its three path rotations have been identified.

## Positive generator and all levels

For an ordered pair of tile words (u,v), give each fixed tile weight 1 if unchanged and x if changed. Give each reflected pair weight 1,y,z for no change, both changed, one changed. Multiply the local weights and send the monomial to the bucket of the two endpoint classes, tagging reflection and sheet as above. This is a nonnegative matrix generating function: the kernel is a tensor product of 2-state factors on fixed tiles and 4-state factors on reflected pairs, and the outer sums use the class indicator matrix on both sides. Ordered entries with equal class are converted by discarding the identical-word cases and counting the two orders of each genuine edge once. Setting x=y=z=1 before preserving the tags erases the routing: the all-pairs kernel becomes all ones and the matrix is just the outer product of the node masses.

To grow from n to n+2, insert one new endpoint at each end of the named path. The old central tile set is invariant under reflection; the new shell contains one fixed tile and n−1 reflected pairs, since the tile dimension rises by 2n−1 and the fixed count rises by one. For each fixed ordered pair of central tilings, the exact shell factor before class routing is
    2^(2n−1)(1+x)(1+y+2z)^(n−1).
Append the shell bits, form the two enlarged words, then classify, color and bucket them. Carry a stationary diagonal word-pair record when the central endpoints coincide: the shell may turn it into a genuine edge. This is a positive recurrence for the presentation ledger, not an assertion that the coarser graph recurs by multiplying the aggregate buckets.

Why not recur using only merged nodes? At order five take the forward tournament except for 4→0. It has nine Hamilton paths. Deleting the first and last vertices of the path 40123 leaves the transitive triple 012; doing so along 34012 leaves the cyclic triple 401. In fact the nine paths split 3:6 by these central types. Thus a merged node does not have a single parent under shell deletion. To track incidence between orders, one may append central node identifiers to both endpoint rows before incrementing a bucket, or keep the tile words for exact transport. This is the first point where a simple scalar list must become a joint list; the obstruction is already on five vertices.

The replay compares each decoded colored edge with direct enumeration of the unmerged class graph for every layer through n=6 (17,621 nonempty merged layer/endpoint rows at n=6). It is a correctness certificate and a format, not a fast oracle for A000568.

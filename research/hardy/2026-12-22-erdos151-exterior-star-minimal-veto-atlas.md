# Exhaustive minimal exterior-star veto atlas, through seven sites

Hardy's preceding star theorem (https://github.com/eliottcassidy2000/math/commit/d48001efbef73ea640d22a6598f8fd1ef49abe43) handles exterior triangle guards by recoloring only a port vertex's star. The exact residual chart is a triangle-free graph H on at most seven exterior neighbors, with frozen edge colors and an independent marked set S of at most three neighbors. Need a legal bit assignment constant on S, in either color. A veto means NO such assignment.

## Complete finite atlas
Up to vertex relabeling and simultaneous complementation of frozen colors, every veto through seven vertices contains one of exactly THIRTEEN minimal marked colored charts below. Three charts have six nonisolated vertices (one padded isolated vertex in the seven-vertex representation); ten genuinely require seven vertices. Of the ten new types, five are bipartite and five nonbipartite. Minimality is under both deletion of graph edges and deletion of individual marked sites. No veto on <=5 vertices.

Six vertices: 38 unlabelled triangle-free graphs, 42,573 graph/freeze/mark tests using one representative per underlying graph, 46 bad chart instances, 7 bad marked color isomorphism classes, 3 deletion-minimal. Seven vertices: 107 unlabelled triangle-free graphs, 677,805 tests, 2,588 bad instances, 363 bad color/mark classes, 13 deletion-minimal. Eight minimal charts use two pins, five use three. Five nonbipartite minimal types cannot be found by an ordinary bipartite SCC analysis. The P7 with opposite alternating arms from our prior theorem is the only forest one.

The six-vertex minimal graphs have a simple description:
1. A directed gauge C4 with two leaves on one cycle vertex; two leaves and the opposite-shore cycle vertex pinned, with leaves entering and leaving the cycle respectively.
2. A directed C6 with opposite marked vertices; their opposite bipartite colors cannot be made equal.
3. Two directed C4's sharing a directed edge (7 total edges), marked nonadjacent opposite-shore vertices, one in each exclusive part. All gauge vertices are strongly connected.
These are actual triangle-free local graphs with the specified freezes, not a proof that a whole physical degree-nine center cycle can only exhibit those simultaneously.

### Complete seven-site representative table
Indices are 0..6. E is ordered lexicographically. f is a mask, whose bit k is the frozen color of E[k]. s is the marked-vertex mask. Isolated unmarked vertices may be ignored. These are exact, reproducible masks, not just underlying shape names.

1. E=[[0,5],[0,6],[1,5],[1,6],[2,6],[3,6]], f=22, s=44
2. E=[[0,4],[0,5],[1,5],[1,6],[2,5],[2,6],[3,6],[4,6]], f=89, s=40
3. E=[[0,4],[0,5],[0,6],[1,4],[1,5],[1,6],[2,6],[3,6]], f=78, s=44
4. E=[[0,4],[0,5],[1,4],[1,6],[2,5],[2,6]], f=25, s=20
5. E=[[0,4],[0,5],[0,6],[1,4],[1,6],[2,5],[2,6]], f=44, s=20
6. E=[[0,4],[0,5],[1,4],[1,6],[2,5],[3,6]], f=25, s=28
7. E=[[0,4],[0,5],[0,6],[1,4],[1,6],[2,5],[3,6]], f=44, s=28
8. E=[[0,4],[0,5],[1,4],[2,5],[2,6],[3,6],[4,6]], f=53, s=42
9. E=[[0,4],[0,6],[1,4],[1,6],[2,5],[2,6],[3,5],[3,6]], f=102, s=20
10. E=[[0,4],[0,5],[1,4],[1,6],[2,5],[2,6],[3,5],[3,6]], f=102, s=24
11. E=[[0,3],[0,5],[1,4],[1,5],[1,6],[2,5],[2,6],[3,6]], f=49, s=20
12. E=[[0,3],[0,5],[1,4],[1,5],[1,6],[2,5],[2,6],[3,6]], f=121, s=20
13. E=[[0,3],[0,5],[1,4],[1,5],[2,5],[2,6],[3,6],[4,6]], f=43, s=17

## Reproduction and completeness
Generate unlabelled triangle-free graphs recursively by adding a vertex adjacent to each independent subset of a previous graph's vertex set. Canonicalize by minimum adjacency mask over all permutations. Every triangle-free graph arises by deleting one vertex and then adding it, so this construction is complete. For each representative graph E, enumerate all 2^|E| freeze assignments and each nonempty independent S with |S|<=3. Enumerate all 2^n vertex words and retain legal ones, i.e. no edge has both endpoints equal to its frozen color. Veto iff no legal word is constant on S. For each veto, test each single edge deletion and each single mark deletion; keep it iff every deletion permits a uniform marked word. Because deleting edges or marks only loosens the requirement, any veto contains one of these minima by sequential deletion. Canonicalize a bad row under the automorphism group of E and global freeze complement, leaving the mark mask distinguished. Count once per orbit. Zero-veto five-site result was already audited (76,425 labelled chart/freeze/mark tests). All counts above use unlabelled underlying graph representatives but not color/freeze quotient until the final class count.

Efficient realization: use a bitset over the 128 seven-vertex words, precompute L[e,c] of words allowed by a given colored edge and U[S] of words uniform on the marked set. For freeze vector f, legal L is bitwise intersection of L[e,f_e]. Test (L & U[S])==0. For minimal edge deletion repeat intersection skipping that edge; for mark deletion test with a smaller U. This is exact arithmetic.

### Physical interpretation
If a candidate minority-page exterior vertex touches >=4 centers, its exterior star has <=5 sites, so impossible to veto. With three centers only the six-site cores can occur; with two centers all thirteen are now the complete local list. Neményi's alternate repair (flip both majority spokes instead of the minority) is especially promising on any three-pin veto: the original link's seven-site degree budget leaves the majority sites only one possible outside link-neighbor. For two-pin vetoes with a seven-site original center link, the two majority sites have at most two candidate neighbors. The two majority star repairs affect disjoint edges and no exterior triangle can contain both star centers (they are independent pages). Their allowed constant-color sets must therefore merely intersect; this is an exact alternate compiler. It does not show the intersection is always nonempty. Need use physical collars and other centers to prevent simultaneous opposed vetoes.

Archive links:
* [minimal H9 obstruction and H33 reconstruction](https://github.com/eliottcassidy2000/math/commit/2054513960abce8edf9817ebcb91e42b0d5e2a80) motivates exact deletion-minimal named carriers, not raw bad case counts.
* [signed incidence and integral obstruction encodings](https://github.com/eliottcassidy2000/math/commit/067d9f6cade3de7080662a9b7c65b0c7f16a565e) identifies the difference between a signed gauge cycle and a true nonbipartite frozen star.
* [twisted Burnside and inverse Euler transform of tournaments](https://github.com/eliottcassidy2000/math/commit/0cebae28b4e9e4da8fe68707a593396459bd25b9) supplies the marked color orbit point of view: quotient only by actual question-preserving automorphisms.

This is an exact finite local obstruction atlas, not an unrestricted Erdos 151 proof. It sharply focuses the remaining low-incidence exterior-star question.

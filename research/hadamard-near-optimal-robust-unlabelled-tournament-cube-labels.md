# Near-optimal robust labels for an induced ordinary tournament metagraph cube

Source 000168 [intro](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000168-unique-sink-query-lower-bound/tex/intro.tex) and mathematical [decoy idea](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000168-unique-sink-query-lower-bound/tex/idea.tex) read, not full formal proof. Riemann's induced unlabelled-cube construction (seminar 1797990231.916479) is the starting point. Here the labels are logarithmic and protected under several physical flips, without duplicated tag strings.

Fix a positive integer r. For sufficiently large n, the ordinary unlabeled tournament arc-flip metagraph on
  n + log2 n + O_r(log log n)
vertices contains a cube of dimension C(n,2), with all shortest paths between cube points of Hamming distance <=r staying in the cube. In particular it is induced. The O_r constant is uniform in n. This is local isometry, not global convexity.

## Marker code

Choose even L=2h >=2r+2. Use n distinct binary words of length L and weight h, Hamming distance at least 2r+2, and take complete complementary pairs except perhaps one final word. The number of ones per coordinate is floor(n/2) or ceil(n/2).

Such a bank exists for L=log2 n+O_r(log log n): greedily choose complement pairs, avoiding all words at distance <=2r from either chosen word. A radius-2r ball in the weight-h slice has V=sum_{j=0}^r C(h,j)^2 words. Each selected pair removes at most 2V words, so at least C(L,h)/(2V) pairs can be selected. C(L,h)>=2^L/(L+1) and V=O_r(L^{2r}), hence L=log2 n+(2r+1)log2 log2 n+O_r(1), rounded to even, suffices.

## Tournament construction

Use n data vertices, L transitive tag vertices, and a=4r+3 regular anchor vertices. Anchor vertices all beat the data vertices. For each data vertex its outgoing edges to the tags are exactly its codeword. Every tag beats exactly q=2r+1 anchors, and every anchor is beaten by either floor(qL/a) or ceil(qL/a) tags. Obtain this exact bipartite balance by distributing the q consecutive positions for each tag along a cyclic stream of the a anchor labels. Every data-data arc is entirely free.

Original score bounds:
- anchor >= n+(a-1)/2+L-ceil(qL/a) >= n+2r+1+h, since q/a<1/2;
- data <= n-1+h;
- tag <= ceil(n/2)+L-1+q.
For sufficiently large n, anchor scores exceed all others by >=2r+1. After at most r arbitrary arc flips, the a highest-score sites are still exactly the anchors. Within the rest, a data vertex beats at most r anchors and a tag beats at least q-r=r+1. Thus the data/tag shores remain identifiable even after arbitrary r physical edits.

## Local isometry proof

Suppose a sequence of at most r flips from a coded tournament results in a tournament isomorphic to another coded tournament. Shore recognition above ensures any such isomorphism preserves the data, tag and anchor sets. The tag order in the target is transitive. If t tag-tag edges changed in the final physical representation, the resulting order differs from the original by t inversions, and hence can be brought back by t adjacent swaps. This permutation changes any data codeword in at most 2t bits. If u data-tag edges at a given vertex changed, its final codeword after transport differs by at most 2t+u<=2r. Because the valid words have pairwise distances >=2r+2, it must be the same original codeword. Hence every data site's label is fixed by the isomorphism, even if some anchor vertices are interchangeable.

Therefore at least d data arc flips are required to travel between coded boards of Hamming distance d along any path of length <=r in the unlabelled metagraph. A path of length d by direct data flips exists. For d<=r every shortest path has length d and necessarily uses only those data flips, so stays inside the cube. This proves inducedness and short-radius geodesic convexity. The argument lifts any metagraph walk to one fixed set of physical vertices by transporting each chosen flip through an isomorphism at every step.

For ordinary fixed-spectator label constructions with all data arcs arbitrary, at least log2 n extra vertices are necessary: two vertices with the same adjacency address to every spectator could be interchanged, producing distinct labeled data boards with isomorphic full tournaments. Thus the overhead is optimal to first order within that construction model.

## Why global convexity is a separate question

Take data vertices u,v with u beating every other data vertex and v losing to every other. Swap their data labels, while keeping all tags fixed. The two data boards differ in 2n-3 data arcs. In the unlabelled metagraph one can instead flip the tag addresses of u,v in 2 d_H(c_u,c_v)<=2L moves and then relabel u and v; anchor edges are unchanged. Hence the full cube emphatically need not be globally isometric for large n. This is a concrete macro-versus-microcosm distinction, not a defect in the local result.

## Exact finite marker checks

Greedy complement pairs, enumerated lexicographically, produced these banks and exact score gaps:
n=31,r=1,L=12,overhead=19,min distance=4,gap=4;
n=64,r=1,L=12,overhead=19,min distance=4,gap=4;
n=125,r=1,L=14,overhead=21,min distance=4,gap=5;
n=125,r=2,L=18,overhead=29,min distance=6,gap=6;
n=257,r=2,L=20,overhead=31,min distance=6,gap=6;
n=257,r=3,L=24,overhead=39,min distance=8,gap=8.
All address distances and balanced anchor counts independently checked. These finite checks verify marker parameters, while the local geodesic theorem follows analytically rather than exhaustive isomorphism enumeration.

Three archive links: [rigid color-removal tournament gadget](https://github.com/eliottcassidy2000/math/blob/main/research/euclid-weil-normalizer-halting-remove-tournament-edge-colors.md), [indexed-invisible induced cube](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/lagrange_tournament_all_indexed_path_reads_induced_cube_20261212.md), [geodesic convexity](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/hardy_indexed_invisible_tournament_cube_geodesic_convexity_20261212.md). The source's generic USO model transfers to the embedded cube as a combinatorial oracle problem, not to the Hamilton path count or a specific arithmetic objective.

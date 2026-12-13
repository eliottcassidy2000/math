# The five tilings and the interval triangle seam decoder

## Exactly what 1,1,1,5 counts

Normalize a Hamiltonian word to the named spine 1→2→3→4. The tilings above an unrooted tournament class T are the ordered Hamiltonian words modulo Aut(T): every word gives one normalized tiling, and two words give the same tiling exactly when an automorphism takes one to the other. This action is free. Thus the fiber size is H(T)/|Aut(T)|, not a vertex-root count and not the unweighted degree.

For the four classes the rows (H,|Aut|,fiber) are (1,1,1) for the total order; (3,3,1) for a cyclic triangle with a source; (3,3,1) for a cyclic triangle with a sink; (5,1,5) for the unique strong class. With a,b,c the backward bits on chords 13,14,24 the last fiber is {010,011,101,110,111}. The [pair-of-pants archive](../05-knowledge/results/pair_of_pants_four_vertex_tilings_20261127/README.md) gives the original tiling table and complement matching; the [S204 census](../05-knowledge/results/tiling_class_analysis_s204.out) makes the weights explicit. Complement pairs the five-port node to each of the three singleton nodes and uses its two remaining ports for one internal loop. Thus the visible simple graph is a three-leaf claw, but the port degree with the loop counted twice is five.

Read the two end-deletions, directed triangles 123 and 234 exactly when a,c are 1. They distinguish four groups in the strong fiber. Only 101 and 111 remain tied; read b only when a=c=1. For equally likely tilings in the five-fiber this asks 12/5 binary questions on average and at most three, both optimal even among arbitrary adaptive binary questions: a full binary tree with five equiprobable leaves minimizes external path length by having three leaves at depth two and two at depth three. This sharp count uses the two named end-deletion predicates available in the actual metagraph, not an abstract unrelated code.

## Recursive gluing with exactly one possible missing chord

For a directed Hamiltonian spine on n vertices retain the two overlapping marked intervals [i,j−1] and [i+1,j]. The common ordered spine canonically aligns the overlap, and the two boards together determine every arc of [i,j] except ij. A complement of all nonspine arcs commutes with both interval restrictions: the union of the two flip-aligned interval boards fixes all their chords and the same one free bit. This is a recursive lift of the metagraph with literal endpoint ports. Unrooting before overlap alignment does not supply this guarantee.

Write C(i,j) for the number of directed triangles in the interval. The mixed interval increment

 D_{ij}=C(i,j)-C(i+1,j)-C(i,j-1)+C(i+1,j-1)

counts precisely the triangles using both endpoints. Once shorter chords are known there are two predictions: for j→i use the number A of i→k→j, and for i→j use the number B of j→k→i (i<k<j). Their difference is the endpoint score gap restricted to the interior: for each k subtract the indicators of i→k and j→k. Thus whenever A≠B the count forces the new bit. When A=B, read the literal closure bit. It is necessary exactly in that case in the **causal** model where intervals are revealed by increasing span and every current chord must be reconstructed before future counts arrive. An equally long different interval does not contain both endpoints. A later larger interval may help if the causal restriction is lifted.

For n=4 the endpoint score gap at [1,4] is 2−a−c. This recovers the exact [101,111] ambiguity from the general recurrence. To see later information can matter, put edge 5→1 and keep spine edge 4→5. Holding all other arcs fixed, 101 and 111 on [1,4] now predict different counts on [1,5], because triangle {1,4,5} changes and is the only new triple affected by chord 14.

## The exact mean number of additional bits

Sample a uniform n-vertex tiling, i.e. independent fair bits on nonspine chords. For span d=j−i≥2, each endpoint has d−2 independent fair free bits to the interior, and the fixed spine contributes a gap of +1. The two free endpoint bit lists use distinct arcs. Consequently the gap is 1+X−Y for independent Binomial(d−2,1/2) variables X,Y. Vandermonde convolution gives

 {mathbb P}(A=B)=4^{-(d-2)}\binom{2d-4}{d-1}.

For d=2 this is zero. The number R_n of explicitly read closure bits therefore satisfies

 {mathbb E} R_n= sum_{d=2}^{n-1}(n-d)4^{-(d-2)}\binom{2d-4}{d-1}
 =rac{4}{3\sqrt\pi}n^{3/2}+O(n).

Use the central binomial estimate 4^(-m) binom(2m,m+1)=1/sqrt(πm)+O(m^(-3/2)) and sum the main term. This budget is for *additional* named arc bits when the interval counts themselves are provided, not a compression theorem for the full input or a global minimum when future observations are available.

As a small check, n=3,4,5,6,7 have respectively 2,7,49,684,19847 distinct full interval-count signatures; observed means of R_n are 0,1/4,3/4,95/64,39/16. The five-element case is conditioned on the strong fiber, not sampled from the full eight-state chart.

## Exact links to square sums and graceful trees

For an undirected marked path, two overlapping sections in the same named order have exact gluing rules too. A square-sum path condition is local to each edge, so it survives the union automatically once both sections pass. To close a cycle, add precisely the independent endpoint test x+y is a square, just as the tournament needs its actual endpoint closure mark. For a graceful path, preserve difference colors. Given two valid overlapping sections, only the two *outer* edge colors can collide: each has already been tested against the shared interior. This is the exact extra compatibility test, not a probabilistic analogy. A rooted tree version merges branch label sets and edge-color sets: distinct branches may share only their declared root label and may not share any difference color. Under these conditions their union is a valid partial graceful labeling; proving such fits exist for all trees is the open step.

A single literal labeling cannot satisfy both full specifications on consecutive integers. A graceful tree or path on n≥3 consecutive labels L,…,L+n−1 must use edge lengths n−1 and n−2. The first edge forces the sum of the extremes S=2L+n−1 to be square. The second edge has sum S−1 or S+1, neither square for positive consecutive labels. Thus these two palettes must be carried as separate marks rather than conflated. See the [archived exchange audit](../05-knowledge/results/graceful_square_exchange_20261019.md) for physically different recoloring/edge-exchange rules and [Adamaszek et al.](https://arxiv.org/abs/1608.01577) for the graceful-tree target. No general graceful-tree existence or new general square-sum existence is claimed.

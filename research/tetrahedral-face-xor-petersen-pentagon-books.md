# One XOR rule, two pentagon books: from the tetrahedron to the Petersen graph

The local mod-2 stencil for center weights 3 and 5 is identical: both are odd, so their centered three-site rule is left XOR center XOR right. This is the odd-center stencil, not Rule 90 itself (left XOR right). On the infinite line each evolves by powers of its own Laurent polynomial over F2; overlapping seed footprints cancel in both. Identical local coefficients do not identify the graphs, their rotations, or their return bits.

## The common operation is the face coboundary

On a connected polyhedral cellulation of a closed surface, put a bit on every edge, modulo flipping all bits incident to any one vertex. The XOR around each face is unchanged by those vertex switches. Equivalently, an edge is a dual edge, and it toggles the two adjacent faces. With a spanning tree of the dual graph this realizes every even face word: route 1s in pairs along dual paths. The kernel is H^1(surface; F2) by the cellular cochain definition. Thus for a prescribed even face word there is one switched edge class on the sphere, two on the projective plane, and four on the torus. This also applies to ordinary triangular, square and hexagonal tilings with honest toroidal periodic boundary conditions. Boundary conditions are part of the comparison.

On the tetrahedron this gives exactly the 8 even words on 4 faces from the earlier Hamiltonian-spine Rule 90 dictionary. At a nonroot node of the Berggren tree, label the four tetrahedral vertices by parent P and the three ordered children. The three faces containing P are coordinates; the face opposite P is their XOR. Equivalently, every face is indexed by its opposite port: give the three child-indexed faces three independent branch bits, and the parent-indexed face is their aggregate. This is a marked local bookkeeping law, not an identification of the integer Berggren maps or the four-regular tree with a tetrahedral graph. [Romik derives the genuine ternary dynamics on the quarter circle](https://arxiv.org/abs/math/0406512).

## Exact pentagon census on the degree-three Moore graph

The diameter-two bound for degree d is 1+d+d(d−1)=1+d². C5 attains it at degree 2; Petersen attains it at degree 3. The latter can be built from two pentagons, one with step 1 and one with step 2 in the outer indexing, plus five matching spokes. In particular, a pentagon from the first rung survives as an induced subgraph. Petersen is also the [antipodal quotient of the dodecahedron](https://doi.org/10.1017/S0004972700025053) (see also [Zaslavsky's signed-graph treatment](https://people.math.binghamton.edu/zaslav/Tpapers/petersen.pdf)). Its regular projective-plane cellulation has six pentagonal faces. In a binary two-sheet graph lift, XOR zero on a pentagon means it splits into two pentagons; XOR one means it joins into a decagon.

There are 64 binary edge signings up to vertex switching with the base labeled, including the disconnected cover. Exactly 32 split six of the twelve Petersen pentagons, but only two of those 32 split six that meet every edge exactly twice. Those two are the two labeled pentagonal face books; both lifts are dodecahedra, not two new unlabeled solids. The total split-count census is:

| Split pentagons | 0 | 4 | 6 | 8 | 12 |
|:--|--:|--:|--:|--:|--:|
| Switching classes | 1 | 15 | 32 | 15 | 1 |

Proof by a small incidence certificate. In order, take the edges
`01 05 57 12 16 68 23 27 79 34 38 85 40 49 96`.
The 12 undirected pentagon masks (bit zero first) are the two rows
```
  143 28689  7682  1144  9152 18724
 4681  2099 12550 16792  3268 26144
```
Each row consists of pairwise one-edge-intersecting masks, and every edge is in exactly two masks per row. Its rank is 5: any dependency forces the coefficients for every pair of its six masks to agree. On the first row the parity read ranges over the 32 even words of length six. Its one-bit kernel has witness edge mask 44, which reads all zeros in the first row and all ones in the second. The all-edge mask reads all ones in both rows. Consequently a first-row word of weight 2 or 4 forces second-row weight 2 or 4 as well: a constant second row would lie in the second-row kernel or its all-edge translate, hence would force a constant first row. In each two-element fiber the second words are complements. This proves the census.

For a separate exact check of which six pentagons cover every edge twice, enumerate the 924 six-subsets of the twelve masks: the only solutions are the displayed rows. Reproducible Python check (the cycle masks themselves can be reconstructed by enumerating simple closed walks of length five):
```python
from itertools import combinations
A = (143,28689,7682,1144,9152,18724)
B = (4681,2099,12550,16792,3268,26144)
assert [F for F in combinations(A+B,6)
        if all(sum((c>>e)&1 for c in F)==2 for e in range(15))] == [A,B]
```
Both rows are face books: each gives a closed cellulation (at a cubic vertex the three incident pair types follow from each edge occurring twice; thus the link is a triangle). The Euler characteristic is 10−15+6=1, so the surface is the projective plane. Each row's unique nontrivial kernel class is its sphere double cover. To check their underlying graphs agree without appealing to uniqueness of an embedding, the vertex permutation (0,1,2,3,4,5,6,7,8,9) ↦ (0,1,2,7,5,4,6,3,9,8) exchanges the rows and preserves the edge set.

## Which cutoff is genuinely shared?

For three regular p-gons at a vertex, angle deficit is 2π−3π(1−2/p)=π(6/p−1). The 3,4,5 faces give tetrahedron, cube, dodecahedron; swapping face size and valence gives the octahedron and icosahedron, with tetrahedron self-dual. At p=6 the deficit vanishes (hexagonal tiling). All zero-curvature regular pairs are (3,6),(4,4),(6,3), exactly the triangular/square/hexagonal triple. The first two Fermat primes 3 and 5 literally supply the odd spherical face sizes. This geometric argument excludes every p≥7 from that particular spherical row, not from being a Fermat prime: 17,257,65537 belong to a different arithmetic mechanism (constructibility). It does not prove there are exactly five Fermat primes.

Source-first links: [tetrahedral spine shadows](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule90-overlapping-tetrahedral-spine-shadows.md), [fixed ports and Petersen transport](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fixed-pole-fringe-and-petersen-odd-holonomy.md). The transferable test for the Rule-90/Gilbreath analogy is to retain a cycle return separately from face parities. This computation does not bound the actual prime wall.

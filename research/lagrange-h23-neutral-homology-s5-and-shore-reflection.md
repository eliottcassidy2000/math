# The S5 representation on the six-site neutral H=23 component

For the connected 240-vertex component described below, the first rational homology is
```
H_1 = 3 S^(3,1,1) ⊕ 2 S^(2,1,1,1) ⊕ S^(2,2,1).
```
The components have dimensions 6,4,5 respectively, giving 31 in total. There is also a commuting shore reflection. Its positive and negative spaces are, respectively,
```
2 S^(3,1,1) ⊕ S^(2,1,1,1)             (dimension 16)
S^(3,1,1) ⊕ S^(2,1,1,1) ⊕ S^(2,2,1) (dimension 15).
```
This is an equivariant refinement of the neutral homotopy rank, not an attachment calculation for the full sublevels.

## The two-shore complex and exact replay

Label sites 0,...,5 and use lexicographic forward-pair bits, low bit first. Fix label 0. The S5 orbits of masks 24 and 28 have 120 each, are disjoint, and are strong boards of Hamilton count 23. A direct replay: relabel by each of 120 permutations of labels 1,...,5; compute H by the end-subset recurrence; for every orbit vertex inspect its 15 flips. No other strong H=23 neighbor occurs. At the two representatives, the within-layer right generators are respectively (12),(23),(45) and (12),(34),(45); the cross edge is identity. These are checked simply by computing the relabelled mask of each flipped representative. For every orbit vertex as the minimum of a possible face, list bits that can be turned on while staying in the vertex bank, and keep a subset iff every subsubset stays in the bank. This gives cubical cell counts (240,480,240,30). Within a layer this is a hexagon times an interval at each of ten components. Each cross block is a prism on the cube from the two common commuting generators (12),(45), with 30 such prisms. The attachment graph is the connected bipartite incidence graph of 2- and 3-subsets of five labels: the first layer subgroup stabilizes {4,5}, the second stabilizes {3,4,5}, and the common subgroup stabilizes their nested pair.

## Representation and reflected splitting

The vertex-space homology is a direct sum over 20 local circles. On each component its stabilizer S3×S2 acts by the sign of S3: the hexagon's three-cycles rotate, its transpositions reverse, and the interval contributes no degree-one action. Each shore therefore gives W=Ind_(S3×S2)^S5(sgn⊗1). By Pieri, e3 h2=s311+s2111.

The prism attachment spaces are contractible. The graph-of-spaces sequence supplies an equivariant short exact sequence with the two copies of W as kernel and H1 of the incidence graph as quotient. It splits over Q by averaging, without an assertion of an integral equivariant split. The graph has edge permutation character h2 h2 h1 and vertex character 2 h3 h2, since layer orientations are preserved by S5. Its reduced first homology character is
```
h2^2 h1 − 2 h3 h2 + h5 = s311 + s221.
```
Combine this with the two local W terms.

For reflection exchange layers and right-multiply by the reversal w=(15)(24) fixing label 3. This interchanges the two generator lists, preserves the common square subgroup and sends identity cross contacts to identity cross contacts, so it acts on the whole cubical chart. On the incidence graph it exchanges a set with its complement, giving the Petersen graph quotient. The positive graph homology has dimension 6, the first Betti number of the 10-vertex, 15-edge quotient (transfer over Q); the negative part has dimension 5. Since the two S5 summands above are irreducible of these distinct dimensions, they are the positive and negative parts respectively. On the local circle kernel, reflection exchanges the two 10-dimensional shores, so both reflection eigenspaces contain one copy of W. This proves the stated rational splitting.

Context: [neutral geometry through H=9](https://github.com/eliottcassidy2000/each-problem/commit/82af773ca32935aed9d9c8f653482907849abe3d) distinguishes levels from sublevels; [the Cayley parity subdivision](https://github.com/eliottcassidy2000/each-problem/commit/94bca5b627d3af60dc17223da0b77a83acdab1bb) is a different Cayley chart retaining edge marks; [the sheaf Euler/Möbius ledger](https://github.com/eliottcassidy2000/math/commit/19443d9b5f048c38fd18d59f194a0269928c3a89) separates alternating totals from individual homology. Here the two rational representations distinguish circles with identical scalar Betti contribution.

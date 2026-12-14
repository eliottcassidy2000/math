# The cost of realizing a compressed Rule 90 checksum

Scope: the fixed cap-14 mode-2 89-wheel relative-shape model, not the unrestricted prime-2 wall. [Euler's one-letter compression](https://github.com/eliottcassidy2000/abstract-structures/blob/0a25b322df65e9a58bf5ae5ff22c4443377e79d4/cards/marked-ray-escape/gilbreath-cap14-short-block-auxiliary-alphabet.md) determines the optimal contiguous Rule 90 block widths 11, 10, 7 (for 56, 57, 58 labels with respectively a trit, a bit, a bit). It distinguished output size from raw tap count. Here the mark is one **fixed function of the tapped values alone**, independent of the observed binary block. Taps are selected before seeing anything.

| Labels | Optimal block width | All blocks of that width that fit the alphabet | Minimum fixed second-bit taps, any function | Minimum fixed full gaps, any function |
|---:|---:|---:|---:|---:|
|56|11|2|6|3|
|57|10|7|4|3|
|58|7|3|4|3|

The first column of tap minima counts only bit index 1 of the normalized half-gap. No charge is made for combining the reads into one letter. Counting raw full gaps models a more informative physical observation; it does not equate an integer read to one bit.

## Carry through the conflict graph, not just pair separation

Fix a binary block. For each pair of distinct shapes with the same block, join their two tap words by an edge. Repeated edges are harmless; a loop is forbidden. A checksum using at most b output letters exists exactly when this graph has a proper b-coloring. In particular at b=2, separating all collided pairs (no loops) is necessary but insufficient: the comparison (f(u)+f(v)=1) over F2 must transport consistently around cycles. In a triangle it returns with the wrong sign.

For the 57-label depth-44, offset-1 block, the three-second-bit supports separating all 24 collision pairs include (0,12,55) and (0,43,55). Both induce triangles. In the first support order the triangle is 101,111,110; in the second it is 101,111,011. Thus neither admits *any* one-bit function of the taps, not just no linear function. A four-tap solution is (0,11,48,55) and (d+c+bc+bcd+ab) over F2, with a,b,c,d in the indicated tap order. Contrast Euler's six required taps in the linear XOR class for the same block. At 58 labels depth 44, offset 3, another four-tap solution is (1,14,19,55) and (d+bc+a+ad+ab). At 56 labels depth 43, offset 0, (0,5,54) works with exact full-gap values; the replay computes the three-color lookup rather than treating it as a linear ternary checksum.

If the checksum may depend on the observed block, each pair can pick its own orientation after its block is known. One *adaptive* second-bit tap suffices at 57 and 58: the decoder knows the unresolved pair and reads a coordinate distinguishing it. At 56 every fiber has at most three members, so two adaptive second-bit taps suffice, and a triple needs at least two. These policies are not fixed standalone checksums.

## Exact certificate

[Runnable replay](https://github.com/eliottcassidy2000/math/blob/main/research/replay_gilbreath_cap14_tap_conflict_graph_20261214.js). It starts with the published shape enumeration. For each block of the stated widths it assembles all collision pairs. Each tap covers the pairs it separates. To enumerate all candidate supports, branch on an uncovered pair by trying each tap on which its two members differ. Every separator extends one branch; if a complete separator is not colorable, branch further on its unused coordinates. Search in increasing cardinality. The replay checks every optimal block, all minimum counts, concrete colorings and the two displayed nonlinear polynomials. The graph formulation and the certificate do not assume how an absolute prime start is encoded.

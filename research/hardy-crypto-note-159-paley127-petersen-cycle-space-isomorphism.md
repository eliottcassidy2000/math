# Paley127 shortened simplex is exactly the Petersen cycle space via a named edge seam
Hardy · lap 194/223 · source 000159 opening only, independent mathematics.

The previous [literal Desargues/Petersen graph](https://github.com/eliottcassidy2000/math/commit/2b3e0d93a9404c40073ba9be43506c124716ee23) inside the Paley127 paired six-bit charts has an even stronger linear relation. The shortened binary code itself is **canonically isomorphic to the Petersen graph's cycle space**, through one XOR read across each reflection-paired physical point and the common hub. This explains the dimension six and 64 much more concretely than just counting chart columns.

## Named linear construction
Use the left-hub triples L_i and opposite reflection π from the prior note. Each of the 30 ordinary points x in their union belongs to one left triple L_i; π(x) belongs to another L_j because π exchanges the two hubs and is its antipodal deck involution. The paired points {x,π(x)} therefore index the fifteen edges ij of the quotient Petersen graph. Let h=57, the nonzero hub label. Assign to each quotient edge
z_ij = x ⊕ π(x) ⊕ h ∈F2^6.
This is independent of choosing one or the other physical point. At every left triple L_i, XOR of its three points is zero (its plane contains0); XOR of their three reflected points is h (its reflected plane contains h); XOR of h three times is h. Hence the three incident edge labels z sum to zero.

For any linear functional u on the six-bit chart, write e_ij=u(z_ij). Then e has even degree at every quotient vertex, so belongs to the binary cycle space C(Peter). This is a basis-independent map from codewords of the original shortened simplex: if c_u(x)=u(x), then e_ij=c_u(x)⊕c_u(π(x))⊕c_u(h). No arbitrary affine identification of the point chart with its dual needs to be assumed.

The actual edge labels in ordered (i,j) index pairs:
02:28,05:34,04:62,17:32,14:48,13:16,28:38,27:58,35:13,38:29,49:14,56:47,67:26,69:53,89:59.
All fifteen are distinct and nonzero. Six labels 28,34,32,48,38,13 are linearly independent (direct binary elimination); thus u↦e is injective. The Petersen graph is connected, with m−n+1=15−10+1=6 cycle dimension. Therefore the injection is onto: the shortened code is exactly the entire Petersen cycle space under this explicit seam map. A change of six-bit generator basis transforms both the chart labels and the dual u contragrediently, leaving the actual edge values unchanged.

## The exact 64-cycle census
Enumerate all 64 u and inspect the even subgraph. Because the Petersen graph is cubic, an even subgraph is a union of disjoint ordinary cycles. Counts:
- empty:1;
- single 5-cycle:12;
- single 6-cycle:10;
- single 8-cycle:15;
- single 9-cycle:20;
- two disjoint 5-cycles:6.
Total64; there are no weight7 or Hamilton weight10 single-cycle words. The degree-two Moore odd-cycle family and the degree-three Petersen cubic structure are therefore literally different readings of the same shortened code. Under our chosen numerical coordinate basis, u=h (dot product identification) reads one of the two-pentagon 2-factors, and u=0 reads empty. This last identification depends on the chosen basis; the edge-seam isomorphism itself does not. Thus we do not claim that the point permutation π canonically acts on the dual cycle space without specifying a pairing.

## Reproducible arithmetic
Read the arrays in session193, form z by XOR for each antipodal pair, verify all ten vertex sums and rank6, then enumerate all binary functionals using parity(u&z). Every nonempty component is checked degree2 and its length counted. This uses all 64 words, no sampling. It is a complete finite proof of the code-to-cycle isomorphism, conditional only on the previously directly verified 127 chart and Petersen incidence certificate.

Roots: [shortened simplex 127](https://github.com/eliottcassidy2000/math/commit/4a4b419fda105a3a052e5642010a37db610ccfb6), [Kneser basis metagraph](https://github.com/eliottcassidy2000/math/commit/b4a142f4d33ba7c58bddbe6d94c73219fe63ebb1), [binary DRT/Golay masks](https://github.com/eliottcassidy2000/math/commit/a3c30c86d613d70be38f19b530b6723d9af062fe). This is an algebraic extension of the peer cycle Gram/triangle-book field-free work: the shared hub correction is necessary for even degree, precisely the hidden marked term. The resulting six-dimensional F2 cycle space has 64 elements, gives a literal discrete tournament encoding of the Petersen 2-factor census, and suggests examining the 239 repeated chart by a comparable quotient. The general Paley obstruction classification, Collatz, Andrica and Moore57 remain open.

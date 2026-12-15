# Five-point Petersen seams recover the tournament data the pentagons forget

[Euler’s five-point boundary construction](https://github.com/eliottcassidy2000/math/blob/71bc16fffa33c3d6f10e86fa44b48eedfc2ebe59/research/m05-petersen-two-pentagon-boundaries-tournament-holonomy.md) places a tournament on the ten marked comparisons of five labels. A Petersen edge joins disjoint two-shores and reads the XOR of the four cross comparisons. The twelve pentagon totals of a difference of two tournaments retain just one bit. In contrast, the actual fifteen marked seams retain five bits and form a binary code of distance six.

Use differences from a fixed tournament, so edge toggles are binary variables and all reads are linear. Toggling the cut of any subset of labels changes each rectangle an even number of times. Reversing all ten edges is also invisible. These operations generate the full kernel.

## A five-read decoder, with 384 possible marked bases

Switch the star of label 0 to zero; the remaining state consists of the six edge bits of K4 on labels 1,2,3,4. Reversing globally, and then restoring the zero star, complements all six bits. This means the remaining candidate state is a graph on those four labels up to complement.

The twelve Petersen seams touching a duad {0,i} are exactly the twelve adjacent-edge comparisons of K4. The seam {0,i}|{j,k} reads x_ij+x_ik, because the two comparisons involving 0 are zero. Thus these seams are differences along the octahedral graph L(K4)=K_(2,2,2), on the six K4 edge bits. Along any spanning tree they determine all six bits up to a simultaneous complement. Conversely a set of those reads with disconnected support cannot recover: each component has an independent complement. In particular exactly five reads are necessary, and there are 384 five-seam bases within this twelve-seam bank. To count them, the octahedral Laplacian has eigenvalues 0,4,4,4,6,6 (within-part contrasts, then constant-on-part contrasts). The matrix-tree product gives (4³·6²)/6=384.

The full kernel therefore consists precisely of K5 cuts and global reversal. The fifteen-seam linear image has dimension five, as independently checked on all 1024 labeled edge-toggle patterns. Pentagon-only data distinguish two outcomes by Euler’s formula; each outcome contains sixteen seam-code words.

## The three other seams upgrade the fault radius

Of the fifteen seams, the three that avoid label 0 are the three partitions of the four remaining labels into pairs. For a representative graph G on K4, the first twelve seams have weight Σ_v d_v(3−d_v). A pair partition adds 1 exactly when its cross-edge count is odd, equivalently when |E(G)| minus the number of selected internal matching edges is odd. Enumerating by graph type up to complement gives:

| representative type | number | weight in first 12 | weight in all 15 |
|---|---:|---:|---:|
| empty | 1 | 0 | 0 |
| one edge | 6 | 4 | 6 |
| two adjacent edges | 12 | 6 | 8 |
| two disjoint edges | 3 | 8 | 8 |
| star or triangle | 4 | 6 | 6 |
| three-edge path | 6 | 8 | 10 |

The full enumerator is 1+10z^6+15z^8+6z^10. Thus the marked seam bank corrects any two wrong bits or five known erasures, and those worst-case radii are sharp. Jointly it tolerates any t wrong bits and e erasures with 2t+e<6. The first twelve reads alone have distance four. This describes a reconstruction of the labeled tournament up to switching and reversal, not a recovery of a geometric filling from the seam incidence.

The [five-point tropical boundary](https://arxiv.org/abs/math/0304218) is the common exact setting. The [square-partition project](https://github.com/aishvar/square-partition) and the [boundary-function draft](https://paths-to-the-boundary.gravity42.chatgpt.site/) motivate separating a seam count from its marked trace; this calculation proves that such a loss really occurs in one finite setting. [Sutherland’s verification notes](https://math.mit.edu/~drew/exotic4sphere/) compare the two formal smooth 4-sphere statements, and the [Alpöge–Claude archive](https://github.com/manolesc/ExoticFourSphere) distinguishes the constructions. Neither those formal statements nor this finite code identify the resulting manifolds or transfer a gauge-theoretic proof.

# Fifteen codes, twelve tournaments, and the 15/16 volume identity

## 1. An exact 15-to-12 quotient, after one XOR

Fix the forward Hamiltonian path \(0\to1\to2\to3\to4\). The [matrix/paired-tiling chart](../matrix_tiling_trijection_five_states_20261205/README.md) has six free chords in the order
\[
02,\ 03,\ 04,\ 13,\ 14,\ 24.
\]
Start with the transitive orientation and let bit 1 reverse the corresponding chord. There are 64 labeled path tilings and [twelve ordinary isomorphism classes](../exponential_graph_mrb_five_vertex_hodge_20261205/README.md).

**Exactly one affine four-dimensional face of the six-dimensional binary space hits all twelve classes**: fix chords \(03,14\) forward. Here “affine face” allows arbitrary affine linear constraints, not only coordinate constraints. To certify uniqueness it is enough to use a short class census, with little-endian bit masks as listed. Four classes have just one path presentation each, at \(0,1,8,32\). Any covering affine 4-space must therefore contain their three-dimensional span \(W\) and be linear. Modulo \(W\), the two distinct 15-path classes meet respectively the residual masks \(\{4,6,20\}\) and \(\{4,18,22\}\). One extra direction can hit both only by choosing 4. This gives exactly the claimed face. Its class readouts, in order \(x=0,\ldots,15\) on the remaining chords \(02,04,13,24\), are:

    canonical mask:  0 11  8 10  5  9 40 41  2 10 10 41  4 12 41 76
    path count:      1  3  9  9  3  5 15 13  3  9  9 13  5 11 13 15

Canonical masks minimize the ten-bit adjacency encoding over all \(5!\) relabelings; path counts test all ordered spanning paths. The two size-three fibers are the nine-path canonical class 10 and the thirteen-path class 41. All other fibers are singleton on this face.

**The raw \(1111\) puncture is wrong**: it deletes the only regular tournament presentation in the face, leaving 11 observed classes. Instead send the normalized torsion label \(x\) to the actual chamber coordinate \(y\) using
\[
 y_2=x_2\oplus x_1,\qquad y_i=x_i\quad(i\ne2),
\]
where bit indices start at zero. This sends the omitted code \(1111\) to face index 11, a redundant 13-path presentation, and preserves the transitive zero. Thus the [15 normalized Ogg/torsion codes](OGG-TORSION-THE-55-REFLECTION-AND-DECISIVE-UNION-PROBES.md) map **onto exactly the twelve isomorphism classes**, with fiber sizes \(3,2,1^{10}\).

This choice even preserves the reflection of the framed path (reverse labels and converse all arcs). The resulting linear involution \(\tau\) on the face swaps bits 0 and 3 and fixes 1 and 2, so the displayed shear commutes with it. Among the six redundant face indices \(3,7,9,10,11,14\), only 9 and 11 are reflection-fixed. But 9 spans the image of \(\tau-I\), while \(1111\) is not in that image. Hence **11 is the only redundant hole reachable by an invertible linear readout commuting with reflection and fixing the origin**. One shear suffices. No centered cube isometry will do, since such an isometry only permutes coordinates and fixes all ones. The Hamming Lipschitz factor two of this shear and its inverse is optimal among successful linear readouts; otherwise each single-bit difference has weight one, forcing a coordinate permutation. In a signed Euclidean cube the corresponding factor is \(\sqrt2\).

This is distinct from the [15-to-12 hidden-union compression](SMALLER-HIDDEN-UNIONS-AND-THE-ORDER-EIGHT-MOORE-MIRROR.md). In that actual family, erase the label 16 of the third pair (compress the remaining 32 label to 16). In both families the only merges are \(\{39,55\}\) and \(\{47,63\}\), giving 13 sets. Removing their common empty set gives 12. That is two binary mergers plus a removed endpoint; the tournament quotient keeps all 15 inputs and identifies one triple and one pair. Same endpoints in the counting ledger, different operations.

For a \(4\times4\) binary matrix the upper/lower triangular pieces each have exactly these six free chord slots, and the diagonal has four independent tags. The code can be used as a punctured diagonal alphabet or, with the shear above, as a complete *single-tiling* class readout. Neither act by itself identifies the upper and lower triangles or makes all orientations on the diagonal into a directed Hamiltonian path.

## 2. The ball really produces the same 15/16, and at only two path orders

For a unit Euclidean ball use \(V_n=\pi^{n/2}/\Gamma(n/2+1)\). The ratio in question is
\[
\frac{V_4}{V_5}=\frac{\pi^2/2}{8\pi^2/15}=\frac{15}{16}.
\]
This has an actual cut probability model. Give the five vertices independent fair signs. The four consecutive XOR differences on a fixed Hamiltonian path are a uniform four-bit word, invariant under simultaneously reversing all signs. Constant colorings form one quotient word (no change on any path edge). Interpret a bit as “no change” rather than “change” and that omitted word reads \(1111\). Thus the volume ratio equals the probability that the path sees a nonconstant coloring. No extra probability model on isomorphism classes or on uniform torus cells is needed.

More generally
\[
\frac{V_{2k}}{V_{2k+1}}=\frac{(2k+1)\binom{2k}{k}}{2^{2k+1}}.
\]
The equality with the probability \(1-2^{-2k}\) of a nonconstant coloring on a path of \(2k+1\) vertices occurs at **exactly orders three and five**. For \(k=1,2\) both sides are \(3/4,15/16\); at \(k=3\) the volume ratio is \(35/32>1\), and it strictly increases with factor \((2k+3)/(2k+2)\). This explains where the volume comparison stops. The separate standard maximum at dimension five follows by the dimension-two recursion: odd volumes peak at five, even at six, and \(V_5/V_6=16/(5\pi)>1\). Neither volume counts twelve isomorphism classes.

There is one further reason not to infer full geometry from the count. Rotate the five **auxiliary color slots**, not an assumed tournament symmetry, to act on the four-bit cut quotient. Its 15 nonconstant states form three free five-orbits. There cannot be a surjective equivariant map from those states to *any* twelve-state set with an action of the same \(C_5\). Each source orbit can cover one target orbit of size 1 or 5, but 12 cannot be obtained from at most three summands of those sizes. The shear above preserves reflection; this stronger rotation symmetry cannot descend. This is an exact distinction between the torsion action and the class quotient.

## 3. The cuboid, spheroid and simplex keep three different parts of the same data

**Cuboid:** independent coordinates of the signed \(4\times4\) board, grouped as strict upper, strict lower, diagonal, with sizes \(6,6,4\). For \(X=U+L+D\) in the ambient real matrix space, there is a genuine nested right-triangle identity
\[
\|X\|_{\rm F}^2=\underbrace{\|U\|_{\rm F}^2+\|L\|_{\rm F}^2}_{\text{paired tiling energy}}+\|D\|_{\rm F}^2 .
\]
**Spheroid:** the radius is fixed, or the axes are rescaled for a spheroid. In a separate symmetric/antisymmetric measurement of a *binary* off-diagonal board, a disagreement between opposite entries contributes exactly \(1/2\) to skew energy, while equal entries contribute zero; the diagonal remains an independent packet. This is a real Pythagorean sum of orthogonal energies, not a norm of the unlabeled class. **Simplex:** retain only the three energy shares, which sum to one; a uniform spherical direction in sixteen dimensions gives \(\mathrm{Dirichlet}(3,3,2)\) for those shares, by independent Gaussian squares in the dimensions \(6,6,4\). The tag share has beta law \(\mathrm{Beta}(2,6)\) and mean \(1/4\). A signed binary corner itself always has shares \(3/8,3/8,1/4\) in this decomposition: deleting one tag word is invisible to the energy simplex. That is why the simplex and the cube are useful but mutually lossy observations.

There is also an exact continuous deformation rather than a numerical analogy: \(\sum|x_i|^p\le1\) turns into the positive coordinate simplex under \(u_i=|x_i|^p\), with Jacobian weight proportional to \(\prod_i u_i^{1/p-1}\). At \(p=1\) each orthant is an ordinary simplex, at \(p=2\) the whole region is a ball, and \(p\to\infty\) gives the cube. The beta integral gives [the \(p\)-ball volume](https://www.karlin.mff.cuni.cz/~slavik/papers/p-balls.pdf)
\[
2^m\Gamma(1+1/p)^m/\Gamma(1+m/p).
\]
The square law is the case giving an orthogonal norm; addition, multiplication, and exponentiation are respectively aggregation, independent-volume combination, and the coordinate change here, not three lengths asserted to satisfy a right-triangle equation.

## 4. The MRB root is an exact simplex/ball volume readout

Group \(\mathbb R^{2n}\) into \(n\) orthogonal two-planes. Polar coordinates on each give angular factor \(\pi\) in the squared radial coordinate; the \(n\) squared radii range over the standard positive simplex of volume \(1/n!\). Thus \(V_{2n}=\pi^n/n!\) also follows directly from the geometric three-way dictionary. The [Burns MRB term](https://marvinrayburns.com/) is exactly the \(n\)th root of the ratio of successive *normalized* even-ball volumes:
\[
n^{1/n}=\left(\frac{V_{2n-2}/\pi^{n-1}}{V_{2n}/\pi^n}\right)^{1/n}
=\exp\left(\frac{\log\Gamma(n+1)-\log\Gamma(n)}{n}\right).
\]
Consequently the MRB constant \(\sum_{n\ge1}(-1)^n(n^{1/n}-1)\) is the alternating excess of those normalized root shrinkages. The logarithmic finite difference turns multiplication of packing factors into addition; exponentiation reads the geometric mean per plane. This recasts the [earlier unique flat edge \(2\to4\)](../exponential_graph_mrb_five_vertex_hodge_20261205/README.md) as equality of two such root shrinkages, and the usual maximum at integer \(n=3\) comes from differentiating \((\log x)/x\), whose continuous maximum is at \(e\). The maximum ball-volume dimension 5, the MRB root maximum 3, and the class count 12 remain different invariants, now joined by specified operations rather than by equal-looking numbers.
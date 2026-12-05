# Unit-distance graphs as low-rank tournament symmetry defects

This builds on the [norm-one reciprocity cube](https://github.com/eliottcassidy2000/math/commit/7fb38ee96244cd6669732bb969f5813c467fdf33) and [physical-line compression obstruction](https://github.com/eliottcassidy2000/math/commit/230329b49ae8debfa14540857d4417212ed9cd0e). Keeping one point per original vertex and orienting only contacts does not make a tournament; putting arbitrary directions on all noncontacts obscures the distinction. Instead duplicate each vertex and make **failure of an attempted converse symmetry** the contact detector.

## 1. A single tournament on \(2n+1\) vertices, one marked root

Let \(p_i\) be distinct points of \(\mathbb R^d\), and choose a real linear projection \(r_i\) that is distinct at all points. Number them in increasing order. Write \(D_{ij}=\|p_i-p_j\|^2\), \(M_{ij}=D_{ij}-1\), and \(P_{ij}=r_j-r_i\). Duplicate each point as \(a_i,b_i\); add a root \(z\). For \(\varepsilon>0\) sufficiently small, use the signs of the following skew matrix to orient the tournament:
\[
K_\varepsilon=\begin{pmatrix}
\varepsilon P & M+\varepsilon P & -\mathbf1\\
-M+\varepsilon P&-\varepsilon P&\mathbf1\\
\mathbf1^T&-\mathbf1^T&0
\end{pmatrix}.
\]
Positive entry \(K_{uv}\) means \(u\to v\). Choose \(\varepsilon\) so \(\varepsilon |P_{ij}|<|M_{ij}|\) whenever \(M_{ij}\ne0\) and \(P_{ij}\ne0\). All entries off the full diagonal are nonzero: for a geometric unit contact the cross score is \(\varepsilon P_{ij}\ne0\), and for a twin pair \(i=j\) the cross score is \(-1\). This is equivalently the sign of the first nonzero coefficient of \(M_{ij}+\varepsilon P_{ij}\) with a positive infinitesimal. A single arbitrary finite epsilon is not assumed to distinguish near contacts in every point set.

The root identifies its outgoing bank \(a_i\) and incoming bank \(b_i\). Both banks are transitive; pair their canonical linear orders in reverse. Define \(\sigma\) that swaps each paired vertex and fixes \(z\). An exact converse symmetry would require the arcs \(a_i b_j\) and \(a_j b_i\) to have the **same** forward sign in these coordinates. For noncontacts they do, and for contacts they have opposite signs. All within-bank, root, and within-pair arcs already satisfy the converse constraint. Therefore
\[
d_1(P)=\#\{\text{broken cross-pair orbits of }\sigma\}
=\tfrac12\,d_{\mathrm{flip}}\big(T,\sigma(T^{\mathrm{op}})\big).
\]
Also \(d_1(P)\) is exactly the minimum number of flips to make **this marked \(\sigma\)** an antimorphism: each broken two-edge orbit needs one repair, independently. It need not be the distance to any unspecified self-converse tournament. For a subset \(I\), the same encoding on the paired subboard \(z\cup\{a_i,b_i:i\in I\}\) has zero defects iff the points of \(I\) are independent in the unit-distance graph. Thus the chromatic number is exactly the minimum number of parts of the pair set whose paired restrictions admit the marked antimorphism.

## 2. Geometric rank and what survives forgetting the mark

The columns of \(M\) lie in the span of \(1\), the \(d\) coordinate functions, and the squared-norm function. Because \(r\) is a linear projection, the columns of \(P\) are in that same span. So the column span of \(K_\varepsilon\) has dimension at most \(2(d+2)+1\), allowing the root coordinate. Skew rank is even, hence at most \(2d+4\), **eight in the plane**. This is a real skew matrix representing the signs, not a rank bound on the ordinary \(\pm1\) adjacency matrix.

The root can be made intrinsic. For \(n\ge2\), add \(n\) transitive marker vertices; all original nonroot vertices beat all markers, and every marker beats \(z\). In the \(3n+1\) vertex tournament, call a vertex high if its outdegree exceeds \(n\). The root is the unique non-high vertex with an outneighbor that is high:
- The markers and root have degree at most \(n\); no marker beats a high vertex.
- Original low nonroot vertices had original outdegree zero, so they do not beat high vertices.
- At least the first \(a_i\) had positive internal outdegree, hence is high and is reached by \(z\).

Recover the \(a\)-bank as all outneighbors of \(z\), and the \(b\)-bank as its high inneighbors (every \(b_i\) beats \(z\), so it is high). This makes the defection count an isomorphism-invariant readout of the **unmarked** enlarged tournament. Its skew sign rank rises by at most two: in the enlarged space add a single wedge \(uv^T-vu^T\), where \(v\) is the marker indicator and \(u\) is \(+1\) on old nonroot vertices, \(-1\) on the root, and strictly descending on the markers. Thus the unmarked planar construction has rank at most ten. The added marker edges are not included in the decoded defect count.

Exact small control: for \(P=((0,0),(1,0),(1,1),(0,1),(2,0))\), take \(r=x+3y\), \(\varepsilon=1/20\). In the displayed point order, the defect pairs are \(01,03,12,14,23\). The core and flagged matrices have ranks 8 and 10 respectively: multiply the core by 20 and reduce modulo 101 for a lower-bound rank certificate, then use the proven upper bounds. If using that point order rather than sorting first, the canonical bank order produces the same pairs up to relabeling.

## 3. A simpler triangle readout and the real obstacle

There is also an elementary count-only encoding: in a rooted two-bank tournament put \(a_i\to b_j\) exactly at unit contacts, put \(b_j\to a_i\) otherwise, and keep the same \(z\to A\to B\to z\) convention for counted triangles. Then the number of directed triangles through \(z\) is \(2d_1(P)\). It allows arbitrary simple graphs when the geometric input is omitted. The sign-matrix encoding above is stronger because its signs come from a fixed-dimensional geometry and contacts are defects of a specified symmetry, not directly a chosen arc bit.

The geometry cannot be replaced by free combinatorial moves. A simple exact obstruction is the wheel of six unit neighbors of a center in a regular hexagon. One cannot make all six spokes shorter than one and all six rim edges longer than one: among six rays some consecutive angular gap is at most \(60^\circ\), and two points strictly inside that unit disk on such rays have distance less than one. Indeed their squared distance is at most \(r^2+s^2-rs\), bounded by 1 on \(0\le r,s\le1\), strictly for both radii less than 1. Infinitesimally the wheel has a stress, with +1 on rim and -1 on spokes, since \(2p_i-p_{i-1}-p_{i+1}=p_i\) at each outer vertex and the spoke displacements sum to zero at the center. It blocks precisely the indicated simultaneous first-order signs. This is a counterexample to treating all local distance-threshold switches as independent tournament arc flips.

For an exact recognition test after decoding any proposed defect set, one can demand a hollow symmetric squared distance matrix \(D\) with off-diagonals positive, equal to 1 exactly at defects, and with \(-J_c D J_c/2\) positive semidefinite of rank at most \(d\), \(J_c=I-\mathbf1\mathbf1^T/n\). This is the Euclidean-distance/Gram criterion: the forward direction comes from centering the coordinates, and in reverse Gram-factor the matrix; the resulting distances agree with \(D\) because both are hollow and have the same double centering. Skew sign rank at most eight by itself does not impose these metric constraints.

This is an encoding of both finite optimization and coloring. A bound for converse defects in the **geometrically constrained family** is exactly a bound on unit contacts, with \(2n+1\) marked or \(3n+1\) unmarked tournament sites. The [2026 disproof of the Erdős unit-distance conjecture](https://cdn.openai.com/pdf/74c24085-19b0-4534-9c90-465b8e29ad73/unit-distance-proof.pdf) therefore gives superlinear defects in this family. It does not answer the remaining sharp contact exponent or Hadwiger–Nelson coloring, and the unconditioned tournament cube is not a substitute.

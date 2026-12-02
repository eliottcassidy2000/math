# From matching parity to deletion tomography in a degree-57 Moore graph

This applies the determinant cancellation of the [tiling metagraph](../metagraph_slot_parity_matching_factor_20261202/README.md) to **actual vertex deletion**, and reduces the [two-tournament Seidel test](../moore_even_odd_pentagon_20261202/TWO-GRAPH.md) by one label. Both are exact consequences or equivalent tests, not existence results.

## The entire remainder remembers the small deleted piece

For a graph X let \(M_X(z)\) count ordinary matchings modulo two by number of edges, including the empty one. Over \(\mathbb F_2\) inverse determinant permutations cancel except for involutions, so \(\chi_X(t)=t^{|X|}M_X(t^{-2})\). Let G be a degree-57 Moore graph with adjacency A. For **every** subset S, put \(e=|S|\bmod2\). Then
\[
 \boxed{M_{G-S}(z)=(1+z)^{865-e}\,M_{G[S]}\!\left(\frac{z}{1+z}\right).}
\]
The right side is initially a rational expression but the equality guarantees it is a polynomial. The change of variable is an involution in characteristic two. At known size parity one profile therefore determines the other.

Proof: over \(\mathbb F_2\), \(A^2+A=J\) and \(AJ=J\). Put \(u=t+1\). Direct multiplication gives
\[
 (tI-A)^{-1}=(uI+A+J/u)/(tu).
\]
The ordinary Moore spectrum gives \(\chi_G(t)=t^{1520}u^{1730}\) after reduction (the integer eigenvalues are 57, 7 and −8 with multiplicities 1, 1729 and 1520; see [the spectral setup](https://arxiv.org/html/2606.29183v2#S2.SS1)). The complementary principal minor identity then gives
\[
 \chi_{G-S}(t)=\chi_G(t)\frac{\det(uI+A_S+J_S/u)}{(tu)^{|S|}}.
\]
The determinant of the all-ones rank-one update is \(\chi_S(u)+\chi'_S(u)/u\), since off-diagonal adjugate entries cancel in pairs and the sum on the diagonal is the derivative. The powers of u in \(\chi_S\) all have the parity of \(|S|\), so \(\chi'_S(u)=e\chi_S(u)/u\). The updated determinant is \(\chi_S(u)t^{2e}/u^{2e}\). Dividing by \(t^{|G|-|S|}\) and setting \(z=t^{-2}\) proves the identity.

More generally, for any simple graph with \(A^2+A=J\) and all degrees odd over \(\mathbb F_2\), the same argument holds with 865 replaced by half the multiplicity of the factor \(t+1\) in its characteristic polynomial over \(\mathbb F_2\). Indeed the graph has even order, \((A^2+A)^2=J^2=0\), and only the roots 0 and 1 occur, both to even multiplicities by the determinant cancellation. The small Moore controls are Petersen with exponent 3 and Hoffman–Singleton with exponent 11.

### Concrete parity readings

The full degree-57 profile is \((1+z)^{865}\). Its 32 odd coefficients occur precisely at the binary submasks of \(865=512+256+64+32+1\). Deleting one vertex or an adjacent pair gives \((1+z)^{864}\); deleting a nonadjacent pair gives \((1+z)^{865}\). Deleting an induced pentagon gives \((1+z)^{862}(1+z+z^2)\); deleting a Petersen piece gives \((1+z)^{862}\). In particular, deleting odd or even pieces in the **orientation-sign** sense is not the same as changing the single exponent e.

The [ten-vertex pentagon dictionary](../moore_even_odd_pentagon_20261202/TILES.md) has eight unsided types. Each has a different matching-parity profile:

| Cross contacts; positions on the two cycles | Orientation sign type | Degrees with odd matching counts |
|---|---|---|
| 0 | odd | 0,2,4 |
| 1 | odd | 0,1,2,3,4,5 |
| 2; neither matched pair adjacent | even | 0 |
| 2; exactly one adjacent pair | even | 0,3,4 |
| 3; induced edge counts (1,1) | odd | 0,1,5 |
| 3; induced edge counts (1,2) | even | 0,1,3,5 |
| 4 | odd | 0,2 |
| 5 | even | 0,1,2,3 |

Thus the parity profile on the 3,240-vertex remainder distinguishes all eight deleted types, including the two opposite-sign 13-edge types. This is a dictionary, not a general equivalence of the two notions of parity. Also, any deletion of an even number at most 1518 of vertices leaves an **even** perfect-matching count: the remaining vertex count needs a matching of size greater than 865, but the right side above has degree at most 865 in this range.

## Recover one missing label from two-graph codegrees

A two-graph is the triple sign-product pattern of a symmetric matrix T with zero diagonal and off-diagonal signs \(\pm1\); changing any vertex's sign by switching preserves all triple products. Count a triple when its product is negative. A Moore(57) graph exists iff there is a two-graph on **3249** labels with pair codegrees in \(\{111,112,3135,3136\}\). Every such two-graph extends uniquely on a specified new label to a two-graph from a Moore Seidel matrix, or its complement according to normalization. In particular, no witness for this reduced test is known.

For each pair the triple products sum to \(3247-2c=T_{ij}(T^2)_{ij}\). The hypothesis is exactly \(|(T^2)_{ij}|\in\{3023,3025\}\). The Gram matrix \(T^2\) has diagonal 3248. A negative sign product on a triangle of its off-diagonal signs could be switched to all negative on that triangle, and the sum of the resulting principal entries would be at most \(3(3248-2\cdot3023)<0\), contrary to positive semidefiniteness. A complete sign pattern with positive products on all triangles switches to all positive (pick an anchor and fix the signs relative to it). Perform this switch also on T. Parity of the number of row negatives gives a sign vector s, since the number of disagreements of rows i,j outside the pair has parity equal to the XOR of those row parities. Reduction modulo four of the positive Gram entry now gives
\[
 T^2=225I+3024J-ss^{\mathsf T}.
\]
Let q and p be the sizes of the smaller and larger sign classes. Test positive semidefiniteness on s centered perpendicular to the all-ones vector. Its squared length is \(4pq/3249\), so \(4pq\le225\cdot3249\) and \(q\le57\). If q=0, T commutes with J and has a common integer row sum whose square must be \(225+3023\cdot3249=9821952\), not a square.

For q>0, T preserves the two-dimensional span of the sign-class indicators, the image of \(T^2-225I\). Write its quotient on the classes of sizes p,q as \(\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)\). Negate T if necessary so \(D=a+d>0\). Squaring yields \(bD=3025q,\ cD=3025p,\ (a-d)D=3023(p-q)\), and symmetry gives \(pb=qc\). The bound \(D\le3247\) and row parity \(b\equiv q\pmod 2\) give only \(b=q\) or \(q-2\). The first would require \(3025\mid p-q\), impossible here. For the second, \(q\ge30\) and \(q-2\mid6050\), leaving q=52 or 57. The first makes c nonintegral. At q=57 the quotient is forced to be \(\left(\begin{smallmatrix}3079&55\\3080&56\end{smallmatrix}\right)\).

Take s positive on the large class. Now \(Ts=3024\mathbf1\). Appending s as the missing symmetric border gives a 3250-label Seidel matrix with square \(225I+3024J\) and common row sum 3135. Its ordinary adjacency \(A=(J-I-S)/2\) is 57-regular and satisfies \(A^2+A=56I+J\). Conversely, deleting one label of a Moore Seidel matrix gives the four allowed levels. The pairs at the two levels 111 and 3136 form precisely the complete cut between 57 and 3192 labels; the small shore is the missing neighborhood. The completion is unique as a switching pattern: for each old pair the new Gram entry must have magnitude 3024, forcing the product of its two border signs, with only a common border negation left. This negation is a switch on the new label. A pair of tournaments can propose T by multiplying their skew signs entrywise, but the exact codegree condition is still a substantive requirement.

Replay: node replay.js verifies the transfer on all Petersen deletions and on multiple Hoffman–Singleton deletions by independent determinants, enumerates the two-pentagon parity signatures, and checks the integer quotient census. Large degree-57 formulas are symbolic implications, not empirical graph data.

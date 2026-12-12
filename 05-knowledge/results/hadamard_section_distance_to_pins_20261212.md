# Distance to marked pins gives a dimension-free section

A second compiler for [cooperative gluing](./hadamard_polynomial_section_compiler_ordered_ports_20261212.md): replace the per-point sorting simplex by distance to actual pin regions. With hidden implication height L, the hidden section is 2L-Lipschitz in sup norm throughout the visible complex, independent of visible dimension and even across different cubes.

For a hidden bit z, define D_z to be the union of all closed base cubes Q on which at least one corner makes an explicit positive request for z, or a positive request for some hidden predecessor that implies z. Hidden pins are included as requests in every cube. Let N_z be the union of the cubes containing a corner with an explicit negative request for z (including a global negative pin). We do not need to propagate the negative requests for the construction, since implication preservation is enforced globally.

If the star condition holds, D_z and N_z are disjoint. Indeed two intersecting grid cubes share a corner v. Each request in their definitions can be read at v or at one legal neighbour of v, since each request depends on only one visible bit. Thus an intersection would require contradictory pins at v. Similarly, D_z and D_w are disjoint whenever z and w conflict. Union of closed grid faces is important: disjoint such sets in a unit cubical grid have sup-norm distance at least one. Finally z→y implies D_z⊂D_y.

Set
```
u_z(x) = max(0, 1 − dist_in_sup_norm(x,D_z)),
u_z = 0 if D_z is empty.
```
Implications give u_z≤u_y. If z and w conflict, both cannot exceed 1/2: otherwise the distances of x to two unit-separated sets add to less than one. If x is in a cube requiring z positive then u_z=1, and a cube requiring z negative gives u_z=0. Apply the rank-ordered ramps of the first compiler (all begin at or above 1/2, and a consequent's interval ends no later than an antecedent's begins). Exactly the same face-by-face test shows that the rounded coordinates lie in a genuine legal cube over x. Every distance function is 1-Lipschitz; each ramp is 2L-Lipschitz; the bound follows. No barycentric triangulation is used.

## Evaluate only the needed distance

To compute u_z followed by its ramp it suffices to know whether the distance is below 1/2 and its value if it is. Its value then belongs to {0} ∪ {min(x_i,1−x_i)}: distance to an axis-aligned Boolean face is the largest distance from x_i to one of the specified endpoint values, and a distance below 1/2 can only use the nearer endpoint. For each candidate r<1/2, a face at distance ≤r must free every coordinate whose two endpoints are farther than r. Each remaining coordinate can be assigned its unique near endpoint or left free.

Test each one-bit request of z or its predecessors separately. The smallest candidate face frees the mandatory coordinates and, if needed, the one additional coordinate whose requested value differs from the near endpoint. It pins all other coordinates to near endpoints. This is a face of any solution cube for that request, and retains a vertex making it. Therefore the candidate succeeds exactly when every corner is legal in the projected 2-CNF. That last test is by inspection of its clauses: no clause may have both literals falsified by an assignment of the free bits consistent with the pinned bits. For a global unary request no extra coordinate is needed. This gives a polynomial-time exact evaluation via sorted candidate distances and the previously computed projected 2-CNF.

The construction retains only two kinds of information: where a positive bit is mandatory, and the unit separation supplied by the coincident-star check. Overlapping supported requests need not be assigned independent signs. The result also transports to ordered threshold-chain comparisons, with distances taken in the cubical threshold encoding.

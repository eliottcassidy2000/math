# Higher trace clocks recover all omitted hyperplanes and the origin

This extends the [unmarked quadratic trace reconstruction](./hadamard_bose_chowla_unmarked_affine_plane_automorphisms_20261212.md) to every extension dimension n≥2, alongside the seminar's marked higher-extension stabilizer. Let V=F_(q^n) over F_q, with q=p^e odd. Make a bipartite graph on two copies of V\{0}; join x to y iff Tr(xy)=1. In logarithmic coordinates this is the trace-one contact graph. Its point bank is the nonzero affine points and its other bank all affine hyperplanes avoiding 0. The graph is connected: independent points have a common neighbor, and any two dependent points can connect through an independent one.

## Recover the deleted geometry

On each bank, two distinct vertices share no neighbor exactly when they lie on the same radial line: for independent labels the two trace equations have q^(n−2) simultaneous solutions, none zero, and for distinct proportional labels they are inconsistent. Thus the unmarked graph supplies the q−1 sized radial classes on both banks.

Take one point class [x] and one hyperplane-normal class [y]. Their cross block is zero exactly when Tr(xy)=0; otherwise it is a permutation matching, because for every nonzero scalar on x there is one on y making the trace 1. Therefore the graph recovers the orthogonality of the radial classes. Add one origin and one missing hyperplane for each dual radial class, incident to the origin and exactly its zero-block point classes. This reconstructs the whole affine point–hyperplane geometry, using only the bipartition.

An automorphism preserving banks extends uniquely, fixing 0. Each affine line is the intersection of all affine hyperplanes containing its two endpoints, so this also restores the line geometry. To see semilinearity directly, normalize the images of a basis by a linear map, then exploit preservation of parallel affine subspaces to see a product of coordinate permutations; the two-coordinate diagonal and its translates force all those permutations to be the same additive map, and slopes force multiplicativity. Conversely every member of ΓL(n,q) preserves the punctured incidence graph. The trace pairing is symmetric, supplying a bank-swapping polarity. Hence the full graph automorphism group has order
```
2e · product_(i=0 to n−1) (q^n−q^i).
```
The marked affine exponent group is much smaller, even though the ordinary unmarked graph is sufficient to restore a field vector-space geometry.

## A spectral shadow, and a direction-budget shadow

With J the all-ones matrix and B the block-diagonal all-ones matrices on radial classes, the incidence matrix satisfies
```
AA^T = q^(n−1) I + q^(n−2)(J−B).
```
This gives singular values q^(n−1) once, q^((n−1)/2) on the within-class sum-zero space, and q^((n−2)/2) on the between-class sum-zero space. From one point the two-step walk has mass q^(−(n−1)) there, zero on the rest of its radial class, and q^(-n) elsewhere. Its total variation from uniform is exactly q^(−(n−1))−1/(q^n−1). The complete graph reconstruction uses the actual zero blocks, not just this singular-value list.

For a tournament on the point labels, independently of its Hamiltonian count, the smallest average arc discrepancy under uniform semilinear relabeling without switches is
```
(q^n−1)(q^n−q+I_q)/4,
I_q = #{a∈F_q^*\{1}: a^(p^j)=a^(-1) for some j}.
```
The proof by endpoint-exchanging pair orbits is dimension-free: independent ordered pairs can always be exchanged, while a dependent pair is exchangeable precisely for the displayed ratios. So restoration of the whole affine geometry increases the fraction of directional comparisons which cannot be made equivariant; it does not recover a tournament orientation.

# The Grassmann circuit separates fixed counts but not the two-plane norm rank

Use the [m-return image circuit](https://github.com/eliottcassidy2000/math/blob/74363d69620ec79a5ca973ecf1416e19e6759154/research/ramanujan_grassmann_duality_arbitrary_arity_transvection_circuit_20261214.md) in dimension 2m. Let the full additive group G=F_q^m act by 1+Σa_i u_iφ_i, with all scalar weights in each return line. Work with permutation modules in characteristic p dividing q. The full-group norm Σ_(g∈G)g has rank equal to the number of free G-orbits, as in the [common-image modular rank read](https://github.com/eliottcassidy2000/math/blob/f92e8324881fae6f5b6e227d76c78d3f08d13f3e/research/grassmann_dual_common_image_modular_norm_rank_20261214.md): on an orbit the norm of a basis vector is the orbit sum multiplied by the stabilizer size. For q=p the full norm is the product of the m separate geometric sums of the marked generators.

**Result.** On Gr(2,V) and Gr(2m−2,V), the full norm ranks agree for every q, while the common fixed counts differ for m≥3. On points versus hyperplanes the ranks are 0 and (q−1)^(m−1)−(−1)^(m−1). Thus when q=2 and m is odd even the point/hyperplane full norm ranks both vanish, despite the fixed gap q^m.

## Free plane count

Write U=span(u_i) (dimension m−1) and K=∩ker φ_i (dimension m), with U⊂K. Let F=F_q^m be the image of the coordinate map φ; in the dual bank the projection image is the hyperplane E⊂F of coordinate sum zero after normalizing the circuit's coefficients. Write A_j(H) for the j-planes of a space H⊂F not contained in any coordinate hyperplane.

An element stabilizes W iff Σa_i · [u_i mod W] ⊗ [φ_i restricted to W] is zero, because its square-zero correction must map W into W. So the stabilizer is trivial iff these m tensors are independent.

- **Original bank, k=2.** If φ(W) has dimension ≤1 the tensors span at most m−1 dimensions. If φ(W) has dimension 2, W misses K and hence U. The images modulo W retain just their one circuit relation with all coefficients nonzero. When all φ_i|W are nonzero, the tensors are independent: any nonzero relation would require all its coefficients nonzero and would make all φ_i|W proportional, contradicting projection rank two. If any restricted covector is zero, freeness is impossible. The A₂(F) allowed projections each lift in q^(2m) ways, giving q^m A₂(F) free orbits.
- **Dual bank, k=2.** The image vectors are independent and the common kernel K' has dimension m+1; its image span U' has dimension m. For projection rank two the plane misses K', so freeness is exactly membership of its projection in A₂(E), giving q^(2m+2) free planes. For projection rank one, the kernel intersection is a line L. If L lies in U', the projected vectors are dependent and one-dimensional restricted covectors cannot produce m independent tensors. Otherwise they remain independent, and every full-support projection line in E admits q^m choices for L in K' outside U' and q^m graph lifts modulo L. So there are q^(2m)A₁(E) further free planes; projection rank zero contributes nothing. The total rank is q^m[q² A₂(E)+A₁(E)].

The ranks match because
```
A₂(F) = q² A₂(E)+A₁(E).
```
Apply coordinate-hyperplane inclusion–exclusion. When j coordinates are killed, F has dimension m−j and E has dimension m−j−1 if any coordinate remains. The Gaussian recursion G(a,2)=q²G(a−1,2)+G(a−1,1) proves the identity term by term. At a=0 every summand is zero.

## Point exception and finite tests

An original point cannot be free: its tensor read has rank at most m−1. For a dual point, freeness requires all m coordinate values to be nonzero, with their sum zero. There are ((q−1)^m+(−1)^m(q−1))/q such m-vectors by finite additive-character orthogonality. Each has q^(m+1) vector lifts; divide by q−1 for projectivization and then q^m for free orbits. This gives the claimed formula.

In F₂, direct rank checks for m=3,4,5 give equal two-plane ranks 32, 208, 1280 respectively, even as the common fixed counts differ (19/35, 67/155, 235/651). So the marked fixed read and the marked matrix-product norm rank are genuinely distinct even at full arity. No absolute shtuka construction is asserted.

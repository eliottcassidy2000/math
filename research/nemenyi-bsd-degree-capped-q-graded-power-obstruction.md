# A complementary graded lower bound when the BSD half-power rectangle is short

The [cropped half-power argument](https://github.com/eliottcassidy2000/math/blob/2d1bc0e83af679026c7d144c730e7b21d3271889/research/hardy-bsd-fused-half-power-interpolation-rectangle-bound.md) pairs jets to lower-bound the coefficient index under the fused target. In a shallow-degree regime a different obstruction can be stronger: the first nonzero reduction of an individual form cannot have enough Frobenius roots. This test needs no polarization and works even at primes dividing K!.

Work over R=Z_q with q prime, and write H_h for the rank h+1 module of homogeneous binary forms of degree h. Let Φ be the degree-D Frobenius marker (D=q+1) whose reduction has distinct linear factors on the projective line. Fix Z≥X≥1. Suppose every F in a finite-index R-sublattice L⊆H_h has F^K in the homogeneous component of
`I=(q^X)+(q,Φ)^Z`.
Then
```
length_R(H_h/L) >=
  sum_(0<=a<ceil(X/K)) min(h+1, D max(0, ceil((Z-Ka)/K))).
```
This applies to arbitrary coefficient lattices, including ones with correlated nonmonomial rows.

## Proof by named layers

Let L_a={G in H_h : q^a G in L}, and let V_a be its image in H_h/qH_h. These are the successive initial q-slices, and the index length is the sum over a≥0 of (h+1)−dim V_a: filter H_h/L by the images of q^a H_h and count each graded quotient.

For a with Ka<X, substitute F=q^aG for G in L_a. The colon condition on G^K, reduced modulo q, forces
`bar G^K ∈ (bar Φ^(Z−Ka))`.
Indeed multiplication by Φ in each homogeneous degree has saturated image, because its reduction is injective in the polynomial ring over the residue field. Splitting these inclusions over R gives basis pages even when no affine chart over F_q makes Φ monic of full degree; on page j the q-exponent required by I is max(0,min(X,Z−j)). Dividing a form in I by q^(Ka) and then reducing only leaves pages j≥Z−Ka. Distinctness of the linear factors now forces bar G to be divisible by bar Φ^ceil((Z−Ka)/K), including when the characteristic divides K. The space of such forms over the residue field has codimension min(h+1,D ceil((Z−Ka)/K)). Sum this codimension over the named layers. This is why the obstruction does not depend on a factorial polarization loss.

## A sharp low-degree regime

Let m=ceil(X/K). If
`D ceil((Z−K(m−1))/K)>h`,
then every term in the sum equals h+1. The inequality is sharp: L=q^m H_h works because every K-th power is already divisible by q^X. In fact this is the unique largest allowed lattice: a form with q-valuation a<m would have a nonzero reduction of degree h forced to be divisible by a polynomial of degree >h.

Example: q=3, h=11, K=4, X=1, Z=16. The cropped rectangle argument, even for the stronger mixed-product condition, gives only ceil(4·5/8)=3; individual-power polarization at 3 loses that bound. The graded test forces **all twelve coefficient slots** to be divisible by 3, and that is sufficient. This is a local algebraic example, not a choice asserted in the manuscript's optimized high-degree regime. When the half-power interpolation is long and the q-budget is large, the rectangle pairing is generally stronger.

This is the same distinction as retaining the named Smith layers in the old [integral precision hierarchy](https://github.com/eliottcassidy2000/abstract-structures/blob/7b9b208829ac68cb5c3487cead38a498710701be/abstract-concepts/k-local-newton-gluing-loss-hierarchy.md): a global count of jet slots can miss that an entire low-degree page must vanish first. The bound prices a sufficient algebraic target; it does not verify saturated endpoints or global height transfer in the BSD proof.

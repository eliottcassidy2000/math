# The saturated dyadic overlap inverse uses one stencil

[Euler's invertibility proof](https://github.com/eliottcassidy2000/math/blob/c59b0711c980ed8d44149993f61e932a614f3d57/research/rule90-four-cone-negative-spectrum-but-dyadic-invertibility.md) separates real positivity from 2-adic information. The nilpotence is not generic: its exact index is half the side of the displacement torus, and beyond that age horizon inversion modulo two takes a single application of the original one-digit stencil.

Let b≥1 be the number of marked displacement coordinates (so b+1 named cones), and let the side N=2^r≥2. Work in the Laurent group ring of (Z/N)^b with variables z_i. Write
```
F=1+U,   U=∏_i(1+z_i)(1+(∏_i z_i)^(-1)),
A_m=∏_(j=0)^(m−1) F(z_1^(2^j),…,z_b^(2^j)).
```
Then modulo two:
1. U has exact nilpotence index N/2.
2. A_m=1+U+…+U^(2^m−1). For m≥r−1, its inverse is exactly **F**, the one-digit stencil.
3. For m≥1 the compositional order of A_m modulo two is exactly N/2. This includes the side-two degenerate case where A_m is the identity.

This concerns a signed input to the named dyadic overlap convolution, not recovery of occupancies from a bare Boolean row.

## Sharp nilpotence and the binary inverse

Set X_i=1+z_i. Modulo two the group ring becomes the truncated polynomial ring F₂[X_1,…,X_b]/(X_i^N). Up to multiplication by the unit (∏z_i)^(-1), U is
```
(∏X_i) · (∏(1+X_i)−1).
```
At the power N/2, Frobenius replaces every X_i by X_i^(N/2). Every term of the second factor is nonconstant and therefore brings some exponent up to N; the product vanishes. At h=N/2−1, the monomial X_1^(2h)∏_(i>1)X_i^h survives with coefficient one: degree h in the parenthesized factor comes from its linear part, and choosing X_1 every time is the unique contribution. The unit does not change whether a power vanishes.

Now F(z^(2^j))=1+U^(2^j) mod two. Their product is the geometric series by binary digit choices. Multiplying by F gives 1+U^(2^m), and it is one for m≥r−1. For m≥1, A_m−1 is U times a unit, hence the same nilpotence index applies; Frobenius gives the order statement.

## The last live integral digit has a rank-one correction on each cube

At j=r−1 set y_i=z_i^(N/2), commuting involutions. The last nonwrapped factor in the *integral* group ring is
```
1+2K,   K=∏_(i=1)^b (1+y_i),   K²=2^b K.
```
Indeed multiplication by ∏y_i fixes K. This factor is invisible modulo two, but not modulo four. On each half-shift orbit of size 2^b it is the integer matrix I+2 times the all-ones matrix, and
```
(1+2K)^(-1)=1−[2/(1+2^(b+1))]K
```
in every 2-adic precision. Its sole nontrivial Smith factor on each orbit is 1+2^(b+1): the relations (e_i+2∑e_l=0) identify all the (e_i) and then impose exactly that one order. All later factors, j≥r, wrap to the scalar 1+2^(b+1). Thus the last live nonconstant digit is an exact cube correction, even though the full stencil can have negative real spectrum. Combine the binary inverse with B↦B(2−A_m B) for an explicit lift doubling the inverse precision at each step.

Three archive bridges: [the four-vertex integral clutch](https://github.com/eliottcassidy2000/math/blob/3649167a5808803a39d7bdef0c399379861f0b3a/05-knowledge/results/four_vertex_glue_fermat_20261029/README.md) keeps a second register beyond the Boolean shadow; [the guarded Fibonacci digit bands](https://github.com/eliottcassidy2000/math/blob/2ff2e0c78e91a06309b7de5be811e97ea46714db/05-knowledge/results/guarded_ternary_ferrers_decimal_metagraph_collatz_20261209.md) suggest working in nilpotent digit coordinates before wrapping; [the finite cyclic Smith pruning](https://github.com/eliottcassidy2000/math/commit/7853082b20ada81d99093a6a7d0aef96d3513ca5) illustrates why the rank-one Smith correction is more explicit than merely calling the whole convolution invertible.

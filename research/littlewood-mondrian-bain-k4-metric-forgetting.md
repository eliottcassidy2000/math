# What the K4 arc dictionary forgets in the two Bain octahedra

[Hardy's exact classification](https://github.com/eliottcassidy2000/math/commit/6a0a25e444b3318e28cb162b972f506d1eab8098) supplies two six-move banks. Both have three opposite pairs, the same marking used in the [K4 probe symplectic form](https://github.com/eliottcassidy2000/math/commit/ed2df2ceb56d2e3afd01d6417422b55dcf80b462), and both generate the full FCC difference lattice. There is an exact affine transfer between them, but the transfer does not preserve the metric or all tetrahedral relabelings.

Center the regular bank as `±e_1,±e_2,±e_3` and the stretched one as `±w_1,±w_2,±w_3`, with
```
w_1=(1/2,1/2,1),  w_2=(1/2,1/2,-1),  w_3=(1/2,-1/2,0).
```
The linear map A(e_i)=w_i has determinant −1 (absolute determinant one). Because the differences of each bank generate FCC, A is an automorphism of that lattice, not just a real affine correspondence. The eigenvalues of AᵀA are 2,1,1/2, so its metric condition number is 2. Every centered affine bijection of these two point banks preserves antipodal pairs, so it differs from A by a signed permutation and has the same singular values. In particular no identification of their six arc slots can lower this distortion.

## Two independent bits on the eight faces

For K4, choose the positive representative of each opposite pair from the three edges incident at vertex 0. A face of the octahedron chooses one sign from each pair. It gives a K4 star if the number of negative choices is even, and a K4 triangle if it is odd. This just separates the four stars and four cycles: from the all-positive star, switching a single slot makes a triangle, switching any two makes another star, and switching all three makes the opposite triangle.

In the regular bank all eight faces are equilateral. In the stretched bank the two edges involving w_3 have squared length 2 regardless of signs, because w_3 is orthogonal to w_1 and w_2. The remaining squared length is 4 for equal signs on the first two axes, and 2 for unequal signs. So the metric bit is equality of the first two signs, whereas the K4 star/triangle bit is parity of all three. They are independent: each star/triangle class has two equilateral and two isosceles faces. Retaining the K4 face type does not recover the metric; the missing bit is explicit.

## Symmetry surviving the metric

The regular bank has all 48 signed permutations. The stretched bank must keep the short opposite pair w_3, may exchange w_1,w_2, may flip those two axes simultaneously (their scalar product is nonzero), and may flip w_3 independently. Its Euclidean symmetry group thus has order 8. Tetrahedral vertex relabelings are the 24 signed permutations that preserve the star/triangle parity (they preserve stars, and any such permutation permutes the four stars faithfully). Intersecting with the metric group keeps just 4 of those relabelings: w_3's independent flip would interchange stars and triangles. This is a quantified loss of symmetry during a lattice-preserving transfer, not a difference in legal translations or in tournament orientation.

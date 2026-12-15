# The Petersen opposite-vertex map leaves a tripled K5 cut lattice

Continue the [opposite-triangle-vertex transfer](https://github.com/eliottcassidy2000/math/blob/24fb33efd610bc39c68fc12f7d022a7cab329f93/research/petersen-opposite-triangle-vertices-critical-group-transfer.md), with its six-vertex by ten-face matrix B and the edge identification B D_P=D_6 after reorienting. Here is the exact integral metric comparison behind the surviving 2-primary group.

Let L(G)=im(D_G^T) in the standard integer edge lattice, with its usual Euclidean pairing. Then L(K6) embeds primitively in L(Petersen) in the 15 named edge coordinates. Its rank-four orthogonal complement is **the cut lattice of K5 with inner product multiplied by 3**. The two pieces glue at exact index 81 with quotient (Z/3)^4. Thus the shared 2-primary torsion comes from an actual orthogonal split at 2, not just a homomorphism of finite groups. At 5, the surviving Petersen part instead comes entirely from the complementary K5 lattice. The prime 3 is the gluing prime and cancels from Petersen.

## Integral basis and metric

Use face order 356,245,126,134,146,234,125,135,236,456 as in the source. Set the potential at the last face to zero. Every Petersen cut has a unique integer nine-coordinate potential. Scalar products of cuts are computed with the reduced Laplacian. The K6 cut lattice is primitive in the full edge lattice: any rational vertex potential with all its connected-graph differences integral can be shifted by a constant to be integral. Thus it is primitive inside Petersen as well.

The orthogonal complement is the integer kernel of the first five rows of 2B−J on the nine non-root potentials, because B L_P=2B−J and the sixth row is the negative sum of the other five. Row reduction with free coordinates (4,7,8,9), numbered from one, gives the following integral basis, with those free coordinates exactly the four standard basis elements:
```
v1 = ( 1,1, 1,1,0, 0,0,0,0)
v2 = ( 1,0, 0,0,1, 1,1,0,0)
v3 = ( 1,1, 1,0,1, 1,0,1,0)
v4 = (-1,0,-1,0,0,-1,0,0,1)
```
The Gram matrix in (v1,v2,−v3,v3+v4) has diagonal 12 and off-diagonal −3, i.e. 3(5I_4−J_4), where 5I_4−J_4 is the reduced K5 Laplacian. The displayed basis change is unimodular. Both the image and the orthogonal complement are lattices in a single marked 15-edge metric; this is not inferred from equality of determinants.

## Exact glue and primary forms

Under projection tested against the five non-root K6 vertex potentials, the image of the Petersen lattice is generated in the total-zero lattice A_5 by the balanced sign columns of 2B−J. Their differences across the fifteen Petersen edges give twice the fifteen K6 edge roots. They therefore generate 2A_5 plus one balanced all-odd vector, an index-16 sublattice of A_5. Modding out by the K6 Laplacian image leaves a subgroup of its critical group (Z/6)^4 of order 6^4/16=81. This is precisely L(Petersen)/(L(K6)⊕L(K5)(3)), and is necessarily (Z/3)^4, not a cyclic order-81 glue.

An independent determinant check is
```
det(K6 cut) = 6^4,   det(complement) = 3^4·5^3,
6^4 · 3^4·5^3 / 81² = 2000 = det(Petersen cut).
```
Consequently the discriminant bilinear pairings (not just their underlying groups) agree with the K6 cut pairing at 2 and the tripled K5 cut pairing at 5. On the shared 2-primary part the form is alternating: take representatives 3u,3v with u,v∈A_5. The K6 monodromy pairing is then (3/2)u·v mod Z, and u·u is even since u has sum zero. Thus it gives two nondegenerate binary hyperbolic planes. At 3 the two nondegenerate order-81 discriminant parts cancel through the full-rank glue. This is separate from both the 45-coordinate CRT tensor and a signed or elliptic Frobenius model.

# Opposite-face read on the Platonic double cover: binary equality, odd obstruction

The [Petersen-to-K6 incidence bridge](https://github.com/eliottcassidy2000/math/blob/24fb33efd610bc39c68fc12f7d022a7cab329f93/research/petersen-opposite-triangle-vertices-critical-group-transfer.md) extends to the full oriented sphere, but not as a homomorphism on the entire critical groups. The face-incidence matrix B maps dodecahedral edges onto the **distance-two** icosahedral graph I'. That graph is itself isomorphic to the icosahedron. Both graphs have critical group abstractly isomorphic to
```
(Z/2) ⊕ (Z/4)^4 ⊕ (Z/3)^4 ⊕ (Z/5)^3.
```
After localization at 2, B itself gives an isomorphism of critical groups. At 3 and 5, it does not descend at all: the images of principal dodecahedral divisors already generate the entire target primary groups. Thus equality of the abstract groups does not supply the marked dictionary at odd primes.

**Explicit graphs.** Use the [20 marked triangles](https://github.com/eliottcassidy2000/math/blob/b74b9b3a64d6ad16537ee5b53c26631e9617088f/research/icosahedron-five-marked-face-integral-repair.md): poles 0,1 and u_i=2+i,l_i=7+i with i mod 5; faces (0,u_i,u_(i+1)), (1,l_i,l_(i+1)), (u_i,u_(i+1),l_i), (u_i,l_(i−1),l_i). Let D be adjacency by two shared vertices between faces. Each edge of D maps to the two opposite vertices; these are exactly the 30 edges of I', without repetition. This gives B L_D Bᵀ=L_I'. For an isomorphism from the ordinary icosahedral adjacency graph (join labels occurring together in a triangle) to I', send the labels 0,...,11 in order to
```
0,1,7,10,8,11,9,4,2,5,3,6.
```
The incidence differences therefore span the saturated sum-zero lattice on the 12 vertices. It follows that B is surjective on sum-zero vertex lattices. This is distinct from the index of B on the full lattice, which is three.

**Integral descent test.** Form reduced Laplacians by dropping row and column 0. Let C be the reduced Laplacian of I', and let U be the 11-by-20 matrix obtained by dropping row 0 from B L_D (keep all its columns). The index group for the obstruction to descent is the image of U in coker C. In particular coker[C|U] is the critical group modulo that obstruction. The determinant of each reduced Laplacian is 5,184,000=2^9·3^4·5^3. The positive Smith valuations at each prime are:
```
p     reduced L_D, reduced L_I'       [C | U]
2        1,2,2,2,2                    1,2,2,2,2
3        1,1,1,1                      empty
5        1,1,1                        empty
```
This is an executable small-matrix certificate. Work mod p^5, look for any unit entry and swap it into the first position by row and column swaps. Pivot by replacing the rest by A_ij−A_i0 A_00^(-1) A_0j and drop that row and column. When no unit remains, divide the remaining entries and the modulus by p. Each pivot records how many divisions have occurred. The count of pivots and the determinant of the unaugmented matrices certify the shown invariant factors. At 2 the augmented and original target indices agree, so the obstruction is zero over Z_2. Surjectivity on the sum-zero lattices then makes the induced map surjective, and with equal orders it is an isomorphism. At 3 and 5 the augmented cokernel is zero, as claimed.

This is an explicit marked-incidence example within the broader theory of [critical groups of graph covers](https://arxiv.org/abs/1301.2977). It does not identify a graph group with elliptic torsion or assert that the Ogg prime support is intrinsic to the wheel.

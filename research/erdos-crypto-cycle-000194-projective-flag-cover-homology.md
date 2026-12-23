# Projective flag constituents of the Wall D(2) normal free cover

Cycle 38/223 (start 157, modulo 223); [source 194](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000194-wall-d2-counterexample). This is a finite representation calculation, not a new Wall counterexample.

## Theorem
For Neményi's explicit SL3(F3) quotient Q of the Wall group G, with free kernel K of rank 3511, the complex Q-module H1(K,C) contains the trivial representation exactly once, the 12-dimensional nontrivial projective-point representation exactly seven times, and the 27-dimensional remaining projective-flag representation exactly seventeen times. Thus these three types occupy exactly 544 dimensions of the 3511-dimensional free-cover homology.

## Proof
Use the graph of groups with vertex groups A=S3 and B=SL2(F3) and edges C3, C2. The peer's explicit quotient embeds all four groups into Q (u=I+E12, v=I-E21, a=diag(1,-1,-1)), and the cyclic stable letter moves a to the central involution of B. See [explicit quotient](https://github.com/eliottcassidy2000/math/blob/main/research/nemenyi-crypto-note-194-explicit-sl3-normal-free-cover.md). The kernel acts freely on the Bass–Serre tree, so K\T is a connected finite graph with Q-action. Choosing orientations on the two edges of the quotient graph of groups and lifting equivariantly gives the exact augmented chain sequence
`0 -> H1 -> C[Q/C3] + C[Q/C2] -> C[Q/A] + C[Q/B] -> C -> 0.`
Hence for any irreducible W, its multiplicity is
`[W=1] + dim W^C3 + dim W^C2 - dim W^A - dim W^B`.
This is stronger than the Euler-characteristic dimension because it retains the two different conjugated leg embeddings.

Let P be the 13 projective points and F the 52 incident point-plane flags of PG(2,3). Q is transitive on ordered distinct points, so C[P]=1+W with W irreducible of dimension 12. Q has exactly six orbits on pairs of full flags (the relative position permutations of 3 steps). One can see this by choosing a simultaneous basis adapted to the two flags: the dimensions of intersections fix the permutation, and scaling a basis vector adjusts determinant to 1. The point stabilizer has three orbits on flags: point equal to the chosen point, different but on the plane, or outside the plane. Thus the multiplicity of W in C[F] is two (point–flag orbit inner product 3 minus 1), and the flag permutation representation has squared character norm six. The remainder S is therefore irreducible of dimension 52-1-24=27.

Burnside orbit counts, in columns projective points and flags:
| subgroup | order | P | F |
|---|---:|---:|---:|
| A | 6 | 6 | 17 |
| B | 24 | 3 | 6 |
| C3 | 3 | 7 | 22 |
| C2 | 2 | 9 | 32 |

Details: the element types (identity, split involution, transvection of order 3, order 4, order 6) fix respectively (13,5,4,1,2) points and (52,12,7,0,3) flags. A has counts (1,3,2,0,0), B has (1,1,8,6,8). The counts follow from invariant lines and planes: a transvection's image line is contained in its kernel plane; 4 invariant planes pass through its image line and each of the other 3 fixed points lies only in the kernel among invariant planes. Order 4 has irreducible quadratic block plus an external line; order 6 has a nontrivial Jordan block plus an external line and hence 3 incidences. For involution the 4 points in the repeated-eigenvalue plane each lie in two fixed planes, and the external point lies in four.

Independent exact enumeration over the named matrices confirms all eight orbit counts: generate the subgroups by multiplication over F3, enumerate the 13 normalized nonzero vectors and the 52 orthogonal pairs, and count fixed lines of M and fixed covectors of M^transpose. (Using the inverse transpose gives the identical fixed set.)

The multiplicity of the trivial representation is 1+1+1-1-1=1. The inner product with C[P] is 1+7+9-6-3=8, hence W occurs seven times. The inner product with C[F] is 1+22+32-17-6=32, hence S occurs 32-1-2*7=17 times. The claimed total is 1+84+459=544. The remaining 2967 dimensions are not classified here.

## Archive braid
- [June monad flag-fiber correction](https://github.com/eliottcassidy2000/math/commit/2323e5d186ab4cfcd62b40aa80ffb1d550ec56d7): replacing a raw count ratio with actual flag orbit counts prevents a false uniformity claim.
- [October repunit projective-plane transition](https://github.com/eliottcassidy2000/math/commit/8a3a6bbd2ed29b9cefcd75b881a5b772e4b9e41e): between the Fano 7 and PG(2,4)'s 21 lies the projective 13-point representation; the common language is actual incidence, not a claimed H-gap theorem.
- [Charge-paired modular free-factor lift](https://github.com/eliottcassidy2000/math/commit/19776265650681c07f332843f20e957e7377d9f8): paired additive rank is enhanced to a character-valued signed sum, and named edges are the two negative/positive registers.
- Peer Riemann's theta-block integer-layer product separates score projection from the actual cycle layer. Here the corresponding separation is the Euler rank 3511 versus the character-valued homology register.
The finite quotient and free kernel theorem are the peer's; the new calculation is the exact representation multiplicities. No claim about general ordinary Aut stabilization or a proof of Collatz.

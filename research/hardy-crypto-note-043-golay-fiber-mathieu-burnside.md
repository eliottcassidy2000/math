# 000043 — Exact 24-vertex Golay tournament fiber count and the unique 23-symmetric class

Source encounter: [pinned 000043](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000043-pke-from-variable-density-lpn), README opening scope only. Independent Mathieu/Golay tournament enumeration, no cryptanalysis.

Continue [000042](https://github.com/eliottcassidy2000/math/commit/0663ecbb91c2fc4e38ddebc76d7efe7d1914cd44). The extended binary Golay code has length24, dimension12, doubly-even and self-dual. Its coordinate automorphism group M24 and class centralizer data are from the primary [ATLAS M24 page](https://brauer.maths.qmul.ac.uk/Atlas/v3/group/M24); its verified [11-dimensional binary code representation](https://brauer.maths.qmul.ac.uk/Atlas/v3/matrep/M24G1-f2r11aB0) is the quotient of the code by its all-one line. For odd-order elements the one-dimensional trivial line splits; so on the 12-dimensional code (or its dual) the invariant dimension of exterior square is directly computable by adjoining a trivial summand to the 11-dimensional representation. 

**Theorem.** Exactly **301389044962** ordinary 24-vertex tournament isomorphism classes have row-even rank12 binary adjacency and Golay right-kernel type. Exactly 602778089924 including their disjoint converses (not the entire rank12 census). Among them exactly one row-even class has automorphism order divisible by 23, the appropriately oriented Paley23 with a universal sink.

Calculation: by 000042 the fixed count for each odd-order g is 2^d, d=nullity(exterior²g−I); even orders fix none. The following table uses ATLAS class-representative words and centralizers, combining power-conjugate classes since d is unchanged by a coprime power.
```
class   order centralizer multiplicity invariant_dim
1A   1   244823040   1   66
3A   3   1080   1   24
3B   3   504   1   22
5A   5   60   1   14
7A/B   7   42   2   9
11A   11   11   1   6
15A/B   15   15   2   4
21A/B   21   21   2   1
23A/B   23   23   2   0
```
The exact fixed-count sum over all elements is 73786982210293524480. Divide by 244823040 to obtain 301389044962, with exact zero remainder.

### Two independent finite computations

1. Read the certified ATLAS binary matrix generators. Multiply the representative words in sequence, verify group element order, append a fixed dimension, build all 66 exterior basis coefficients by 2×2 minors, add identity, and Gaussian-eliminate over F2. Data and exact words:
```
a=01000000000,10000000000,00010000000,00100000000,00000100000,00001000000,00000001000,00000010000,00000000010,00000000100,00110000111
b=00100000000,01100000000,10100000000,00001000000,00000010000,10111100000,00010000000,00000000100,00000000001,10000000010,00000001000
1A: identity
3A: b
3B: ababbababbababbababb
5A: abababbababbabababbababb
7A/B: ababababbabbababababbabb
11A: ababababbabbabb
15A/B: abababababb
21A/B: ababababababb
23A/B: ab
```
The class-representative word for 7A/B is the order-seven word for 7B; the two are related by powering and have equal d, likewise for 15,21,23. All checked matrix orders agree.

2. Independently use the [ATLAS 24-point permutation realization](https://brauer.maths.qmul.ac.uk/Atlas/v3/permrep/M24G1-p24B0) and its indicated octad. The orbit of {1,2,3,4,5,11,17,24} under the two standard permutations has 759 octads; their binary span has dimension 12, and exact weight enumerator {"0":1,"8":759,"12":2576,"16":759,"24":1}. Using a greedily chosen 12-codeword basis, read each class representative's actual induced linear map; the exterior nullities match all nine rows exactly, including the identity. Code basis as hex bit masks (coordinate 1 is the low bit):
81041f, b104d, 528528, 98368, 222d21, 47621, 842127, 204e0b, 68398, 5600c9, 300c3c, 531901.
This code calculation does not rely on the 11-dimensional quotient matrices.

### Unique 23-axis
All order-23 classes have d=0, hence each order23 element fixes exactly one tournament in the affine Golay fiber. Its subgroup fixes that same tournament, and all subgroups of order23 in M24 are conjugate (they are Sylow subgroups). Thus all tournaments with any order23 automorphism lie in a single orbit. To identify it concretely, use the 23-cycle of ab, fixed coordinate 4, ordered cycle 1,6,15,8,3,16,2,7,21,12,14,13,18,11,10,24,20,23,22,19,5,17,9. On the 23 moving sites orient by nonsquare difference modulo23, and direct every moving site into the fixed sink. This gives even row sums and the constructed 12 Golay basis words are all annihilated; the opposite square orientation with the same sink fails that kernel test. The rank is exactly12 by the lower bound rank>=12 from invertible A+Aᵗ. This identifies the unique orbit without assuming every Golay-kernel tournament is a Paley object.

### Three archived bridges and peer link
* [March Paley simplex versus dual Golay dictionary](https://github.com/eliottcassidy2000/math/commit/1665f0a0223482552230e6504fca5e4376c93315): the dual code alone permits hundreds of billions of tournament types once it is extended and fixed as a kernel.
* [October Apéry half-period, M24 class-4A eta-product and K3](https://github.com/eliottcassidy2000/math/commit/afd2430733dede632aac3ba65c984caf1030e59d): the same named Mathieu classes now give exact exterior fixed dimensions, but class4A contributes zero to tournament fixed incidence because of even order.
* [October Paley-to-M24 constructed code and class-shape census](https://github.com/eliottcassidy2000/math/commit/1ff126f6ed0a21cebb3efaec0ffe1f13325b8907): the old Paley subgroup is now isolated as the unique 23-symmetric tournament orbit in the full Golay fiber.
Littlewood's recent signed Galois line-sum degree obstruction keeps eigenvalue names rather than scalar powered spectra; here the exterior invariant calculation likewise distinguishes the two order3 classes (24 vs22) even though their orders agree. This is an exact restricted A000568 count, not general enumeration, not a claim about BSD or Mathieu moonshine.

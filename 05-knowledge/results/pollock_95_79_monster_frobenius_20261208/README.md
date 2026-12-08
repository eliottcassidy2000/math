# 95 and 79: what survives the transformation to 7 and 21

This continues the [Petersen–Fermat–Pollock shell work](../petersen_fermat_pollock_sharp_fills_20261208/README.md) and [Petersen/A5/Ogg role dictionary](../petersen_torsion_ogg_prime_roles_20261208/README.md). There are three independent readers: an exact integer-shell decoder, Monster conjugacy, and Frobenius on modular curves. They agree at some marked counts, not at every structure.

## 1. Exact shell coordinates, with the sevenfold datum retained

The corrected universal bounds are 15 icosahedrals and 22 dodecahedrals, by [Basak–Dong–Saettone–Zaharescu](https://arxiv.org/html/2608.08019v1#S1). The tight witnesses sit just before full second-shell capacities:

    95=12·8−1 = 12·7+11;  allowed sizes 1,12,48=4·12.
    79=20·4−1 = 20·3+19;  allowed sizes 1,20.

The mod-12 residue requires at least 11 units; the optimal use of the quotient 7 is four blocks plus three, costing four pieces, hence 15. The mod-20 residue requires at least 19 units, and the quotient 3 needs three pieces, hence 22. Keep the two quotient labels and their shell indices. The base and flagged readings of the resulting 7-by-3 rectangle are 7 and 21. This is a decoding with a precise loss boundary: those two readings forget which coin sizes were available and cannot reconstruct the minimum lengths without the marked units and macro-piece. Nor do they identify the two proofs that 7 and 21 are forbidden path counts.

The decimal reflection at 50 sends 95 to 5 and 79 to 21. To get 7 instead of 5 requires moving the first center to 51; a single reflection cannot erase the difference between the gaps 16 and 14. This is a compare-and-check observation, not the mechanism below.

## 2. 95 is a Monster order and its centralizer exposes Petersen

The [Monster ATLAS](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/M/) lists 95A and 95B. Powering by **7** exchanges those two conjugacy classes. The [Baby Monster ATLAS](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/B/) has no element of order 95: both factors 5 and 19 divide its order, but an element of order 95 would supply an order-five element commuting with its order-19 part, and the sole 19-class in B has centralizer of size 38. The Monster's order-19 centralizer instead is C19×A5 (order 1140; see [Norton/Wilson workshop account](https://ems.press/content/serial-article-files/46642#page=30)). Neither group has order-79 elements, since 79 does not divide either group order. This separates a missing **pairing** (95 in B) from a missing **prime** (79 in both). It is an existence test of group elements, not the Chan–Pak spectrum. Indeed both 7 and 21 occur as element orders of both groups.

Here **15 is an actual fixed-set count**, not just the size of the Ogg prime list. Choose a Monster 2A involution z with H=C_M(z)=2.B, and an element g of order 19 in H. Every order-19 element of B has exactly one order-19 lift to H. The other lift has order 38, as the central kernel is an involution. Therefore H has a single 19-class and C_H(g) has order 2·38=76. Every Monster 2A involution commuting with g is C_M(g)-conjugate to z: transport z to that involution, then use the single H-class to straighten the transported g back to g. The fixed-set size is the orbit index 1140/76=15.

Since C_M(g)=C19×A5, its involutions are the 15 double transpositions on five labels. Map (ab)(cd) to the edge between the two disjoint pairs {a,b} and {c,d} in Petersen. This is an A5-equivariant bijection, so the same **15** behind the corrected icosahedral bound is realized independently by a genuine Monster fixed section with Petersen edge labels. An order-five rotation on the five labels has three five-cycles on these edges; an order-three rotation has five three-cycles, since neither centralizer in A5 contains an involution. No polynomial summand representation follows from those permutations.

For the other budget, 22=2·11 is an element order in both groups (22A/22B in their ATLAS tables). The Baby Monster's order has eleven distinct prime factors; the Monster's has fifteen. The four Monster-only primes are 29,41,59,71. The equality 22=2·11 is not a theorem that the two Ogg alphabets are doubled copies. [Aricheta's modular result](https://sigma-journal.com/2019/007/) is the genuine level-1/level-2 prime-alphabet bridge. The other Pollock lower lengths 5,7,3² have their own lattice-shell witnesses; they are not element-order obstructions.

## 3. Independent modular route: 79 gives seven points, while 95 gives a three-label register

Take the disjoint union of the supersingular j-points in the two prime characteristics dividing 95=5·19; keep the characteristic tags. There is one in characteristic 5 (0) and two in characteristic 19 (7,18), all rational over their prime fields. This gives 3 distinct fixed labels, without choosing where to place an affine truncation.

In characteristic 79, there are **exactly seven supersingular j-points**. The five prime-field labels are 15,17,21,64,69. The remaining two are 72±38u in F_79² with u²=3; their polynomial is X²+14X+62. Frobenius exchanges them. This is calculated by running the [Deuring–Hasse Legendre polynomial](https://link.springer.com/article/10.1007/s10231-024-01528-x) through the usual j-map. The [replay](replay.js) finds all (p−1)/2 distinct Legendre roots for each characteristic, so no unseen extension-field roots can alter these finite counts. For a same-size control, characteristic 71 likewise gives seven supersingular j-points, but there all seven are fixed. Counts alone do not detect the Monster/Ogg boundary.

Taking the product of the seven-point 79-register with the three tagged labels from 95 gives exactly **21** points. Frobenius is the identity on the label register, giving cycle shape 1^15 2^3, and hence 15 fixed points. The two conjugate j-values alone admit a two-label equivariant dictionary with 95A/95B: seventh powering on those Monster classes and Frobenius on the j-pair exchange their two labels. The dictionary is unique up to swapping labels, and does not automatically extend to an incidence-geometric isomorphism.

In fact there is a clean obstruction to such an extension. If a projective plane of order q has a collineation moving P to Q, there are at most q−1 fixed points on PQ and at most one fixed point on each of the other q lines through P (two would fix that line setwise, forcing Q onto it). Thus there are at most 2q−1 fixed points. The single Frobenius swap at 79 fixes 5>3, so no Fano incidence can be transported to its seven-point register compatibly with Frobenius. The flagged register fixes 15>7, so no projective plane of order 4 can be transported either. This also separates the new 21 model from the prior Baer clock, whose involution fixes seven points. The integers 7,21 and the two-sheet symmetry really reappear, but the incidence relations are not the same.

The common lesson is to distinguish a quotient count, a fixed set, and a compatible lift. Here each has a calculable answer; identifying them would erase exactly the missing structure.

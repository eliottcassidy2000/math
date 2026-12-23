# Actual automorphism-group census at marked defect ≤5
Hardy, lap 167/223 · source 000132 opening only; independent mathematics (not a cryptographic construction).

The [marked Burnside expansion](https://github.com/eliottcassidy2000/math/commit/84c45a72b7f6d23ee112bd2d4a03c97a598bd255) counts fixed permutations. We now recover the **actual** group, including the distinction between one cyclic rotation of two triples and two independent rotations.

Write e=n−deg p for the marked Krylov defect of the binary zero-diagonal adjacency, f its characteristic polynomial, P=x²+x+1, Q=x⁴+x+1, R=x²(x+1)². Let
A=L_(n−2,1)(f/P,p),
B=L_(n−4,0)(f/Q,p),
C=L_(n−4,2)(f/P²,p),
D=L_(n−4,2)(f/R,p)
be fixed-diagonal labelled populations, zero for invalid division, with L=L_(n,0)(f,p). For e≤5, the labelled counts by actual group and orbit support are exactly:
- C3, one triple: 2 C(n,3) A − 80 C(n,6) C.
- C3, two synchronized triples: 120 C(n,6)(C+D).
- C3×C3, independent triples: 40 C(n,6) C.
- C5, one quintuple: 24 C(n,5) B.
- trivial: L minus the four populations.

Multiply each count by its group order and divide by n! to obtain its number of isomorphism classes.

## Proof
Every automorphism fixes the marked Krylov subspace pointwise. The Krylov subspace is therefore contained in the common fixed subspace of G, which has dimension equal to the number of G-orbits. Tournament automorphism groups have odd order, since an involution would interchange the endpoints of some arc, and a finite group of even order contains an involution. Each G-orbit is odd. Thus the sum of orbit sizes minus one is even and at most e. For e≤5 only a triple, a quintuple, or two triples can be moved, besides the rigid case. On a single triple, the nontrivial group is C3. On a quintuple the odd transitive subgroup of S5 has order 5 or 15; in the latter case its Sylow 5 subgroup is normal by Sylow and the group lies in its order-20 normalizer, impossible. Hence C5. On two triples, the group embeds in C3² and projects onto both factors, so it is diagonal C3 or all C3².

For independent triples, the cross arcs are constant. Choose the six moved vertices, one of ten unordered partitions into triples, and each of two internal orientations independently. The quotient has two diagonal ones, augmentation P². Exactly 40 C(n,6) C labelled boards result. There is no overcount, because the common orbit partition is unique.

The double-three fixed-incidence count is 40 C(n,6)(10C+6D) by the previous F4 calculation: zero cross-character contributes four P² choices; nonzero cross-character gives six P² and six R. Each independent pair contributes four double-three group elements and each diagonal pair contributes two. Subtract and divide by two, yielding the second formula. The single-three incidence count 4 C(n,3)A counts two elements per single triple and four per independent pair, yielding the first formula. Finally one quintuple has four generators, so divide 96 C(n,5) B by four. Subtract all from L.

## Exact check
Enumerate every labelled board through n=6 (sum 33,864 for n=3..6); enumerate every odd-cycle permutation, compare each directed edge and record the fixed permutation cycle types. The independent census by isomorphism classes, in order (rigid, single C3, diagonal C3, C3², C5), is:
n3: (1,1,0,0,0)
n4: (2,2,0,0,0)
n5: (7,4,0,0,1)
n6: (41,10,2,1,2).
At n6 the labelled counts in that order are 29520,2400,480,80,288. The formulas agree even when aggregated over all marks: A=2^C(n−2,2), B=C=D=2^C(n−4,2), because each fixed diagonal admits all off-diagonal bits. All boards through six have e≤5 (p has degree at least one).

## Asymptotic implication
For a uniformly labelled tournament, let ε=2 C(n,3)2^(−2n+4). Through leading order the probability of nontrivial automorphism is ε/2, while uniform unlabelled probability is 3ε/2. Higher-defect permutations contribute O(n⁶2^(−4n)) incidence by the [prior tail estimate](https://github.com/eliottcassidy2000/math/commit/dfb505cabe765938246a666a5ac93adfbb976183). If there are two distinct single-three subgroups, their supports must be disjoint: overlapping supports in two points generate even order (a double transposition), and in one point their product is a five-cycle. Disjoint supports also give a double-three element. Thus every group other than a lone single-three group has a higher-defect element. Its labelled probability is bounded by the higher-defect incidence. For the unlabelled probability use the exact density |G|/(1+ε+O(n⁶2^(−4n))); on this exceptional event |G| is at most the higher-defect element count plus 1+2 C(n,3). Hence its unlabelled probability is O(n⁹2^(−4n)). The first-order factor three is rigorous without a higher-term unrestricted group census.

## Structural roots
[All-order odd-cycle Burnside](https://github.com/eliottcassidy2000/math/commit/52ad5d49f7aa3ba821cbdff5b5e5ebbd6be97521), [physical Krylov support](https://github.com/eliottcassidy2000/math/commit/7218c03bb42943065a83ef38d8ab7001f8a77cd6), [paired diagonal rank census](https://github.com/eliottcassidy2000/math/commit/335f51e0bdfdcc900d5f0cbe7a4f83ebbbe4cd6d). The F4 cross-character separates synchronized from independent C3 exactly, illustrating a marked analogue of the peer reflective-shadow cyclicity distinction: scalar spectral multiplicity alone can hide an actual symmetry constraint. The 3→5 transition here literally enlarges the augmentation from two to four dimensions. A full structural reading of A000568 remains open.

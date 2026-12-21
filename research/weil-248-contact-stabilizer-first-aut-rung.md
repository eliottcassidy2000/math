# The first ordinary automorphism rung of the 248-contact stabilizer

Extend [Hardy's marked 248-contact checkerboard lattice](https://github.com/eliottcassidy2000/math/blob/2d171995254b41f1b5ae7da2f5a009ccd578c9ac/research/hardy-eight-dimensional-checkerboard-code-parity-twist-248-contacts.md). The metric stabilizer has order 1,536. Its ordinary automorphism group has **order 36,864**, kills the two-dimensional old center in the canonical inner map, and has no center of its own. It is nonetheless **not complete**. This separates the first rungs from the [84-contact six-dimensional tower](https://github.com/eliottcassidy2000/math/blob/7fec23374074c4a13aab364930e64396e172b926/research/hadamard-cross-polytope-deep-hole-five-rung-tower.md); it does not classify the rest of the eight-dimensional tower.

## Four lanes, two binary registers

The twisted affine code selects a direction in F₂³. Its four parallel two-point fibers are indexed by the quotient F₂². An affine permutation fixing the direction induces an arbitrary affine permutation of these four fibers, i.e. S₄, and may swap individual points in a pattern given by an affine function on the quotient. The space E of those patterns is the even binary subspace of F₂⁴. Independently the allowed metric sign changes are constant on each fiber and have pattern in the same E. Internal point swaps and sign changes commute, so
```
G = (E ⊕ E) ⋊ S₄
```
with the same lane-permutation action on each register. (Z(G)) consists of the two constant bits.

The base V=E⊕E is characteristic. The 2-core is V⋊K where K is the normal Klein four in S₄. Each nonidentity element of K has fixed subspace of dimension two on E, and the common fixed space of K is just the constants. An abelian subgroup of the 2-core with image of order two in K has order at most (2·2^4=32); with image of order four its order is at most (4·2^2=16). Thus V is the unique abelian subgroup of order 64 in that core.

## Exact automorphism count

Any induced automorphism of S₄ is inner. After composing with one such lifted inner automorphism, fix the quotient pointwise. An automorphism over that quotient is exactly a module automorphism of V together with a derivation (S₄→V): it maps each element of the chosen complement to itself times its derivation value. The module endomorphism ring of E is F₂. Indeed an endomorphism must send (e_1+e_2) to (a(e_1+e_2)+b(e_3+e_4)) by its stabilizer, and the relation between the three pair vectors inside a three-set forces b=0. Thus (operatorname{Aut}_{S₄} V=GL_2(2)).

For the derivations on one copy of E, write (s_i=(i,i+1)), (u_i=e_i+e_{i+1}), and (omega=(1,1,1,1)). The square relations give (d(s_i)=x_i u_i+y_iomega). The two adjacent braid relations force (y_1=y_2=y_3), because the order-three norm kills the relevant pair vectors and is identity on (omega). The two nonadjacent generators commute with one another's fixed pair vectors, so impose nothing further. Hence the derivation space (D) has dimension four. Equivalently it is the sum of the three-dimensional module of principal derivations taken from the full permutation space F₂⁴, with one sign cocycle (operatorname{sgn}(g)omega). The three-dimensional summand is (Q=mathbf F_2^4/langleomegaangle).

The exact group at rung one is therefore
```
Aut G = (D ⊕ D) ⋊ (S₄ × GL₂(2)),
|Aut G| = 2^8 · 24 · 6 = 36,864.
```
Here S₄ acts on derivations by conjugation of their arguments and values, and GL₂(2) mixes the two copies. The quotient is centerless; in the kernel no nonzero vector is fixed by GL₂(2). This proves the centerlessness claim. The quotient by the inner automorphisms is (C_2^4⋊GL₂(2)) of order 96: the principal derivations from V have dimension four, and the entire S₄ factor is inner.

## An explicit second-rung enlargement, without classifying it

On (D=Q⊕mathbf F_2), let parity be the well-defined sum of the four coordinates on Q. There is a nontrivial S₄-module involution ((q,t)↦(q,t+operatorname{parity}(q))). Apply this simultaneously to both copies of D; it commutes with S₄ and the register-mixing GL₂(2). Therefore it gives a genuine outer automorphism of rung one: it fixes that rung's centerless quotient and changes its abelian kernel, whereas any inner automorphism fixing the quotient is conjugation by an element of that kernel and acts trivially on it.

The two metric registers really do become interchangeable in the ordinary tower, just as [the six-name slab's linear factor exchange](https://github.com/eliottcassidy2000/math/blob/f75c9fb52948c62a10d6df13802e4c2b9be6e36c/research/euler-five-cube-slab-petersen-two-graph-and-tower.md) does not preserve every original mark. Here both sign characters are encoded on a four-lane permutation module rather than the exceptional (S_6) outer step. The [underlying square-face Hamming incidence](https://github.com/eliottcassidy2000/math/blob/672069b22219e7923558d9c1898303fc07aef0de/research/shannon-cross-polytope-40-contact-square-incidence-hamming.md) is a separate representation of a different carrier, not the source of these abstract automorphisms.

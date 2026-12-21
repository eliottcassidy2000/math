# A one-unit formula for the inert dyadic Picard ladder

The [conductor 7 and 9 computation](https://github.com/eliottcassidy2000/abstract-structures/blob/f06b10b1bb0510410729591d6aca5114dac0c881/abstract-concepts/mumford-crossed-picard-dyadic-and-ternary-norm-ladders.md) generalizes to any cyclic cubic field F in which 2 is inert. This is the dyadic analogue of the [wild-ternary one-unit formula](https://github.com/eliottcassidy2000/math/blob/abe66b02e2a164db47edb219e7ed40e210cb6897/research/gauss-hodge-cyclic-cubic-picard-one-unit-regulator-depth.md).

Take an Eisenstein-module generator epsilon of the global norm-one units; that is, epsilon and its Galois conjugate generate all norm-one units. Normalize v2(2)=1 in the inert completion. Set
```
h = v2(epsilon^7 − 1) − 1,
eta = 1 if epsilon = 1 in F_8^×, otherwise 0.
```
Deepen the dyadic cubic gluing to 2^e, e≥1, with the rational pair glued modulo 2 as before. Then the dyadic direct factor of the crossed-order Picard kernel (Pic of the order to Pic of its product maximal order) is
```
C_7^eta × (C_(2^min(e−1,h)))² × C_(2^max(0,e−2)).
```
The 7-factor and the doubled dyadic factor measure the global unit; the last factor is rational norm and is independent of it. The two regulator parameters are independent of the choice of Eisenstein-module generator. This recovers the norm-only ladder when the residue is nontrivial and epsilon^7−1 starts at depth one.

## Proof

A cyclic cubic is totally real. The norm-one global units are torsion-free of rank two by Dirichlet's unit theorem. The Galois generator sigma satisfies 1+sigma+sigma²=0 in multiplicative-module notation because the norm is one. The units are consequently a torsion-free rank-one module over the Euclidean ring Z[zeta_3], and hence free. All global units are a sign times a norm-one unit.

The local degree-three unramified completion has units decomposed as root-of-unity residue lifts times principal units. On the rational principal units cube is an automorphism, so the norm gives a split rational direct factor. The remaining principal norm-one group has its first two nontrivial graded layers given by the trace-zero plane of F8 over F2. Indeed norm on each layer is the trace, and one corrects a residual norm by a rational unit in the next layer using the cube automorphism. Squaring at the first layer sends x to x+x² on this plane, an isomorphism because the only nonzero element in the kernel on F8 is 1 and its trace is 1. After the first layer, log identifies the groups with the trace-zero part of the dyadic integers at that precision. Squaring on the deep log lattice maps onto the next layer. It follows that squaring identifies the entire first norm-one principal group with the second one (injectivity also follows because −1 has norm −1). Dividing the deep trace log by two identifies the first group with the depth-one trace-zero lattice, and this commutes with sigma.

The trace-zero lattice is free rank one over Z2[zeta_3]: the ring is the unramified quadratic DVR and its action on the Q2 plane is irreducible. Thus a vector of depth h+1 generates exactly 2^h times the first norm-one group as an Eisenstein module. The principal component of epsilon has that depth since raising to the seventh power only removes the residue lift and is invertible on principal units. Reducing at 2^e gives the doubled factor in the formula. Separately the mod-two cyclic group has order seven, and epsilon generates it if its residue is not 1. Taking seventh and dyadic powers separates the 7- and 2-primary images at each finite stage. The image of sign removes precisely the sign of the rational factor, leaving C_(2^max(0,e−2)).

The finite conductor exact sequence identifies the Picard kernel with the product of local relative unit groups modulo global ambient units. At 2 the twisted ratio is just the cubic pair ratio. The singleton cubic coordinate is unglued at **all odd** places in the normalized crossed order, so any global unit used in the complementary cubic coordinate has its dyadic contribution canceled by putting the identical unit in the singleton coordinate. Conversely the singleton contributes every allowed dyadic global-unit adjustment with no odd effect. The rational shore coordinates contribute nothing to the dyadic ratio. This splits the kernel into its displayed dyadic factor and its independent odd-place contribution; the statement does not claim a splitting from the maximal-order class groups. No geometric cycle or line bundle on a Mumford fourfold is inferred.

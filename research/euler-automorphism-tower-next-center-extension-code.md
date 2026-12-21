# The next central action is the stabilizer of an injective extension code

Let F be the enlarged twisted successor, Z=Z(F)≅F₂^(2m+16) with four affine factors, and P=F/Z. The [common commutator theorem](./automorphism-tower-twisted-entire-center-single-commutator-frattini.md) gives Z⊆F' and a common commutator detector. Denote the central extension class by e∈H²(P,Z), for trivial P-action. It determines an injective linear map
```
e*: Z* → H²(P,F₂),      λ ↦ λ_*e.
```
Write L=im(e*). The entire automorphism sequence at this stage is
```
1 → Hom(P,Z) → Aut(F) → Stab_Aut(P)(L) → 1.
```
In particular the action of a lift on Z is uniquely forced by its quotient automorphism. There is no independent choice of a linear map of the 2m+16 central bits. No splitting of this sequence is asserted.

For injectivity, choose a section P→F giving a cocycle c. If λc is a coboundary δb, the map on F written as Z×P in these section coordinates, (z,x)↦λ(z)+b(x), is a character extending λ. But every character kills F' and therefore Z. Thus λ=0. For the exact sequence, a putative lift with quotient map β and center map g has form (z,x)↦(g(z)+a(x),β(x)). It is a group homomorphism exactly when the difference g c−β*c is the coboundary of a. Since Z is characteristic and finite-dimensional over F₂, such an equation is soluble for some g exactly when β* preserves L: check each coordinate under the identification Z*=L given by e*. The map on Z* is then forced to be (e*)^(-1) β* e*, and any solution yields an automorphism because β and g are invertible. With β=1, injectivity forces g=1, and a is precisely a homomorphism.

There is a smaller, explicit detector for this extension code. If x,y commute in P, evaluation of a binary class on this pair means c(x,y)+c(y,x); it is independent of the cocycle representative. If x is the image of the common source α and y ranges over the image of the elementary abelian V constructed in the common commutator theorem, these evaluations on e*(λ) give exactly the function
```
y ↦ λ([α,v]),   v a lift of y in V.
```
This detector has full rank because [α,V]=Z. On the image of V it is a linear function, and all such detected functions vanish exactly on the image of ker([α,-]|V). Thus the center's action is encoded in a marked family of commuting-pair tests in the smaller quotient, without constructing Aut(F).

Concretely, for any β that preserves the quotient image of V and the source x, conditional on β preserving L its central action is just the induced linear action on the detected quotient of V. If a candidate quotient automorphism fails to preserve the code L, it cannot lift at all. Computing that stabilizer or proving a characteristic choice of the detector pair remains open here; this is a reduction for the next step, not recurrence.

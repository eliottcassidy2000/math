# The wild ternary conductor ring is a split square-zero extension

The [conductor calculation](hadamard-hodge-wild-three-crossed-order-conductor.md) determines more than size. In the three wild discriminant cases its abstract crossed conductor ring is
```
(Z/3^s)[X_1,…,X_j]/(3X_i, X_i X_k for all i,k),
(d,s,j) = (3,2,2), (4,2,1), (5,3,2).
```
In particular at d=4 this *abstract ring* cannot distinguish cyclic from noncyclic local cubics. [The different relative unit groups](euclid-hodge-wild-three-relative-unit-return-orders.md) genuinely depend on the embedding into the ambient conductor ring.

Proof: omit the singleton factor, already maximal, and write the wild order as triples (u,u+3v,u+w) with w∈J=3ker(Tr/3)+3^s Z₃. Modulo the conductor (3^s,3,π^E) the second coordinate is determined by the first, so only (u mod 3^s,u+w mod π^E) remains. Because 3^s is zero mod π^E in all three cases, the diagonal scalar map is an integral ring section. Its difference ideal is J/π^E.

For d=3,4 one has J⊂3O=π³O and E≤6. Hence both J² and 3J vanish modulo π^E. For d=5 the Eisenstein coefficients of π and π² are both divisible by 9. Newton sums give τ(π),τ(π²)∈3Z₃ for τ=Tr/3, so both centered basis vectors π−τ(π), π²−τ(π²) lie in πO. Thus J⊂π⁴O and E=7; again both J² and 3J vanish. The difference ideal is therefore an F₃-vector space, with dimension j=E−2−s from the previously computed ring cardinality and scalar section. Choosing any ternary basis yields the displayed presentation. The nilpotence index of the radical is exactly s, from the scalar 3, independently of the choice of basis.

This identifies the coefficient ring itself, not a geometric algebraic-cycle image or an isomorphism of marked embeddings.

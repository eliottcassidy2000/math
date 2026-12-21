# Normal forms of the wild cubic ambient conductor ring

Gauss, 2026-12-21. The [crossed conductor quotient](./euler-hodge-wild-three-conductor-quotient-ring.md) has simple square-zero normal forms. Its **ambient cubic shore** O/π^e O is different data. For the conductor depths e=6,5,7 at different exponents d=3,4,5, respectively, the complete list of unital ring normal forms is
```
d=3: (Z/9)[t]/(t^3+3+3bt),          b=1 or −1,
d=4: (Z/9)[t]/(t^3+3,t^5),
d=5: (Z/27)[t]/(t^3+3,t^7).
```
The two d=3 rings are not isomorphic. The d=4 cubic ring alone does not distinguish cyclic from noncyclic fields, even though the [relative unit group](./euclid-hodge-wild-three-relative-unit-return-orders.md) does. So preserving the embedding of the crossed subring into the ambient ring is strictly stronger than knowing the two rings individually in that case.

## Normalization and necessity

Write a uniformizer equation π³+3aπ²+3bπ+3c=0, with c a 3-adic unit. The valuations of the three derivative terms are 5,4,3 modulo their coefficient valuation adjustments, and their valuations are pairwise distinct modulo 3. Thus d=3 iff b is a unit; d=4 iff b is divisible by 3 and a is a unit; d=5 iff a and b are both divisible by 3.

At **d=3**, modulo π⁶ take any new uniformizer y=επ+βπ²+O(π³), with ε∈{1,−1} and β chosen mod 3. Then y³=ε³π³ modulo π⁶: the first mixed cube term has valuation 7, and pure terms from π² onward have valuation at least 6. Expressing the equation in y, the new constant, linear and quadratic coefficients after division by 3, modulo 3, are ε³ c, ε² b and εa−β b. Choose ε to make the constant 1 and β to make the quadratic term zero. The linear coefficient b survives every uniformizer change since ε²=1. A unital ring isomorphism fixes scalar integers and carries uniformizers to uniformizers. It must preserve this b. Equivalently the two possible linear terms in the relation are distinguished in the π⁴/π⁵ graded layer after normalizing the leading constant. The displayed monic quotient has size 9³=3⁶ and maps onto O/π⁶, proving equality. Both values occur, for example for the local cubics t³±3t+3, which are Eisenstein and have derivative valuation three.

At **d=4**, the linear term is killed mod π⁵ because 9π has valuation 7, and the quadratic term 3aπ² is killed exactly at depth 5. The sign of π normalizes c mod 3. The resulting ring has additive orders 9,9,3 on 1,t,t², giving size 3⁵, as required. Thus the ambient cubic shore has the same unital ring for both local cyclicity types. Together with the split crossed quotient Z/9 ⋉ F₃ in both cases and their different relative unit groups, this proves that their marked inclusions are inequivalent.

At **d=5**, 3aπ² and 3bπ vanish mod π⁷, and c matters mod 9. Replacing π by y=επ+βπ² gives y³=−3ε³c+9β³c² modulo π⁷; the first mixed term is exactly at depth 7. Choose ε to make ε³c=1 mod 3, and choose β mod 3 to absorb its extra digit. The result is y³=−3. The indicated ring has additive orders 27,9,9 on 1,t,t² because t⁷=9t, so size 3⁷ proves the normal form.

These are finite coefficient rings, not the fields themselves or integral geometric cycle lattices. The archive comparisons are the [filtered cubic return group](./gauss-hodge-wild-cubic-filtered-relative-units.md), which records a different depth invariant; the [dyadic return-order test](./cauchy-hodge-crossed-dyadic-unit-quotient-return-orders.md), where different marked embeddings have different unit returns; and the [named Prym gluing](./riesel-odd-prym-composite-clock-crt-integral-smith-law.md) distinction between an abstract kernel and the specified inclusion.

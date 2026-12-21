# The full uniformizer-depth filtration of the wild relative unit group

Gauss, 2026-12-21. Refine [the relative return-order table](./euclid-hodge-wild-three-relative-unit-return-orders.md) and [the conductor-ring calculation](./euler-hodge-wild-three-conductor-quotient-ring.md). The abstract group and conductor alone leave open where each return order first occurs. Here is the exact filtered group on the cubic shore.

With the same notation, let P=(1+πO)/(1+J), with J=3 ker(τ)+3^s Z₃, τ=Tr/3, and s=2,2,3 at discriminant exponents d=3,4,5. Define P_i as the image of 1+π^iO. Then:
```
d                 P_1                    P_2       cyclic deep groups
3                 C9 × C3                C9        P3=P4=P5=C3
4 cyclic          C3^3                   C3^2      P3=P4=C3
4 noncyclic       C9 × C3                C3^2      P3=P4=C3
5                 C27 × C3               C9 × C3   P3=C9; P4=P5=P6=C3
```
Each unstated group at higher depth is trivial. In the noncyclic d=4 case, P₂ is the entire subgroup killed by cubing. At d=3 an element of order nine can already be taken at depth 2; at d=5 the order-27 elements all have depth 1, but order nine persists to depth 3.

## Proof

The ramification index is 3, so the 3-adic logarithm is an isomorphism on 1+π²O (depth 2 is beyond 3/(3−1)). The earlier relative-unit calculation proves log(1+J)=J. Hence for every i≥2,
```
P_i = (π^iO + J)/J
```
in additive notation. For i≥3 the subgroup is inside 3O, on which the quotient by J is exactly the cyclic trace coordinate τ modulo 3^s. If the different is π^dO, trace duality gives
```
Tr(π^iO) = 3^floor((i+d)/3) Z₃.
```
Indeed containment in 3^aZ₃ is equivalent to π^iO⊂3^a D^(-1), since π^iO is an O-ideal. This proves the formula for P_i, i≥3, and the actual equalities at consecutive depths where the trace subgroup is unchanged.

For i=2, P₂ has size 3^s: P₃ has size 3^(s−1) and U₂/U₃ has size three, without intersection loss because J⊂π³O. Its triple is the image of π⁵O, namely P₅. At d=3 and d=5 this triple has size three, giving C9 and C9×C3 respectively; at d=4 it is trivial, giving C3². The P₁ groups are those of the exact norm calculation cited above. In particular at d=3 and in the noncyclic d=4 case P₃=3P₁; at d=5 P₃=3P₁ and P₄=9P₁. In the cyclic d=4 case P₃ is nonzero while 3P₁=0, so the depth-three read and the order-three read are genuinely different.

This is a spectral coefficient-order calculation, not the return dynamics of a cycle correspondence. It makes three archive comparisons precise: the [dyadic unit return test](./cauchy-hodge-crossed-dyadic-unit-quotient-return-orders.md) can distinguish equal additive data; the [Fermat ruling saturation](./gauss-hodge-even-fermat-ruling-saturation-all-degrees.md) requires naming which inclusion is measured; the [Mumford mixed-circle separation](./gauss-hodge-mumford-dwork-regular-circle-independence.md) works at the rational level and therefore cannot see these depth distinctions.

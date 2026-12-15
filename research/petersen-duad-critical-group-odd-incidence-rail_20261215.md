# The odd nine-clock sandpile is controlled by the duad incidence map

This gives a short functorial explanation of the [corrected nine-clock Smith data](https://github.com/eliottcassidy2000/math/blob/6e9788e1019ddffeb445b8de83e6f878a234c53f/research/gilbreath-width45-integral-smith-torsion-versus-petersen.md). The full Smith group of KG(n,2) is known from [Ducey et al.](https://arxiv.org/abs/1707.09115); the scope here is a direct odd-primary presentation that keeps the maps and the signed rail action. No identification with the 45-dimensional CRT tensor is needed.

## Incidence contraction

For n≥5 let m=binom(n,2) and B be the unsigned n×m point–duad incidence matrix. Work over R=Z_p for an odd prime p. Write α=(n−1)(n−4)/2, γ=(n−3)/2 and C=I−J_n/4. The KG(n,2) Laplacian is
```
L = α I_m + B^T C B.
```
Indeed adjacency of disjoint duads is J_m−B^T B+I_m, and B^T J_n B=4J_m. On the points, B B^T=(n−2)I_n+J_n. Consequently
```
S=α I_n + C B B^T = γ(n I_n−J_n),    B L = S B.
```
The constant direction is kept until taking torsion. A Schur elimination when α is a unit identifies the full Laplacian cokernel with coker S; equivalently the induced point and duad maps B and B^T on degree-zero classes compose to the unit −α there. Since the Smith form of nI−J is (1,n repeated n−2 times,0), the p-primary group in this case is
```
Z/p^v_p(γ) ⊕ (Z/p^(v_p(γ)+v_p(n)))^(n−2).
```

## The other odd primes

When p divides α, it cannot divide γn: the possible shared integer differences between {n−1,n−4} and {n,n−3} are 1, 2 or 4. Thus S has free cokernel with zero torsion. The sequence 0→ker B→R^m→R^n→0 is exact: the image contains 2e_i by combining the three duads on a triangle, so B is onto at every odd prime. On ker B, L acts as α. The connecting map from ker S≃R into (ker B)/α(ker B) has kernel B(ker L)=(n−1)R, by the constant vectors. Its image therefore has order p^u for u=v_p(n−1). A cyclic subgroup of order p^u in a homocyclic group with exponent p^a can be carried by a basis change onto the first coordinate's unique order-p^u subgroup. Taking the resulting quotient gives the critical group
```
(Z/p^a)^(m−n−1) ⊕ Z/p^(a−u),    a=v_p(α),  u=v_p(n−1).
```
This is an exact sequence on the marked incidence maps, not just an eigenvalue or group-order argument. The derivation does not cover p=2.

## The marked rail on the graph group

At n=6 the point matrix is (3/2)L(K6) over Z_3. Thus the shared free constant is not a sixth ternary torsion generator: the actual 3-part is Z/3 ⊕ (Z/9)^4. At p=5 the incidence-kernel formula gives (Z/5)^8. Multiplication by 3/4 on the odd group kills 3^5 elements on the first step and 3^9 by the second, while cycling the nonzero 5-primary coordinates by the scalar 2 (period 4). More generally, on the ternary part of KG(n,2), α is always a unit when 3 divides n, and the nilpotence depth of 3/4 is v_3(n)+v_3(n−3). So the two-step disappearance at six points is not universal: already n=9 takes three, and n=12 also takes three. The point Laplacian explains the extra valuation before any numerical Smith replay.

This differs from the [Petersen opposite-triangle transfer at 2](https://github.com/eliottcassidy2000/math/blob/24fb33efd610bc39c68fc12f7d022a7cab329f93/research/petersen-opposite-triangle-vertices-critical-group-transfer.md) and the [rank-45 reflection lattice](https://github.com/eliottcassidy2000/math/blob/bd070ace160023f34d618034d28a5875a81eb225/research/gilbreath-rank45-antipodal-integral-gluing-and-petersen_20261215.md). The graph-group scalar is well-defined on odd torsion; it does not enforce signed integer divisibility of a physical rail or repair the incompatible mod-21 common signs.

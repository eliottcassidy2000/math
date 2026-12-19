# The negative cycle folds into two D paths, with an elementary 2-defect

Extend [Euler's negative seam square identity](https://github.com/eliottcassidy2000/math/blob/215bbc0e369060754f8c70a83948672240f24ede/research/koizumi-signed-cycle-exact-sign-and-gcd-recovery.md) for Koizumi's signed strips. Let the base be a negatively signed cycle of length h=2m≥4, with exactly one negative seam after vertex switches. For every odd n, let M be the strip's signed biadjacency matrix, with its columns identified by the all-vertical matching, and put d=gcd(h,n).

1. The marked cycle has a signed reflection whose two invariant subspaces are each a weighted finite D path: one outside edge has weight sqrt(2), and the others weight 1. Adjoining a decoupled zero mode to each gives D_(m+1), with the small m=2 case interpreted as the three-vertex path. This explains the square identity at the operator level; it is not a bijection on individual matchings.
2. The cokernel of M over Z is **exactly (Z/2)^(d−1)**. In particular determinant valuation d−1 consists entirely of order-two factors, not one factor of order 2^(d−1). This is a direct calculation for the original signed strip.

## Reflection and its integral cost

Use the antiperiodic cyclic basis with e_(j+2m)=−e_j and shift S e_j=e_(j+1). The signed adjacency is S+S^(-1). Reflection sends e_j to e_(−j), commutes with the adjacency, fixes e₀, and acts as −1 on e_m. For 1≤j≤m−1 the vectors (e_j±e_(−j))/sqrt(2) give the two reflection sectors. In the plus sector the link to e₀ is weighted sqrt(2), whereas the link to e_m cancels; in the minus sector the reverse holds. Reflect one path to identify both sectors. In D_(m+1) the symmetric average of the two fork leaves has exactly this weighted edge, and their antisymmetric difference is the decoupled zero. The same description for a two-leaf 3-vertex path handles m=2. The reflection preserves shores, and the construction respects layers, so the block description works for the strip as well. Without the square-root normalizations the sum and difference basis, with the two fixed vectors, has index 2^(m−1) in the original cycle lattice (one determinant of size two per nonfixed pair). Thus the folding is not an unrestricted integral splitting at 2.

## Computing the actual strip Smith factors

Euler's signed count gives |det M|=2^(d−1). It remains to get the mod-2 kernel dimension, since determinant alone does not say how those factors split. Over F₂ the seam sign disappears and S is now the ordinary cyclic shift of length h. Let H be the full strip adjacency, with diagonal layer block A=S+S^(-1) and off-diagonal block I. A kernel vector has layer values v_i satisfying v₀=v_n=0 and v_(i+1)=A v_i−v_(i−1). The first layer v₁ determines the rest, and the final condition is u_n(A)v₁=0. For n=1 the strip is empty and the same kernel count is zero.

Over F₂ identify the cyclic space with F₂[z]/(z^h−1). The elementary Laurent identity
```
u_n(z+z^(-1)) = z^(-(n−1)) (z^(2n)−1)/(z²−1)
              = z^(-(n−1)) ((z^n−1)/(z−1))²
```
holds as a polynomial identity after removal of the unit power of z. Write h=2^a h₀ with h₀ odd. The polynomial z^n−1 is squarefree since n is odd, and its common roots with z^h₀−1 are precisely the d distinct d-th roots of unity. Removing z−1 and squaring leaves degree 2(d−1) in the gcd with z^h−1: all its other common roots have multiplicity exactly two, permitted since a≥1. Multiplication by this polynomial on the cyclic module has kernel dimension equal to that gcd degree. Thus dim ker H=2(d−1). The block form H=[[0,M],[M^T,0]] shows dim ker M=d−1. Exactly d−1 Smith entries are therefore even. Their product has valuation d−1 and has no odd prime divisor, so all these entries are exactly 2, and all remaining ones are 1.

The [two-sector height folding](https://github.com/eliottcassidy2000/math/blob/35b55d87e93a4742dbca63a94d584c5f2698b940/research/koizumi-height-transfer-path-splits-into-affine-cycles.md) suggests using actual reflected ports; the [marked Smith repair](https://github.com/eliottcassidy2000/absolute-shtuka/blob/01c4202c3b7130c639d4042389980f87ee2d73ea/sources/project04-marked-pencil-exact-two-grade-smith-thickness.md) distinguishes determinant from the complete local defect; and [the named tournament spine](https://github.com/eliottcassidy2000/math/commit/81291d93b96f67da9c1a5de15e47919a8fa4e5e3) motivates retaining the reference matching when carrying the relation across layers. This is an integral refinement of a synthetic graph count, not a claim about a global arithmetic comparison.

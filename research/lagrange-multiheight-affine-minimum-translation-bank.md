# The minimum translation bank for a given affine center read

[Euler's variable-depth model](https://github.com/eliottcassidy2000/math/blob/ee3ae91bd8f052347ac2f84502351e69b518e01a/research/euler-multiheight-affine-variable-reading-depth.md) uses the full order-bounded subgroup E[p^u] as translations. The same center and all the same determinant readings can be achieved with the smaller **p^(A−u)E**. It is the unique smallest Aut(E)-invariant translation subgroup of exponent p^u. Here p is odd, E=⊕_i (C_(p^a_i))^(m_i), and A=a_k is the largest height.

## Exact interval of admissible banks

Let V≤E be Aut(E)-invariant. The independent sign changes on the cyclic coordinates isolate each coordinate of an element of V: take the difference with its sign change and divide by 2. Thus V is the coordinatewise direct sum of cyclic subgroups, and permuting the equal-height coordinates makes all their retained lengths equal. Write u_i for this retained length at height a_i. Opposite coordinate shears give exactly the inequalities, for a_i<a_j,
```
u_i ≤ u_j,     a_i−u_i ≤ a_j−u_j.
```
Indeed a lower-height coordinate sent into a higher one preserves its order. In the other direction a cyclic subgroup of length u_j maps to a subgroup of length max(0,u_j−(a_j−a_i)); the canonical quotient achieves this maximum. Those two bounds give the inequalities. Conversely those inequalities ensure containment under every coordinate homomorphism, hence under every automorphism. This also shows directly that these odd-p invariant subgroups are fully invariant.

In particular u_k=u if the translation exponent is p^u. The bounds from the final coordinate give
```
max(0,a_i−(A−u)) ≤ u_i ≤ min(a_i,u).
```
Both extreme profiles satisfy all inequalities. Thus every admissible V lies between p^(A−u)E and E[p^u], and the minimal and maximal banks are unique as actual subgroups.

## Same center and determinant seam at either extreme

For Q(V)=V⋊Aut(E), the independent central inversion acts as −1 on V, so V lies in the derived group and does not affect the determinant abelianization. Commuting with that inversion rules out any translation component in the center. Commuting with the whole linear group makes the remaining component a common scalar, and commuting with V is precisely the condition that the scalar be 1 modulo p^u, since V contains an element of order p^u. Thus all these banks have the same cyclic center and exactly Euler's determinant center map, not just the same visible length.

The smallest bank has log_p order Σ_i m_i max(0,a_i−A+u), instead of Σ_i m_i min(a_i,u). For heights (2,4,6) with one copy each and u=2, the minimal translation bank is cyclic of order p² rather than order p⁶. Both have center C_(p⁴) and the same completely invisible determinant read. The translation banks give distinct actual affine inputs, so a next-step invariant that distinguishes them cannot be a function of just their center-to-abelianization diagram. No claim is made that ordinary Aut changes one bank into the other.

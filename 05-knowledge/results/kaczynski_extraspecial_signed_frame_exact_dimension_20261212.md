# Split and quaternion frame ranks for every extraspecial 2-group

2026-12-12. Applies [Shannon's central involution fold](https://app.slack.com/archives/C0CR5PHT4LR/p1797060310874699) to the two quadratic types extending [the four/eight Q8 calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797060273286539), and gives the matching unrestricted real lower bound.

Let G be the central product of m>=1 factors with common central involution z. In the plus type all factors are D8; in the minus type one factor is Q8 and the rest D8. A representation detects z if it does not make z the identity. The exact dimensions are

| type | unsigned permutation slots | signed permutation axes | arbitrary real dimension |
| --- | ---: | ---: | ---: |
| plus | 2^(m+1) | 2^m | 2^m |
| minus | 2^(m+2) | 2^(m+1) | 2^(m+1) |

Thus no more general real linear coordinates can improve on integral signed axes. In the natural minimum tensor models, mod 2 forgets z, but the split type retains an elementary image of rank m, and the quaternion type rank m+1. Mod 4 already recovers z exactly as the central sign.

## Unsigned: the maximum singular subspace

The quotient V=G/<z> has dimension 2m over F2. Define q(v) by g²=z^q(v), and its polar form by commutators. Each D8 block has two isotropic generators with pairing one, while each Q8 block has q=1 on the three nonzero vectors. If a subgroup K avoids z it injects into V; all squares and all commutators of K must be trivial, so its image is totally singular. Conversely the inverse image of a totally singular subspace is an elementary abelian group, hence has a complement to <z>. Minimum unsigned degree is the smallest index of a subgroup avoiding z, by taking the orbit of any point moved by z.

A totally singular subspace has dimension <=m by symplectic orthogonality. Plus attains m by taking one isotropic generator per block. Minus attains m−1 by skipping the quaternion block, and cannot attain m: a singular Lagrangian would admit a symplectic basis with its first m vectors forming the singular half, which forces sum_v (−1)^q(v)=+2^m by summing block by block. But for the stated minus form the D8 blocks each have signed sum +2 and the Q8 block signed sum −2, giving −2^m instead. The displayed permutation counts follow. Folding each z-pair gives the signed count, or use the following explicit constructions.

## Signed and real: the same exact minimum

A real representation detecting z has a nonzero negative z eigenspace. It is a module for the real group algebra quotient imposing z=−1. This quotient is the tensor product of the corresponding central-odd algebras of the individual factors: factor generators commute across blocks, and both sides have dimension 4^m by their coset bases. For D8 the algebra is M_2(R), with the two generators the sign diagonal diag(1,−1) and the two-axis swap, which anticommute and square to +1. For Q8 it is the real quaternions H, with i,j squaring to −1 and anticommuting. Hence the full algebra is M_(2^m)(R) or M_(2^(m−1))(H). Every nonzero real left module has dimension at least that of one column, 2^m or 2^(m+1): diagonal matrix idempotents split it into isomorphic pieces, each a module over the corresponding division algebra.

Take the tensor product of the two-axis D8 models and, in the minus case, left quaternion multiplication on (1,i,j,k). These operators are signed integer permutation matrices, achieving the bound. Mod 2 each D8 diagonal generator disappears and the swap survives, while quaternion multiplication becomes the regular Klein-four permutation on its four unsigned basis slots. These factor permutation actions are independent in the tensor product, giving image ranks m and m+1 as claimed. Over Z/4, −I and I differ on every marked coordinate. It is exactly the mark retained by integral comparison that the residue axes alone lose.

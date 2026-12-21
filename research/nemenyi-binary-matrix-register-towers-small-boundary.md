# Binary matrix-register towers: the two-coordinate and one-coordinate boundaries

Continue the [uniform d,m≥3 matrix-register result](https://github.com/eliottcassidy2000/math/blob/dbc16d681e7ad833f2077c393e53d1639c298180/research/lagrange-binary-matrix-register-tower-square-swap-law.md). Let E(d,m)=(F₂^d⊗F₂^m)⋊GL_d(2), only the first leg acting. Count the initial group as rung zero. The complete boundary cases are:

| Dimensions | First complete rung |
|---|---:|
| d=m=2 | 2 |
| min(d,m)=2, max(d,m)≥3 | 1 |
| m=1, d=2 or d≥4 | 0 |
| m=1, d=3 | 1 |
| d=1, m=1 or 2 | 1 |
| d=1, m≥3 | 2 |

In particular the two-coordinate square follows the larger-square swap law, but for a different reason: its final quotient itself has an outer automorphism; the binary register refuses to lift it.

## The dimension-two natural module

Put S=GL₂(2)=S₃, with natural module U=F₂². The normal C₃ acts without fixed vectors, so H¹(S,U)=0. Indeed one first kills the cocycle on C₃ by averaging, and all remaining values must be C₃-fixed. Also End_S(U)=F₂, and S is complete. The O₂ argument, the first-step computation and the two-leg cocycle argument of the uniform proof therefore apply with either leg of dimension two. There is no graph automorphism of S to test. In a rectangle with the other dimension at least three, distinct quotient factors cannot swap; the larger factor's graph automorphism cannot lift on its natural constituent. Consequently the first step is complete. The initial group has an outer input-basis change in all these rectangles.

## The square of side two

The sequence of group orders is 96→576→1152. At the middle rung the additive module is N=U⊗U under S×S. The centralizer of the product action is scalar, and H¹(S×S,N)=0 (one can average on the normal 3-subgroup C₃², which has no fixed vector). Transposing the tensor factors supplies exactly one non-inner quotient action, hence the next group is N⋊D with D=S wr C₂ of order 72. This is the first candidate for completeness.

Here A=C₃² is characteristic in D and D/A acts on A as the order-eight monomial sign group over F₃. It acts faithfully, and O₂(D)=1: a normal 2-subgroup would centralize the normal A, whose centralizer is A itself. Thus N is characteristic as O₂(N⋊D). After extending the coefficient field of N to F₄, the distinct A-characters occurring in N have labels

    (1,1), (1,−1), (−1,1), (−1,−1) in F₃².

They are the nonzero points on the two diagonal lines. The stabilizer of this set in GL₂(3), with its induced dual action, is exactly the order-eight signed permutation group in the diagonal basis; it is already the action of D/A. Consequently any automorphism of D that lifts to N agrees on A with an inner automorphism. An automorphism of D fixing A pointwise is inner by A: it induces the identity on D/A by faithfulness, and the remaining cocycle in A is principal by averaging over the order-eight quotient. This excludes every outer lift without needing to classify Aut(D). For instance the matrix with rows (1,1),(1,−1) normalizes the quotient action on A after identifying the sign group in the coordinate basis, but it exchanges diagonal and axial characters and cannot lift to N.

The centralizer on N is still scalar, and H¹(D,N)=0 by averaging on A and then using N^A=0. The quotient D is centerless (its center would centralize A and lie in the invariant part of A, which is zero). Thus N⋊D is centerless and all its automorphisms are inner.

## One-coordinate legs

For m=1, d≥2 there is no multiplicity-basis group. The vanishing natural cocycles complete the initial affine group at d=2 and d≥4; for d=3 the surviving affine cocycle and its next-step vanishing are exactly the [one-copy terminal argument](https://github.com/eliottcassidy2000/math/blob/8f43d2714912abb16d32108956e492c4440c351b/research/erdos-ternary-terminal-register-all-multiplicities.md).

For d=1 the initial group is C₂^m and its first automorphism group is GL_m(2). At m=1 it is trivial, and at m=2 it is the complete S₃. At m≥3 the natural action and its dual are inequivalent, so the graph duality is non-inner. The full automorphism group of a nonabelian simple group S is complete: its Inn(S) is its unique minimal normal subgroup (any disjoint normal subgroup would centralize it, and its centralizer is trivial). Restrict an automorphism of Aut(S) to this characteristic subgroup, compensate by the corresponding inner automorphism of Aut(S), and use the same trivial centralizer to see that the remaining map is the identity.

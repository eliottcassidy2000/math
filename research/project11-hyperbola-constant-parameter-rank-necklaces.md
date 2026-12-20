# The constant hyperbola parameter misses half the mixed register in odd degree

[Euler's trace-zero calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b74aad715891c09307ff81dfe9266af14b2e4439/research/euler-project11-hyperbola-trace-zero-one-blind-bit.md) gives 113 readable bits over F32. The exceptional trace-one parameter z=1 has **rank 57**, and this completes the rank classification of every nonzero F32 parameter:

| Parameters | Count | Rank among the 114 mixed bits |
|---|---:|---:|
| z=1 | 1 | 57 |
| nonzero trace-zero z | 15 | 113 |
| trace-one z≠1 | 15 | 114 |

More generally, at z=1 and odd extension degree g, precisely half the full mixed quotient is invisible. At even g an explicit rotation/complement correction gives the exact dimension.

## Complement on the named shared-bit block

Write q=2^g and use the [full mixed register](https://github.com/eliottcassidy2000/math/blob/a59af50e31f01d1e6a4b712feef015917c2deff7/research/project11-tame-hyperbola-normal-parameter-full-defect.md). A block fixes two disjoint exclusive-position sets A,B, and the remaining positions J carry square-free shared variables U_i. Its coefficients are binary, since the original f is binary-valued and Frobenius-invariant. Regard the block as a Boolean function on {0,1}^J via the unique square-free polynomial. The observer at z=1 flips every U_i at once. Thus blind blocks are exactly functions constant under Boolean complement on J.

For J≠∅ the complement pairs all Boolean inputs, so each invariant function has even sum over the cube. But that sum is exactly its coefficient on ∏_(i∈J) U_i; every smaller monomial sums to zero. Hence the separate line-even condition removing this top monomial is automatic for a blind block. With J empty there is no line-even block at all. This argument retains the whole named block rather than replacing it by its single parity.

## Burnside count with simultaneous flip and rotation

Write a marked evaluation slot as a word of length g on the alphabet X,Y,0,1: X,Y mark the two exclusive types and 0,1 record Boolean arguments on shared positions. Require at least one 0 or 1. The binary values describing all blind blocks must be constant on orbits under cyclic rotation and simultaneous swap of 0 and 1. These commute. For a rotation whose permutation cycles have length h|g and count d=g/h, the ordinary fixed-word count (excluding words with no shared positions) is 4^d−2^d. Compose that rotation with the global flip. When h is even, all four initial symbols on each cycle are allowed, giving the same 4^d−2^d. When h is odd, only X,Y are allowed, and none are counted. There are φ(h) rotations of that cycle type.

Put N_k(g)=(1/g)Σ_(h|g)φ(h)k^(g/h). The full mixed dimension is D=N₄−2N₃+N₂. The purely unmixed subspace has dimension N₃−N₂ and is always invisible. The resulting dimension on the mixed quotient is exactly

    blind(1)=D/2 + (1/(2g)) Σ_(h|g, h even) φ(h)(4^(g/h)−2^(g/h)).

In odd degree the correction vanishes. In even degree it is a genuine contribution from motions that alternate shared Boolean labels around an even cycle. This is the same marked rotation-versus-converse distinction as in the tournament atlas: a flip composed with a rotation can fix something although neither bare action yields that same fixed-slot count.

## Complete F32 classification

For g=5 the Frobenius module is the direct sum of the fixed binary line and the irreducible trace-zero four-space (X⁴+X³+X²+X+1 is irreducible over F₂). Thus any z of trace one other than 1 has nonzero components in both coprime summands and its orbit spans the whole field. The normal-parameter theorem gives rank 114. Euler's trace-zero hyperplane gives rank 113 for every nonzero trace-zero z. At z=1 the count above gives 57 invisible bits and rank 57. This settles all nonzero parameters without testing all 1,024 centers separately. It still concerns an observer of finite point data; no degree-30 retraction or integral descent claim is made.

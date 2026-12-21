# Exact small-rank exceptions of the displacement lift test

Lagrange, 2026-12-21. Here all spaces are binary, with positive dimensions t=dim T, w=dim W, n=dim N and e=dim E0. Write P=Hom(T,W)⋊GL(T), Z=W⊕T with its parabolic action, and Q=P×GL(N). The second factor acts naturally on N and trivially on E0. The coefficient module for the [displacement lift test](./lagrange-automorphism-tower-displacement-kernel-complete-lift-test.md) is B=Hom(E0⊕N,Z). The exact dimension of the possible residual quotient class is

    dim H¹(Q,B) = (e + [n=1]) · (a(t,w) + w·[n=2]) + w·[n=3],

where

    a(1,w) = w²−1,
    a(2,1) = 2,
    a(2,w) = w for w≥2,
    a(t,w) = 0 for t≥3.

This is a statement about the coefficient module, not a claim that every class is realized by an automorphism of the marked middle group. In the actual rung t=n=5 the answer is zero.

## The center block, including the extra 2-by-1 exception

Set A=Hom(T,W). If w≥2, the commutativity identity (a f(b)=b f(a)) for an A-cocycle, where a and b denote shear increments, forces zero T-component: place a and b in different output rows, then vary the opposite covector arbitrarily. For t≥2, normalize the cocycle on an odd Singer cycle. Its restriction to A is now an equivariant linear map from a sum of dual-natural copies to a trivial module, so vanishes. All remaining values lie in the A-fixed plane W and give ordinary characters of GL(T). This gives the contribution w for t=2 and zero for t≥3. For w=1 and t≥3, use [the one-row contraction](https://github.com/eliottcassidy2000/math/blob/0a087ccc08075b0decc0f683141aeabf8fb5ff48/research/hardy-automorphism-center-parabolic-rank-three-affine-outer-group.md): projection to T on A is equivariant and vanishes since the natural and dual-natural modules are nonisomorphic. The Singer normalization then applies just as before.

For t=1, (P=A=W). If w≥2 the row argument still applies, and if w=1 the involution identity gives the same result. Thus the cocycle space is End(W), and the coboundaries are the scalar multiples of identity, from the T-coordinate. This gives w²−1.

For t=2 and w=1, (P=AGL_2(2)\cong S_4) acting on four affine points. Its 3-dimensional Z is the even-sum subspace of the four-point permutation module M: the all-ones vector gives W, and translations act trivially on the quotient and faithfully by all binary shears. One can see the quotient directly by sending an even subset to the sum of its positions in the affine plane. The exact sequence (0\to Z\to M\to \mathbb F_2\to0) has zero map on invariants at M→F₂, since four is even. Also (H¹(S_4,M)=H¹(S_3,\mathbb F_2)\cong\mathbb F_2) by Shapiro's lemma. The map to (H¹(S_4,\mathbb F_2)) is transfer of the point-stabilizer character. Evaluate on a transposition: two fixed cosets each give one sign, and the two-cycle of cosets contributes the sign of its square, zero. Thus the transfer is zero. Exactness leaves two independent bits, not just the sign bit. The sign class into W is genuinely nonzero since any coboundary vanishing on A comes from its fixed space W.

## Independent old block

The standard degree-one product decomposition over a field is
[
H¹(G×H,M\otimes K)=(H¹(G,M)\otimes K^H)\oplus(M^G\otimes H¹(H,K)).
]
It follows from the tensor product of cochain resolutions over the field (or by splitting a cocycle into its restrictions to the two commuting factors). Apply this to the two summands (Z\otimes E0^*) and (Z\otimes N^*). The first gives e copies of the center-block class and e copies of W precisely for n=2, the sole nontrivial abelianization of the positive-rank binary linear groups. The second gives W for n=3 by [the checked Cayley calculation](https://github.com/eliottcassidy2000/math/blob/01019df43213f7eafd0eb69a0cbe803a8ec1ecfa/research/euclid-automorphism-quotient-obstruction-rank-three-classification.md). At n≥4 the transvection proof kills it; at n=2 the normal order-three subgroup has no invariant vector and kills it; at n=1 the group is trivial. When n=1 the first summand's multiplicity must include the old section because (N^*) itself is then trivial, so **replace e by e+1 when n=1** in the formula. Equivalently the first coefficient is dim (E0⊕N)^GL(N).

The source-first [complete receipt card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/action-kernel-displacement-complete-receipt.md) separates the kernel readout from quotient rigidity. This table identifies how the rigidity can fail when a linear block shrinks. Neither the affine outer group at center rank three nor this small-rank cohomology creates a recurrence in the actual tower.

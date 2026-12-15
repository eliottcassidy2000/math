# Exact real rank of a common projective tournament comparison fiber

**Proved in the finite binary address model.** Extend [Heraclitus's honest symmetric comparison fiber](https://github.com/eliottcassidy2000/absolute-shtuka/blob/34d0146d09fd591d395370458c0191e756465ef3/notes/heraclitus_common_tensor_fiber_cube_symmetry_rank_20261215.md). Allow orthogonal translations R(h) on a shared real fiber to multiply up to a scalar sign. Conjugation still acts honestly on symmetric tensors. Require a nonzero symmetric comparison for every distinct pair x,y, with reversal sign and conjugation under each translation. We prescribe the square exponents q(h) defined by R(h)^2=(−1)^q(h), and thus its polar commutator B. This changes only the finite comparison representation, not the Gowers estimate or the conditional status of the [Chowla source](https://github.com/Vlado-V/ordinary-chowla).

Put rank(B)=2s, W=rad B, r=dim W, and W₀=ker(q|W). For d≥1 the exact real fiber rank is:

| Square data | Least real rank |
|---|---:|
| q vanishes on W; Arf(q on V/W)=0 | 2^s(r+1) |
| q vanishes on W; Arf(q on V/W)=1 | 2^(s+1)(r+1) |
| q is nonzero on W | 2^(s+1)r |

The first line includes the honest d+1 result (q=B=0). If only B is prescribed, minimize over q: the answer is 2^s(d−2s+1), attained by q zero on W and split on the symplectic part. If even B is freely chosen, projectivity beats the honest real rank only at d=2 and d=4, attaining rank d in those two dimensions. Odd-dimensional center effects are not counted as arithmetic descent.

## Which directions are actually hidden?

Write R for a representative of the sign-projective action. A nonzero symmetric comparison T at displacement h must satisfy R(h)T R(h)^T=−T: this is exactly the condition of translating the edge by h and reversing it. Given such a T independently in each direction, translate it by the honest conjugation action to get all comparisons.

If q(h)=1, R(h) is an orthogonal complex structure. On any invariant plane spanned by a real unit vector v and R(h)v, the operator with diagonal (1,−1), extended by zero on the orthogonal complement, is symmetric and changes sign under conjugation. If q(h)=0, R(h) is an orthogonal involution: the symmetric negative channels are precisely the off-diagonal blocks between its two sign eigenspaces. For h outside W the two eigenspaces must both exist, because another translation conjugates R(h) to −R(h). Consequently only the commuting radical involutions h∈W₀ can be hidden.

On W₀, pick commuting involution lifts of a basis and define the lift of a sum by multiplying them. That changes only scalar signs, not the conjugations. The simultaneous central characters appearing on the fiber must affinely span W₀*: a nonzero direction is invisible iff every appearing character takes the same sign on it. Hence at least dim W₀+1 distinct character blocks are necessary. Conversely that many blocks with characters 0 and a basis suffice, because all remaining h already have a negative symmetric channel.

## The real size of one central block

This is the usual real twisted group algebra of a binary quadratic form (see [Elduque–Rodrigo-Escudero, Clifford algebras as twisted group algebras and the Arf invariant](https://arxiv.org/abs/1801.07002)). For clarity the size calculation is short. Split V into W and a nondegenerate symplectic part with s planes. A split plane gives M₂(R) using two real anticommuting involutions, and an anisotropic plane gives H from two anticommuting square-minus-one generators. Different symplectic planes commute, giving tensor products. The identities H⊗H≅M₄(R) and H⊗C≅M₂(C) then show that the symplectic algebra is M_(2^s)(R) for even Arf and M_(2^(s−1))(H) for odd Arf. Their smallest nonzero real modules have ranks 2^s and 2^(s+1).

When q is zero on W, each central character block uses that same symplectic algebra. When q is nonzero on W, choose a central generator with square −1 complementary to W₀. Each block is now a complex module for the complexification M_(2^s)(C), of real rank at least 2^(s+1), irrespective of the original Arf type. All minimal block types exist; orthogonality follows by averaging an inner product over the finite lift group. Direct-sum the required distinct sign-character blocks to attain the lower bounds. Finally, when q|W≠0 and r≥1, the cost 2^(s+1)r is at least 2^s(r+1). For fixed s, compare 2^s(d−2s+1) to d+1: strict improvement occurs only for (s,d)=(1,2) and (2,4). The inequality for s≥3 already holds at d=2s and strengthens as d increases.

## Small controls and what the tensor forgets

At d=2 a split square pattern fits in rank two (use the two real Pauli involutions). The anisotropic pattern needs real rank four (quaternionic multiplication). At d=4 two split planes give rank four, while retaining one anisotropic plane gives rank eight. These different ranks occur with exactly the same marked commutator. The conjugation action on the comparison tensor can hide this distinction if the input exposes only the commutator but not the square of each transported lift.

This complements [the shared-commutator scalar chart count](tournament_cube_common_commutator_cover_and_tensor_loss_20261215.md): increasing the number of scalar charts is not the same trade as increasing one common real fiber. The [archived Chan–Pak mixed seam](https://github.com/eliottcassidy2000/math/blob/75cde8fb2a9c1b1b8d533ee638e2c3e0b7396caa/research/chan-pak-mixed-seven-orbit-prime-gap.md) likewise warns that agreement on individual blocks need not fix the seam; here the missing mark is the quadratic refinement. As in [Deninger's return-map discussion](https://arxiv.org/abs/2301.11643), the return on coarse labels and the lift on an internal carrier are distinct hypotheses. This does not identify any corresponding real module in the released absolute-shtuka gate.

# Norm read for tournament Frobenius seams on unramified coefficient rings

**Proved local model**, not an absolute shtuka. The [MIT source audit](https://math.mit.edu/~drew/alpoge-anon-claude/) checks published targets, not this reconstructed definition. The [decoded base-change gate](https://github.com/eliottcassidy2000/absolute-shtuka/blob/main/notes/decoded-base-change-frobenius-completion.md) gives a cyclic coefficient action at one prime. The [saturated tournament trace bank](https://github.com/eliottcassidy2000/math/blob/ae0d58b49f207751effc3997adcf3026ff04e11c/research/absolute_shtuka_tournament_trace_reconstruction_scalar_hexagon_20261215.md) motivates comparing its lifts rather than only their induced adjoint actions. This note supplies an exact reconstruction read for an **unramified finite coefficient chart**. It does not identify the fixed objects of the release's measured completion, descend across distinct arithmetic places, or estimate the norm of global sections.

## The pair: one norm, at all digits

Let R be the integer ring of a finite unramified extension of Q_p, τ its residue Frobenius, and R_n=R/p^n. Take two invertible semilinear arms F and G on R^r, with coefficient actions σ=τ^a and η=τ^b. If their actions on the full matrix algebra commute, then F G=κ G F for a unique scalar unit κ. Let θ generate the group spanned by σ and η, and put S=R^θ. The exact obstruction to making F and G commute by unit rescaling is
    N_(R/S)(κ) ∈ S×.
It must equal 1, and this suffices. The same criterion holds in every R_n, using reduction of the same norm.

Proof: changing the lifts to uF and vG changes κ by (u/η(u))(σ(v)/v). The product of the two ratio subgroups equals the θ-ratio subgroup. Indeed σ and η are powers of θ, so each ratio telescopes in θ; conversely θ is a word in σ and η, and u/(αβ)(u)=(u/α(u))α(u/β(u)). All these subgroups are stable under the commuting coefficient actions. On integral units the θ-ratio subgroup is the norm-one subgroup, by field Hilbert 90 followed by division by a power of the fixed uniformizer p. One can also prove it purely at finite precision: residue norm is onto; on consecutive principal unit quotients its linearization is field trace, onto by separability. Hence the norm R_n×→S_n× is onto. The fixed units of θ in R_n× are exactly S_n×, seen digit by digit in unramified Teichmüller expansion. Counting shows that the θ-ratio image and norm kernel have the same cardinality, and containment is automatic. These arguments include residue characteristic dividing the extension degree. Full-tower solutions exist exactly when the norms are 1 at all digits, by compactness of the unit groups.

Taking determinants of the equality of semilinear arms shows N(κ)^r=1, since the determinant of the left-to-right discrepancy is a product of the same unit ratios times κ^r. Thus the residual obstruction in rank two over an odd-p integral chart is only a sign. The argument does not allow throwing that sign away.

## Several arms: diagonalize the action on the source marks, not the matrices

Given m marked arms with commuting adjoint actions and coefficient actions in the same cyclic group, use a unimodular change of basis in the free group of commuting **adjoint** labels Z^m so that only the first basis label has possibly nontrivial coefficient action θ. Concretely apply the integer Euclidean algorithm to the row of exponents of τ, including the all-zero case separately. Products and inverse words in the original arms give chosen lifts for the new labels. Passing back to the old labels is possible with the inverse integer basis change once lifts commute.

Let F_0 be the active lift and G_1,…,G_(m−1) be the inactive, linear ones. Exact conditions on these lifted marks are:
1. Every inactive pair has scalar commutator 1. No scalar rescaling changes an inactive–inactive commutator.
2. For each active–inactive pair the norm of its commutator to S is 1.

Necessity follows from the pair result. For sufficiency keep F_0 fixed and choose each u_j independently from θ(u_j)/u_j=κ_(0j)^−1; inactive commutation is unchanged. This strictly lifts the commuting Z^m adjoint system, not an arbitrary finite group with more relations. If the active adjoint has the additional relation α_0^d=1 with d=ord(θ), then F_0^d is a scalar fixed by θ. One can also impose F_0^d=1 by a scalar change of F_0, because the unramified norm is onto. It does not change active–inactive commutators once the others are linear. Analogous order relations on inactive generators need separate power tests.

## One explicit distinction: unpolarized gluing can erase a sign that oriented gluing cannot

Over Z_5 take i²=−1 with i≡2 mod 5 and constant matrices X=[[0,−1],[1,0]], Z=diag(i,−i). In an unramified extension take F=Xτ and G=Z. They have determinant one in the chosen semilinear frames and F G=−G F.

- In an **odd** unramified degree the norm of −1 is −1. The commuting adjoint data cannot lift to strictly commuting arms even with arbitrary unit rescaling.
- In an **even** unramified degree the norm is +1. In degree two, write R=Z_5[√2], with τ(√2)=−√2. Rescale G by √2 and the arms commute. But the determinant of the rescaled G is 2, not 1. If both original determinant-one frames must remain determinant one, the allowed scalars satisfy u²=1 and hence are ±1. These have trivial coefficient twist, even at every odd-prime digit. No allowed rescaling removes the sign.

Thus the same projective tournament transcript can pass ordinary unramified transport and fail polarized transport. This is a real boundary in the candidate's reconstruction specification. More places or more digits of the same adjoint read cannot fix a rule that discards the determinant mark.

## Three archive draws

- [Fixed-coordinate Jacobian separation](https://github.com/eliottcassidy2000/math/commit/dbc7c91a4d66a49528d53856b0b4b0afaaf8cc8b): a marked coordinate may be identical while different integral presentations remain. Here an adjoint action is such a coordinate.
- [Pollock–Lonely Runner singular-series transfer](https://github.com/eliottcassidy2000/math/commit/30e345e2e0ffd69fbe6a1e02b4ef4265e5e9cbaa): the relation lattice, not independent marginal phases, controls the surviving expression. Here the integer exponent row selects the active cyclic direction.
- [Palindromic Mersenne tournament ports](https://github.com/eliottcassidy2000/math/commit/21af167c9f842403565ae095a4c6b3e3cbc7a7da): preserving named ports through the recursion makes the inverse honest. In this chart the determinant is a named port, not a property inferred from an unmarked norm.

[Exact odd-prime finite replay](https://github.com/eliottcassidy2000/absolute-shtuka/blob/main/replay/semilinear_norm_seam_20261215.js) tests the unit kernel, the norm image, and the explicit two lifted matrices at successive precisions.

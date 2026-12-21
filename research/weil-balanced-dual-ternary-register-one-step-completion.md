# A genuine dual-leg twist that does not delay completion

The [one-sided ternary register](https://github.com/eliottcassidy2000/math/blob/ab645d73fb49ac2e95f0ca96c46ee6754c0240f7/research/weil-ternary-tournament-first-complete-ninth-rung.md) excludes inverse-transpose by marking one natural leg. The [general matrix-register criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/225db232baae4a4073513dc8aed969d300b6dd52/concepts/marked-path-jet-comparison/cocycle-asymmetry-completes-matrix-register.md) explains the nonsplit cocycle module. Here we add a second, dual bank of the **same** size. In this different family inverse-transpose really lifts, but is already inner at the next rung.

Let L=GL₃(F₂), with natural module U and dual U*. Let T₊ and T₋ be independent copies of F₂³. Define
```
A = ((U⊗T₊) ⊕ (U*⊗T₋)) ⋊ L.
```
The order of A is 44,040,192. Its first ordinary automorphism group has order **159,102,768,513,024** and is complete. This is a balanced dual-register variant, not the ordinary tower of the original nine-vertex graph.

## First automorphism group

Put D₊=Z¹(L,U), D₋=Z¹(L,U*), each of dimension four, with the coefficient-and-argument action. The [exact natural cocycle calculation](https://github.com/eliottcassidy2000/math/blob/ab645d73fb49ac2e95f0ca96c46ee6754c0240f7/research/weil-ternary-tournament-first-complete-ninth-rung.md#reproducible-six-variable-check) gives the first dimension; inverse-transpose transports it to the second. These are nonsplit extensions of the trivial module by U and U*, respectively. Write B₊=GL(T₊), B₋=GL(T₋), S=L×B₊×B₋. After identifying coordinates in T₊ and T₋, let j be the involution that acts by inverse-transpose on L and exchanges the two B factors.

The core of A is its elementary abelian O₂, since L is simple. A quotient automorphism is inner or inner composed with inverse-transpose, by [the finite-group ATLAS](https://brauer.maths.qmul.ac.uk/Atlas/lin/L27/). The latter lifts using the exchange of the natural and dual coordinate banks, and its lift is an involution. The module basis changes over L are B₊×B₋ because the two simple modules are inequivalent. The kernel of restriction to the module and quotient gives precisely the additive derivations. Thus
```
Aut(A)=E ⋊ F,   E=(D₊⊗T₊)⊕(D₋⊗T₋),   F=S⋊⟨j⟩.
```
Here the two outer banks exchange under j using transport of cocycles. This proves the order 2²⁴·2·168³. The initial group is centerless by the absence of invariant vectors, and is not complete since the nontrivial quotient automorphism lifts.

## Why the twist is terminal

O₂(F)=1: any normal 2-subgroup centralizes S because S is a normal product of simple groups of trivial O₂, and C_F(S)=1 (the coset of j permutes the two bank factors). Hence E is characteristic in Aut(A). Also S=F' is characteristic in F, and an automorphism of F is determined by restriction to S, again because its centralizer is trivial.

An automorphism of F lifting to E⋊F must preserve the S-module after twisting. Its two doubly nontrivial simple composition factors are U⊗T₊, supported on {L,B₊}, and U*⊗T₋, supported on {L,B₋}; its remaining two simple factors have support {B₊} and {B₋}, respectively. Thus L stays put. If the two bank factors stay put, inverse-transpose on L would exchange U and U* incorrectly, so is excluded. If the banks swap, inverse-transpose on L is required. No inverse-transpose on either bank factor is permitted: the singly supported factors are the natural modules T₊,T₋, and not their duals. After adjusting by an element of S, the only two possible actions on S are therefore the identity and conjugation by j. Both are inner in F, and uniqueness of restriction shows no other quotient automorphisms lift.

The commuting algebra End_S(E) is two independent scalar maps, one on each summand. Indeed cross maps vanish because the source has an active bank factor trivial on the target, and End_L(D₊), End_L(D₋) are F₂ by nonsplitting. Commuting with j equates the two scalars. Finally H¹(S,E)=0 by the same restriction calculation as for the one-sided terminal register: for each summand the class on L must be invariant under its active bank group, and after killing that class the remaining cocycle values would have to be L-fixed. Both spaces of invariants vanish. Restricting from F to S, any remaining cocycle after an inner correction has values in E^S=0. Thus every automorphism is inner. The center is trivial because F is centerless (it has trivial centralizer of S) and E^F=0.

The relevant comparison is between a plain bank swap, a plain duality, and their joint involution. The first two fail; the joint one survives and is absorbed by conjugation. That gives a concrete twisted counterpart to [the square-versus-rectangle swap law](https://github.com/eliottcassidy2000/math/blob/dbc16d681e7ad833f2077c393e53d1639c298180/research/lagrange-binary-matrix-register-tower-square-swap-law.md). In [the characteristic-two exterior repair](https://github.com/eliottcassidy2000/math/blob/bcfe2fd6f01a1fba890637c05337c94a9fb11c0f/research/weil-tournament-branch-holonomy-dyadic-exterior-repair.md), too, a discarded structural mark changes which comparison can be made. And the [seventh-rung quotient twists](https://github.com/eliottcassidy2000/math/blob/6af188bef3be5e6f6f557667338515ce9eea47f9/research/weil-ternary-wreath-sixth-ordinary-aut-rung.md#a-seventh-rung-obstruction-two-central-lines-split-off-again) show why one must check whether the new twist is a central direct factor or instead an actual conjugation.

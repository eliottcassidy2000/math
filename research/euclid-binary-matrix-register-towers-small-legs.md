# Finish the one- and two-dimensional edges of the binary matrix-tower law

Let E(d,m)=(F₂^d⊗F₂^m)⋊GL_d(F₂), where only the first leg acts. Count E(d,m) as rung zero. [Lagrange](lagrange-binary-matrix-register-tower-square-swap-law.md) settles d,m≥3. Together with the boundary calculation here the complete table is:

* Rung **zero** if m=1 and d=2 or d≥4.
* Rung **two** if d=1 and m≥3, or if d=m=2 or d=m≥4.
* Rung **one** in all remaining cases, including d=m=1 and d=m=3.

In particular the 2×2 square behaves like the larger square registers, not like the exceptional 3×3 one, even though its quotient legs are solvable.

## First step at the small legs

For d=1 the seed is C₂^m. Its automorphism group is GL_m(F₂), complete for m=1,2 (trivial and S₃), and noncomplete for m≥3 by the genuine inverse-transpose automorphism (natural and dual are inequivalent). For a nonabelian simple group G, Aut(G) is complete: Inn(G) is the unique minimal normal subgroup in Aut(G), since any other normal subgroup commutes with Inn(G) and its centralizer is trivial. Every automorphism is therefore determined by its restriction to Inn(G), and every such restriction is realized by conjugation inside Aut(G). Apply this to GL_m(2), m≥3.

For d=2 the acting group is S₃ and its natural module V₂ has no fixed vector under the normal C₃. A crossed homomorphism on C₃ is principal by averaging (odd order); after subtracting that principal map, all values on S₃ are in V₂^(C₃)=0. Thus there is no extra cocycle coordinate at d=2. Its natural coefficient endomorphisms are scalar and every automorphism of S₃ is inner. This gives the same first-step formula as in the higher-dimensional proof, with Z₂=V₂. In either mixed case with one leg two and the other at least three, the two quotient factors cannot swap: the nonabelian simple factor is the terminal derived subgroup and S₃ its centralizer. On the simple factor a lift preserves the natural representation by the multiplicity argument (or the nonsplit Z₃ on the first leg preserves its unique proper simple submodule). Therefore liftable quotient symmetries are inner. Both additive leg modules have zero fixed space, scalar equivariant endomorphisms, and the same restriction-to-one-leg argument as in Lagrange's proof kills the product H¹. The first rung is complete; a nontrivial multiplicity change makes the seed noncomplete.

For m=1 and d=2 or d≥4, the first-step formula has no multiplicity factor and no extra cocycle, so the original centerless group is already complete. For d=3,m=1 the extra cocycle does give one strict step; completeness of the next group is the single-copy case of [Erdős's calculation](erdos-ternary-terminal-register-all-multiplicities.md).

## The solvable 2×2 swap and its terminal normalizer

The order-96 seed at d=m=2 has first group F₂⁴⋊(S₃×S₃), of order 576. Its two tensor factors really do interchange, and each S₃ has no outer automorphisms. The 2-core is the module and its commuting algebra is scalar. The product cocycles are principal by the restriction argument, so the next group is exactly F₂⁴⋊(S₃ wr C₂), of order 1152.

Let P=C₃² in the order-72 linear group K=S₃ wr C₂. P is the unique Sylow 3-subgroup. Over F₄ its four weights on the tensor module are (±1,±1), with Frobenius negating both entries. They form two distinct two-dimensional irreducibles over F₂, with different kernels (the two diagonal C₃ lines in P). Therefore a normalizer of P in GL₄(F₂) must permute these two irreducible summands and has order at most |GL₂(F₂)|²·2=72. Since K already has that order, it is the full normalizer of P and hence self-normalizing. Moreover C_K(P)=P: on each irreducible the centralizer is the order-three multiplicative group of F₄. A normal 2-subgroup of K commutes with P, so is trivial. The module of the group at rung two is thus its characteristic 2-core. Quotient and module automorphisms are inner by the normalizer test. Crossed homomorphisms are principal by averaging on P and then using zero P-fixed vectors. The quotient is centerless by the nontrivial action of each S₃ involution on its C₃, and the additive invariants vanish. This proves actual completeness at the second rung, not just a repeated group order.

# The integral Hurwitz stabilizer reaches its first complete ordinary Aut rung at five

Ordered session 103. [Pinned heading only](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000103-o2h-constant-loss/README.md). Independent group theory.

Session 102 established G_1=C₂×H and G_2=C₂²×H for the integral order-2880 Hurwitz stabilizer G, H=S₄×S₅ complete. We now compute the entire ordinary automorphism tower.

Let V=F₂²⊗F₂² as an additive group of order16. Put L₀=S₃ acting on the first tensor factor, L₁=S₃×S₃ acting on both, and L₂=(S₃×S₃)⋊C₂ with the last involution swapping factors. The complete tower is:

| rung | group | order |
|---:|---|---:|
|0| integral Hurwitz stabilizer |2880|
|1| C₂×H |5760|
|2| C₂²×H |11520|
|3| (V⋊L₀)×H |276480|
|4| (V⋊L₁)×H |1658880|
|5| (V⋊L₂)×H |3317760|

Rung five is complete, so all subsequent ordinary automorphism groups are isomorphic to it. The binary stabilizer from 102 stabilized at rung one.

## Central-twist rung

For C₂²×H, the center is characteristic. Automorphisms consist of GL₂(2) on the center, Aut(H)=H on the quotient, and arbitrary central twists Hom(H,C₂²). Since H_ab=C₂², that twist group is the additive space of 2×2 binary matrices, V. Inner automorphisms of H act trivially on it. GL₂(2)=S₃ acts on the first tensor factor, giving G₃ exactly.

## Automorphisms of the semidirect factors

Each L_i acts faithfully on V, has O₂(L_i)=1 and has a normal odd-order subgroup E with V^E=0: choose C₃ for L₀, C₃² for L₁,L₂. In L₂, any normal 2-subgroup intersects L₁ trivially and would centralize L₁; an element outside L₁ swaps its factors and cannot centralize it. Thus O₂(L₂)=1 as well.

V is therefore O₂(V⋊L_i), characteristic. A group automorphism induces a linear map on V normalizing L_i and the corresponding conjugation on its faithful quotient. The remaining ambiguity is a crossed homomorphism L_i→V. Every such cocycle is a coboundary: restrict to odd-order E and average to remove the restriction (|E| invertible in F₂); then a cocycle zero on normal E has all its values in V^E=0. Consequently

Aut(V⋊L_i)=V⋊N_GL(V)(L_i).

Here translations are exactly the coboundary automorphisms; V has no quotient-fixed vectors, so no redundant kernel.

* L₀: all its automorphisms are inner. Its linear centralizer is GL₂(2) on the multiplicity (second) factor, since the first natural module generates M₂(F₂) as an algebra. Thus normalizer is L₁.
* L₁ and L₂: E=C₃² is characteristic, the unique Sylow-3 subgroup. Over F₄, V has the four weight characters (±1,±1) in the character plane E*≅F₃². Frobenius pairs them into two distinct orbits, so GL(V)-centralizer of E is F₄^*×F₄^*=E. Any normalizer of E induces an automorphism of E preserving the four weights. Its complement among the eight nonzero weights is the union of the two coordinate axes minus zero; preserving it forces a monomial 2×2 F₃ matrix, eight possibilities. Hence the normalizer of E has order at most 9·8=72, attained by L₂. Since L₂ normalizes L₁, their respective normalizers are both exactly L₂.

Thus the three semidirect automorphism rungs follow, and the last is complete (centerless by faithful action and no V-invariants).

## Why no factor mixing with H changes the tower

All semidirect factors above are centerless and directly indecomposable. For L₀, a hypothetical direct factor decomposition projects to commuting normal factors of centerless indecomposable S₃; one factor must map trivially and lie in V, where commuting with the other quotient forces it into V^L₀=0. For L₁,L₂ the module V is irreducible: both natural actions generate their full 2×2 matrix algebras, and their tensor generates M₄(F₂). Any direct decomposition must put the characteristic elementary abelian O₂=V in one factor (its intersections with the factors are invariant submodules, splitting it as their product). The other factor centralizes V and projects trivially by faithfulness, hence is trivial. In a centerless product of directly indecomposable groups, automorphisms permute isomorphic factors: projecting the images of factors to a target gives commuting normal subgroups whose product is the whole target, intersections central, hence only one nontrivial image. Here orders 96,576,1152 differ from S₄,S₅. So H simply persists as claimed.

## Connections

The peer's geometric A₉ 5+4 partition and integral Hurwitz central double-cover give two exact starts. The binary 1440 checksum resolves in one step, but the integral spin lift creates a longer cascade: two independent sign characters grow a binary 2×2 tensor, whose complete normalizer is the three-strand swap group. This is a literal ordinary-Aut recursion linking the 3→5 tetrahedral/icosahedral transition, prior 2/6 symmetric-group exceptions, and the 24/1152 solid-symmetry integer shelf (1152 here is a centerless tensor affine group, not the Weyl F₄ group). It provides a concrete bounded five-rung example for the user's Collatz/automorphism-tower programme, not an encoding of halting or a claim about arbitrary towers.

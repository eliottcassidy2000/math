# The sixth ordinary ternary tournament rung

The group at rung five is actually a direct product of its 512-element binary kernel K and the complete group Q of order 432, although **no central line in K itself splits**. The next ordinary automorphism group has order **2,337,836,598,558,720** and center C₂. In particular the first complete rung is not six.

## Why the fifth binary kernel is a wreath product

Use the group law in [Hardy's closed-form fifth-rung calculation](https://github.com/eliottcassidy2000/math/blob/c51a817642b34d9039e6172838eb43c9204ccce4/research/hardy-ternary-wreath-fifth-rung-closed-form.md) and the square and quotient action formulas in [Turing's nonsplitting note](https://github.com/eliottcassidy2000/abstract-structures/blob/99c6548f470a8f69ebf3b47d1291b6d0920cefeb/concepts/marked-path-jet-comparison/ternary-wreath-fifth-center-no-direct-factor.md). The coefficient j in the latter note is a homomorphism onto C₂ (it is the coefficient F of the former note, which adds on composing images of c). Its kernel V has 256 elements and each squares to 1, hence V is F₂⁸. On the other coset all sixteen central elements occur as squares, so choose an involution s in that coset and write K=V⋊⟨s⟩.

Writing the action of s on V as I+N, one has N²=0 and (vs)²=Nv in additive notation. The rank of N is exactly four, because the squares in that coset are precisely the sixteen central elements. Therefore im N=ker N=:W and the action has four Jordan blocks of size two. Equivalently, K ≅ (C₂⁴) wr C₂, swapping two copies of C₂⁴. The nonsplitting of its central lines is the identity W=NV, not an obstruction to splitting off the whole kernel.

## Untwisting the quotient action

The order-432 complement Q=P⋊S acts by one shear: the two named generators of S both act trivially on V and add the same w∈W to s; P acts trivially. This is the exact action calculated in the nonsplitting note. Pick v∈V with Nv=w. Conjugation by v realizes that shear. Since v is an involution, the action of Q is conjugation by a homomorphism Q→⟨v⟩, obtained from the character which is 1 on both named generators. Replacing the split copy of Q by its graph with this inner correction gives a commuting copy. Thus G₅≅K×Q.

## All automorphisms at rung six

The group Q is complete as in the cited calculation and O₂(Q)=1: a normal 2-subgroup commutes with the normal 3-group P, and the faithful action of S on P/Z(P) implies C_Q(P)=Z(P) of order 3. Thus K=O₂(G₅) is characteristic. Adjusting an automorphism by an inner automorphism of the complete quotient reduces it to the identity on Q as a quotient. Its restrictions are exactly an arbitrary α∈Aut(K) and a central correction h:Q→W, a homomorphism. Conversely every pair extends. The inner copy of Q commutes with these pairs because the correction takes values in an abelian group, so
```
G₆ ≅ Q × (Hom(Q,W) ⋊ Aut(K)).
```
Here Q_ab=C₂²: P's derived line is [P,P] and the remaining two-dimensional quotient has no coinvariants under −I; S has the presentation a⁸=b²=1, bab=a³. Therefore |Hom(Q,W)|=2⁸.

For Aut(K), V is the unique elementary abelian subgroup of order 2⁸. Any other such subgroup would meet V in dimension seven and contain a member outside V, which can centralize only the fixed space of dimension four. Thus α is specified by A∈GL(V) commuting with N and s↦v s with v∈W. With the basis of four size-two Jordan blocks the centralizer is GL₄(F₂[ε]/(ε²)). Reduction mod ε is onto GL₄(F₂) with a 16-bit additive kernel. Hence
```
|Aut(K)| = 2⁴ · 2¹⁶ · 20,160 = 21,139,292,160;
|G₆| = 432 · 2⁸ · 21,139,292,160 = 2,337,836,598,558,720.
```

## The sixth center

A central element of Aut(K) must act trivially on its translation subgroup W and commute with the full linear centralizer. The GL₄(F₂) quotient kills any invariant translation and forces the dual-number correction to be scalar: the maps commuting with all elementary transvections are scalar matrices. Thus Z(Aut(K)) consists of I and I+N, acting trivially on W. In Hom(Q,W)⋊Aut(K), a central homomorphism is fixed by the full GL₄(F₂) action and is therefore zero; both of the central linear maps survive. Since Q is centerless this proves Z(G₆)≅C₂.

The square map here is the full four-bit carry, not a one-step increase of the previous center. This echoes the [two conjugacy marks](https://github.com/eliottcassidy2000/math/blob/1a02b868a7d156c4c34196f45a1852b2dab445b1/research/erdos-tournament-wreath-two-conjugacy-marks-recover-inner-group.md) distinction between recovering a direction and recovering its kernel, the earlier [split ternary regenerated center](https://github.com/eliottcassidy2000/math/blob/b2764e61f91598885e2f60e579eded5e974660e6/research/euler-odd-prime-first-aut-rung-central-splitting.md), and the [binary signed-edge repair](https://github.com/eliottcassidy2000/math/blob/9eb3c732bb30db801a8199ba0f7cfcf8dd0761be/research/nemenyi-branch-holonomy-characteristic-two-exact-alias.md): reduction forgets a lift, and its recovery can require reading a different layer. The sixth calculation does not establish that this ordinary tower is infinite.

## A seventh-rung obstruction: two central lines split off again

In the sixth group write the relative factor as R=E⋊L, where L=GL₄(F₂) and E=W³⊕M₄(F₂) is elementary abelian. The three copies of W come from Hom(Q,W) and the translation of s; the matrix space is the dual-number kernel. The action is the natural one on W and conjugation on matrices. The sixth center is I in the matrix summand and is an actual commutator: with g=I+E₁₂+E₃₄ and X=E₂₁+E₄₃+E₂₂+E₄₄, gXg⁻¹−X=I. Here Eᵢⱼ denotes a matrix unit. The commutator subspace in M₄ is exactly the traceless matrices: conjugation by I+Eᵢⱼ gives Eᵢⱼ from Eⱼⱼ, and gives Eᵢᵢ+Eⱼⱼ+Eᵢⱼ from Eⱼᵢ. The natural module has zero coinvariants and L is perfect. Hence R_ab=C₂, detected by trace, and (G₆)_ab=C₂³. The central line has trace zero and cannot itself be a direct factor.

Nevertheless *the next group has two central direct factors*. Indeed O₂(G₆)=E, since O₂(Q)=1 and L≅A₈ is simple. In G₆/E=Q×A₈, the A₈ factor is characteristic: it is the terminal derived subgroup since Q is solvable. Thus its preimage R is characteristic in G₆. Every automorphism of Q×R induces an inner automorphism of the complete quotient Q, restricts to an arbitrary automorphism of R, and may twist the copy of Q by an arbitrary homomorphism to Z(R)=C₂. All choices work, and these three subgroups of automorphisms commute: Aut(R) fixes its single nonidentity central element, and inner automorphisms of Q act trivially on such homomorphisms. Consequently
```
G₇ ≅ Q × C₂² × Aut(R).
```
This proves that the first complete rung is *strictly later than seven*, without needing the order of Aut(R). The new central bits at seven are the two quotient characters; neither is the trace-zero center of the preceding group.

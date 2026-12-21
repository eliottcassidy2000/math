# The ternary wreath tower's fourth ordinary rung has order 6912

Starting with [the explicit third rung](https://github.com/eliottcassidy2000/math/blob/93184c313230f081005419e191bf9f51e9e3d0bf/research/gauss-ternary-wreath-second-third-ordinary-aut-rungs.md), write G₃=V⋊K with V=F₂², K=P⋊S, P the Heisenberg group of order 27 and S=⟨a,b : a⁸=b²=1, bab⁻¹=a³⟩. The action τ of K on V sends a to the nontrivial unipotent J, sends b to 1, and kills P. Then
```
G₄ = (Z¹(S,V) ⋊ ⟨J⟩) ⋊ K,
|G₄| = 6912,       Z(G₄) ≅ C₂².
```
The K action on Z¹ is usual change of argument and coefficient by conjugation; it commutes with the linear action of ⟨J⟩ on cocycle values.

**Why V is characteristic.** P is the unique Sylow 3-subgroup of G₃. Its centralizer is V×Z(P), since the complementary S action on P/Z(P) is faithful. Thus V is the unique Sylow 2-subgroup of that characteristic centralizer.

**The quotient K is complete.** Apply the preceding rung's normalizer lemma with L=S. It contains −I and a determinant-minus-one element, so C_P(S)=1. The order-eight cyclic subgroup of S is characteristic (elements in the other coset have order at most four). Its full normalizer in GL₂(F₃) is S: identify it with F₉× acting by multiplication. A linear conjugate of a generator that is another power of it must have the same pair of eigenvalues, hence sends the generator either to itself or its Frobenius conjugate. Its centralizer is F₉×. Thus S equals its own normalizer, giving Aut K=Inn K.

**All automorphisms of G₃.** The natural map Aut G₃→Aut K splits via conjugation by the copy of K in G₃, since K is complete. In the kernel, restriction to V lies in the centralizer of J in GL₂(F₂), which is ⟨J⟩. After undoing that restriction, precisely the maps k↦(d(k),k) remain, where d is a cocycle. As P has odd order, any such cocycle vanishes on P: the action there is trivial, so its restriction is a homomorphism to the elementary abelian 2-group V. Write u=d(a), v=d(b). The two order relations give no conditions in characteristic 2, and the conjugation relation gives (1+J)(u+v)=0. There are eight choices. Multiplying the kernel size 8·2 by |K|=432 gives 6912.

**Center.** The center maps trivially to the centerless K. Conjugation by k on a cocycle changes it by the coboundary evaluated at d(k), specifically (1−τ(s))d(k) at s. Thus the K-invariant cocycles are exactly those with values in the fixed line V^J, of which there are four. They also commute with ⟨J⟩. A nontrivial J coefficient cannot belong to the center: it acts nontrivially on the cocycle space (take u=v off the fixed line); conjugation by another cocycle cannot correct that, because the cocycles form an abelian subgroup. So the fourth-rung center is exactly C₂².

The full verified initial size ladder is 81, 324, 432, 1728, 6912. These are actual ordinary automorphism groups, not automorphisms required to respect the original tournament labels. The cocycle condition is the exact comparison at this rung; reading just the previous two-element center misses the new independent direction.

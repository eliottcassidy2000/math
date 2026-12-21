# Split ternary first-complete rungs at heights 8–14

Let p=3, e=1 in the minimal-field rotating model, with the seed counted as rung 0. Following the [corrected small-height table](https://github.com/eliottcassidy2000/math/blob/45a18891ebc8d994bd7792a3cdde2450c6e9861e/research/heraclitus-perfect-rotation-split-ternary-first-complete-rung-five.md), the next seven first complete rungs are:

| Height T | 8 | 9 | 10 | 11 | 12 | 13 | 14 |
|---|---:|---:|---:|---:|---:|---:|---:|
| First complete rung | 11 | 14 | 14 | 16 | 15 | 18 | 17 |

In particular heights 11 and 13 take *longer* to complete than heights 12 and 14. The live odd countdown still drops exactly one step at a time; the reversals are caused by whether the last binary shear is a square tensor and needs its extra flip.

## Natural cocycles in every rank d≥4

Let L=GL_d(2), V its natural module, and t_ij=1+E_ij. For a cocycle z write z_ij=z(t_ij). If l≠i, choose k distinct from i,j,l (possible for d≥4). The transvections t_ij and t_kl commute. The cocycle identity gives (z_ij)_l e_k=(z_kl)_j e_i, so (z_ij)_l=0. Thus z_ij=a_ij e_i. For three distinct i,j,k the relation (t_ij t_jk)^2=t_ik gives a_ik=a_jk: the corresponding lift in V⋊L has square translation part a_jk e_i. The scalars are therefore constant per column and form one principal cocycle. Because transvections generate, H¹(L,V)=0. This supplies the ranks 5 and 6 without a new Cayley enumeration.

## Exact update rules used for this table

Keep the fixed complete J with J_ab=C₂³ and write the central part as C₂^d×C_(3^r). Start at rung 3 with d=4, r=T−2. Let b be the binary character rank from the noncentral factors. At each step:

* Lower r by one until zero. Its automorphism group contributes a central C₂ precisely when r was positive.
* If d=1, the b shears are themselves central, so the new central rank is b plus that C₂ contribution. If d=0 or d≥3, the new central rank is just the odd-side contribution. In the latter case the new noncentral factor is B_(d,b)=(F₂^d⊗F₂^b)⋊GL_d(2).
* For d,b≥4, the next Aut of B_(d,b) gives the two independent general linear actions. If d≠b that group F_(d,b)=F_(b,d) is already complete; if d=b it still needs one more step to install the factor swap. The same unequal rule for (d,b)=(4,3) was established in the small-height table.
* If two already identical complete perfect factors F are present, the next step replaces the pair by F²⋊C₂. Its abelianization contributes one bit, **starting the following input step**, not the step that creates it. A lone copy beside an already merged pair cannot exchange with the pair.

For the tensor assertions: the one-axis linear normalizer is the two-axis tensor image, by the matrix algebra normalizer; the two-axis image allows a further flip only when the dimensions match, by its simple perfect factors and their generated matrix algebras. The normalizers have trivial normal 2-subgroup (centralizing their perfect linear factors forces a scalar, trivial over F₂). Thus translations are characteristic. There are no extra cocycles: for the two-axis linear group restrict to a factor with rank at least four and use the vanishing just proved; the invariant subspace there is zero. The square-flip group reduces to the same argument on its characteristic two-axis perfect subgroup. Distinct basis actions give the stated strict steps. The affine factors are directly indecomposable: for the one-axis group the simple quotient and faithful translations suffice; for the others the translation module is irreducible under the two axes. Wreath pairs of complete perfect factors are complete directly indecomposable by their faithful characteristic two-copy perfect residual.

For precisely T=8,…,14 the only repeated completed perfect types are F_(3,4) and F_(4,5), two at a time. While the center is nontrivial, arbitrary swapping of a pending pair does not act on the shear sources because the pending copies are perfect. Every already merged pair is complete, so its single binary character is fixed. The fixed J cannot mix with the other factors, by its distinct characteristic simple socle; the remaining tensor and wreath species in these rows are separated by their direct indecomposability and their simple-factor types, translation dimensions, or numbers of copies. No unsupported independence is presumed for larger banks.

For a short replay, by rung 8 all these inputs have beside J: the merged F_(3,4) pair, B_(4,3), a binary center of rank one and odd height T−7. Thereafter the final nontrivial operations are:

| T | Final operations controlling the stopping time |
|---|---|
| 8 | Last binary center creates B_(5,4), then its unequal two-axis completion |
| 9 | Last center creates B_(4,4), then two axes and flip |
| 10 | A second F_(4,5) arrives; its swap enters one step later |
| 11 | Swap of F_(4,5) happens alongside creation of B_(4,4); two axes and flip still follow |
| 12 | Swap of the pair happens alongside creation of B_(5,4); its completion leaves one singleton beside the distinct pair |
| 13 | The two older swaps raise the source rank to five; the last B_(5,5) needs two axes and flip |
| 14 | The same two old swaps, plus the odd-side bit in the preceding update, make the final B_(6,5) unequal; no flip |

All earlier rungs in the replay have a nonzero center, an incomplete one-axis or pre-flip tensor, or an outstanding exchange of a repeated perfect pair. These are first complete times, not only first centerless times. The finite range does not claim an all-height recurrence after higher wreath collisions.

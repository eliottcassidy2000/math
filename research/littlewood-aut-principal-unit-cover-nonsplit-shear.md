# A principal-unit cover keeps its shear coupled under the full next Aut

The [inversion decoupling theorem](euler-tower-affine-decoupling-general-abelian-cover.md) cannot be extended merely by asking for a cyclic multiplier cover. There is a family in which the kernel behind the next permutation readout is not a commuting direct factor. No selection of a subgroup at the output is needed.

Let p be odd, n≥k>s≥1, D=C_(p^k)=<x>, Q=C_(p^n)=<y>, and E=D ⋊ Q with yxy⁻¹=x^(1+p^s). The action has order p^(k−s), so K=<y^(p^(k−s))> is its kernel, central in E. Let H=E/K act affinely on D. For any complete nonabelian simple S form G=S^D ⋊ E through that action and put L=Hol(D). Then
```
Aut(G) ≅ S^D ⋊ [ (A ⋊ B) ⋊ L ],
A = Hom(D/p^s D,K) ≅ C_(p^s),
B = { η∈Aut(Q) : η ≡ 1 mod p^(k−s) } ≅ C_(p^(n−k+s)).
```
Only L acts on the coordinates of S^D. On A, an affine map with multiplier t acts by precomposition by t⁻¹; the translations commute with A, and L fixes B. B acts on A by postcomposition through its action on K. In particular the inversion multiplier in the output sends a shear to its inverse, so the full kernel A⋊B does **not** split off as a commuting factor compatible with the natural projection to S^D ⋊ L.

## Proof

S^D is the last nonzero derived group of G (E is solvable), hence characteristic. Its automorphism group is S^D⋊Sym(D), since S is complete. Remove an inner automorphism of S^D from any automorphism of G. The residual restrictions consist precisely of a permutation σ of the simple coordinates and α∈Aut(E) satisfying c_σ ρ=ρ α for the permutation action ρ. To see uniqueness, the restrictions on S^D force the conjugation action of every image of an element of E. Its E-component gives α, and once σ and α satisfy the equality there is no remaining inner twisting, because S^D has trivial center. Conversely a compatible pair acts on the semidirect product.

For every α∈Aut(E), take the Q-coordinate in the image of yxy⁻¹=x^(1+p^s). The Q-coordinate of α(x) is killed by p^s, hence is divisible by p^(n−s). Since n≥k it vanishes in Q/K. For a compatible pair, σ therefore sends the generator of the regular translation group to a translation; the order of its conjugate is still p^k. It follows that σ∈L. This argument applies to the full compatible group, not a selected affine subset.

Every σ∈L has a canonical lift: a translation lifts by conjugation by the matching element of D, and a multiplier t by x↦x^t, y↦y. These form an action of L; central translations in E may act trivially on E but still give the specified nontrivial σ. For σ=1, α(e)=e f(e) for a homomorphism f:E→K, using centrality of K. Such a map is invertible iff its restriction to K is invertible. The abelianization E_ab=(D/p^sD)×Q gives the two factors: independently shear with f|D∈A, and replace y by η(y) for a unit η≡1 mod p^(k−s). Every such unit is invertible on Q and on K. Conjugating these substitutions proves the action formulas. Finally, take an order-p shear in A. Inversion acts nontrivially on it. This action cannot be made inner in the kernel by choosing a different lift: order-p shears are central in A⋊B, since B acts by units ≡1 mod p.

## Nine-address check

For p=3, n=k=2, s=1, A=B=C3 and B acts trivially on A. On the nine addresses, H=C9⋊C3 has order 27. Its full permutation normalizer has order 162, but only the 54 affine permutations lift to the compatible group; each has nine lifts, so its order is 486. One explicit nonlift is the permutation with image list (0,1,5,3,4,8,6,7,2): it fixes the multiplier 4 and conjugates x to x y mod K. This conflicts with the Q-coordinate constraint on α(x). For a finite replay, enumerate permutations fixing 0, retaining those conjugating both generators into H; there are 18. Test the two generator images against the presentation x^9=y^9=1, yx=x^4 y, allowing all three lifts per image. Six permutations have 9 lifts each, twelve have zero. Translating the origin multiplies both permutation totals by nine. Thus the example also separates permutation normalizing, liftability and coupling.

## Scope

This proves a coupled ordinary Aut successor of a finite seed, and a nonliftable outer-permutation sector. It does not establish a reset, recurrence, a second coupled successor for this family, or a halting compiler. The concrete next test is to compute the full next compatible group after its quotient first enlarges to Hol(D), without assuming the prior shear is characteristic.

Adjacent read: [finite fixed-socle reduction](automorphism-tower-fixed-socle-terminal-marked-quotient-kernel-reduction.md). Unlike an external Recamán visit-bit readout, the shear in this construction is updated by the group successor itself.
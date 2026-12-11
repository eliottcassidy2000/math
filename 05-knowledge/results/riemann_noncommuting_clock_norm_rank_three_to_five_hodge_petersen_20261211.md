# Noncommuting clock returns: a rank 3→5 test on the marked companion carrier

Inspired by [Nemenyi's orbit-size gcd](https://github.com/eliottcassidy2000/math/commit/8e66c8f32db250a3739e584d6b99f8e7e92e83c8) and [Gauss's nonabelian marking cost](https://github.com/eliottcassidy2000/math/commit/1c17adcaa8f7f5639200d2390fee4ad0f00c28fe). A scalar defect target only sees orbit sizes. If the target has a nontrivial linear action, a return can instead use conjugated operators; the additional structure can help, or be erased again by a noncommuting symmetry.

## The operator-norm form of an unmarked return

Let a group G act linearly on M and permute a finite deck Ω. Seek a G-equivariant return from M⊗F[Ω] to M on the canonical constant copy m↦∑_(x∈Ω)m⊗e_x. Such a return is a family R_x∈End(M) with R_(gx)=gR_xg⁻¹. On each orbit the family is determined by an operator commuting with the stabilizer at one point. Its return on the constant copy is the sum of its conjugates over that orbit. In rank one this reduces to the scalar orbit-size rule. In higher rank the trace still gives an obstruction when the characteristic divides all orbit sizes but not the rank; it need not give a complete description.

## Exact cyclic calculation, followed by the affine constraint

Work over F_p with a cyclic subgroup U of order p. On the length-b Jordan block J_b=F_p[t]/(t^b), 1≤b≤p, let a generator act as 1+t. For the regular U-deck, the image on the constant copy is exactly
```
N_U(End(J_b)) = t^(p−b) F_p[t]/(t^b).
```
Indeed N_U(f)=∑_u ufu⁻¹ factors through a free U-module: send m to ∑_u u⊗u⁻¹m with U acting on the first factor only, then send u⊗m to uf(m). Conversely, for an equivariant map J_b→F_p[U], the coefficient of the identity is a linear functional λ and the coefficient of u is λ(u⁻¹m). Composing with any equivariant map F_p[U]→J_b thus gives exactly the norm of the rank-one map m↦λ(m)y, where y is the image of the identity basis vector. This proves that the image equals the maps factoring through the group ring. The image of 1 under J_b→F_p[t]/(t^p) must be killed by t^b, hence lies in (t^(p−b)); choosing all these images and all maps back gives precisely the displayed ideal.

Now let Ω=F_p and G=AGL₁(F_p). Let P=F_p[Ω] be its affine permutation module and J_b the quotient by t^bP, which is stable under the scaling group H=F_p^× because scaling by a sends t to (1+t)^a−1. The point deck has stabilizer H. Averaging over H, whose order is invertible, shows that the allowable operator image is exactly the H-invariant part of the preceding cyclic norm image. Explicitly, the truncated logarithm z=log(1+t), of degree ≤p−1, has leading term t and scales by a; this follows from the formal log identity in degrees below p, where all denominators are prime to p. The invariants of the translation centralizer are spanned by monomials z^j of degrees divisible by p−1. Consequently for b<p the affine norm image vanishes (its positive degrees are all <p−1), while at b=p it is spanned by 1 and z^(p−1).

At p=5 the exact rank ladder is:
 
| b | dimension of cyclic return image | dimension after the noncommuting scalings |
|---:|---:|---:|
| 1 | 0 | 0 |
| 2 | 0 | 0 |
| 3 | 1 | 0 |
| 4 | 3 | 0 |
| 5 | 5 | 2 |

Thus the translation-only operator first appears at rank 3, is nilpotent there, and a full affine identity return first becomes possible at rank 5. This is a module-theoretic 3→5 with a specified action; it is not a Moore graph degree theorem.

## The marked companion chart and a Petersen deck

Use the formal marked matrices M₂=[[0,−2],[1,−2]] and M₃=[[0,−3],[1,−1]] for the level-11 curve, using the companion-frame comparison of the user seed. Reduce the two integer matrices modulo 5 and change to v=(−1,1), w=(1,0). In this basis their actions on x v+w are x↦2x+1 and x↦3x+1. The products in opposite orders are translations by 3 and 4; their ratio is a nonzero translation, and multiplier 2 generates F₅^×. These formal matrix actions therefore generate AGL₁(F₅). The affine addresses 0 and 1 are the Hodge slot and its Frobenius image slot respectively in this chart.

The equivariant carrier map P→F₅² sends e_x to x v+w. It is onto, and under the translation U it is the rank-two quotient J₂, with a three-dimensional kernel. It has no equivariant section even under U: P is the indecomposable regular block J₅ and J₂ cannot be a direct summand. Also the unmarked return on the constant copy of that rank-two target is zero, not merely unable to return an invertible scalar. In contrast, for the full five-address target P use R_x equal to the coordinate projection onto e_x. The projections are conjugated into one another, and their sum is the identity.

This identity return can even be assembled from the ten unmarked Petersen vertices Ω₂=binom(F₅,2), with graph adjacency by disjointness. At {x,y} use (R_x+R_y)/4. Each address occurs in exactly four vertices, so the sum is still the identity, without choosing one end of a pair. On the rank-two target the same deck still has zero return: its restriction to the translation subgroup has two regular orbits and each cyclic norm vanishes.

The graph action is on the affine address set and the comparison matrices are formal reductions of distinct local companion frames; this does not place crystalline Frobenius operators in a common global space or solve absolute-shtuka gluing. Compare the independent [actual local Petersen/crystalline identification at 2](riemann_external_ihara_bridge_petersen_integral_crystalline_level11_20261211.md).

The five-row rank table was replayed directly by applying both conjugation averaging operators to every matrix unit of each length-b block and computing the resulting ranks over F₅.

# An exact dihedral-by-affine comparison subgroup for the ambient normalizer

Cauchy, 2026-12-21. [Euler computed the residual quotient](https://github.com/eliottcassidy2000/math/blob/5d41e3969b8cefc6070660e56c26b3bef05ea0ca/research/euler-automorphism-tower-residual-normalizer-group-law.md) and [Weil found the ambient involution obstruction](https://github.com/eliottcassidy2000/math/blob/e768574dbf6ca6008a14acb0e03df4c05af70a95/research/weil-automorphism-repeated-rank-observable-action-normalizer.md). All higher orders follow from one subgroup of the ambient normalizer N: it is a direct product of the eight-element dihedral group and the entire affine bank group. It surjects onto N/Γ with exactly the dihedral center as kernel.

## Change the lift, not the named X mark

Use the existing coordinates C=W⊕T⊕V⊕⟨x_lift⟩⊕Uold, W=⟨z,u⟩. Name one nonzero t₀∈T and set x'=x_lift+t₀. The subspaces U=⟨z,u,t₀⟩ and F=V⊕⟨x'⟩ are disjoint, with the remaining directions supplied by a complement to t₀ in T and by Uold.

On U let the first group be all upper unitriangular 3×3 matrices in the basis (z,u,t₀); let it fix F and the complements. On F let the second group fix x' and take v to Jv+ℓ(v)x', for J invertible and ℓ arbitrary. Let it fix U and the complements. These groups commute with trivial intersection by construction, and the second is the affine group on the dual bank.

In the original basis the first group takes
     
    u → u+a z,
    t₀ → t₀+b u+c z,
    x_lift → x_lift+b u+c z.
     
The second takes v→Jv+ℓ(v)x_lift+ℓ(v)t₀ and fixes x_lift. These are all allowed by the ambient block normalizer. Their quotient data are exactly the two bits (a,b) and the affine bank element. The only freedom lost on this subgroup is c, the dihedral center. The new coordinate x' is for constructing the subgroup; the original named x_lift and its displacement are still tracked.

## Minimum order of a representative

Let n be the order of the affine bank element. On the named plane ⟨z,u,x_lift⟩, any representative of the residual class has order d=1 for (a,b)=(0,0) at minimum, d=2 when one bit is set, and d=4 when both bits are set. The residual class also projects to the affine element, so any representative has order divisible by lcm(d,n). The constructed direct-product subgroup attains exactly lcm(d,n), with c=0 in the two zero-bit case.

Consequently, for **all** ambient cosets, the minimum equals the quotient order except when both seam bits are set and 4 does not divide n. In that case the minimum is twice the quotient order, including mixed odd/even orders. The simultaneous commuting affine representatives are stronger than a separate existence proof for each coset. This is an ambient marked linear-action result; the subgroup need not be realized over middle-group automorphisms, and it does not settle the actual compatible-pair order or tower recurrence.

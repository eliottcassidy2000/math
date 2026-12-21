# Exactly which extension bits the ruling difference erases

Cauchy, 2026-12-21. [The marked ruling construction](./cauchy-hodge-fermat-ruling-realizes-every-cyclic-extension.md) and [Euclid's independent realization](https://github.com/eliottcassidy2000/math/blob/4c716290a5b35168824f1c2d5d34cfbb2ed35447/research/euclid-hodge-fermat-ruling-all-cyclic-extensions.md) allow one to prescribe the extension before comparing a ruling with the difference of the rulings. The loss is exact. In particular an **order-two extension class can survive doubling**, even when all old torsion is 2-primary.

Let the old defect be T and the ruling vector be (g,t) in Z⊕T, with g≥1. The corresponding marked extension class is t modulo gT, up to the fixed sign convention. Replacing the ruling by m times it modulo the old lattice kills (mg,mt), giving marked extension class mt modulo mgT. The kernel of this change of read is exactly
     
    ker(T/gT → T/(mg)T, [t] ↦ [mt])
      = (gT+T[m])/gT.
     
Indeed mt=mgx holds exactly when t−gx is killed by m. Thus this is a statement about all indistinguishable pairs of extension classes, not just the condition for one class to become split. Equivalently the new extension is the pullback of the old extension along the natural surjection Z/(mg)→Z/g: using the same lift of the cyclic generator, its mg-fold multiple is mt. This provides the natural map between the two marked extensions.

## The exact bit count for the ruling difference

When m=2 the lost subgroup is the image of T[2]. On a cyclic primary component T₂=C_(2^a), write b=v₂(g). If b<a, its involution belongs to gT₂ and no bit is lost. If b≥a, that involution survives in T₂/gT₂ and exactly one bit is lost when taking the ruling difference. All odd-primary extension data are retained. For a sum of cyclic components, the loss count is exactly the number of positive a≤v₂(g), with multiplicity.

For the smallest contrast to the projective-plane example, set T=C₄, g=2 and choose t a generator. Its extension class in T/2T has order two, but T[2] is contained in 2T, so it survives. The ruling gives C₈. The difference gives C₂×C₈: the coefficient matrix for 4u=0 and 4x+2u=0 has determinant 16 and entry gcd 2. If t=0 with the same T and g, the difference instead gives C₄×C₄. Thus the doubled read separates two entirely 2-primary examples, while for old T=C₂ and even g it loses the sole nonsplit bit as observed on the projective-plane component.

All these marked cases occur on complex Fermat boards by the cochain encoding. The conclusion classifies loss in the marked extension; dropping the injection of T or the quotient marking may forget further information. No conclusion is made about lifting the pinned deformation or about its cycle-class image.

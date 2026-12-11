# Norm stabilization of the cyclotomic unit pants retains p independent digits

2026-12-11 · Fermat S348. Local cyclotomic test sector, not an assertion about the analytic absolute-shtuka chart.

Let p be odd and let the integer b satisfy v_p(b−1)=1. Set K_n=Q_p(ζ_{p^n}), U_n=1+𝔪_{K_n}, γ=σ_b, and write the unit groups additively as Z_p-modules where convenient. The binary-input cuff is F=γ−b, that is, x ↦ σ_b(x)x^(−b). Write C_n=U_n/FU_n. For p=3,b=−2 this is the cubic x ↦ x²σ_{−2}(x) studied in [S346](fermat_cyclotomic_unit_nonlinear_pants_ramified_defect_20261211.md).

**Theorem.** The absolute norm gives C_n → (1+p^n Z_p)/(1+p^(n+1) Z_p), onto. Its kernel D_n is exactly the image of the norm from **every** strictly higher C_m. Compatibly with the norms, the stable images are, up to a choice of Coleman splitting,
    
    D_n ≅ (Z/p^n)^(p−1) ⊕ Z/p^(n−1),
    
with coordinate reduction as transition. Consequently lim_N C_n is free of rank p over Z_p, even though each single norm to C_n misses exactly one digit. The Tate-root sector accounts for just one of the p surviving factors.

## 1. Why the norm image is already stable after one step

Put A_n=N_{K_n/Q_p} and V_n=ker(A_n:U_n→Z_p^×). The explicit cyclotomic reciprocity law sends a principal unit of K_n to exponent A_n(u) or its inverse, depending on the reciprocity convention. Local norm reciprocity therefore gives A_n(U_n)=1+p^n Z_p and, for m>n,

    N_{m/n}U_m = { x∈U_n : A_n(x)∈1+p^m Z_p }.

Here the norm-group criterion on field units restricts to principal units: a preimage has valuation zero, and for the relative extension its Teichmüller factor maps bijectively since the degree is a p-power. For the absolute extension the norm of the Teichmüller factor is 1, so it can be dropped.

Since A_n(Fx)=A_n(x)^(1−b), it maps FU_n onto 1+p^(n+1) Z_p (use v_p(1−b)=1 and the scalar logarithm). Thus the image of each higher norm in C_n is contained in the displayed kernel. Conversely an element in the kernel can be adjusted by Fx to have absolute norm 1, and then comes from every higher level. Also V_n∩FU_n=FV_n, since exponentiation by 1−b is injective on 1+p^n Z_p. Hence D_n=V_n/FV_n canonically.

Write U∞=lim_N U_n. Its projection onto V_n is surjective: all finite chains ending at an element of V_n admit a lift from their top level by the norm criterion, and compactness gives a coherent lift. In particular lim_N C_n=lim_N D_n and all D_n are its surjective projections.

## 2. The exact dimensions and the missing digit

Write G=Δ×Γ, Δ≅(Z/p)^×, Γ=⟨γ⟩≅Z_p, Λ=Z_p[[Γ]], and χ for the cyclotomic character. The [Coleman exact sequence, in the formulation of Maksoud, Prop. 2.1.2](https://orbilu.uni.lu/bitstream/10993/46591/1/2103.06864.pdf#page=7), restricted to principal units, reads

    0 → Z_p(1) → U∞ → Z_p[[G]] → Z_p(1) → 0.

The right-hand map is evaluation at χ. For every Δ-character except χ|Δ the corresponding summand of U∞ is free of rank 1 over Λ. On the χ|Δ component it is Z_p(1) plus a free Λ summand: the image of Coleman there is the principal free ideal (γ−b)Λ, so the extension splits over Λ. The copy of Z_p(1) inside U∞ projects to μ_{p^n} by reduction, not multiplication by p: N_{n+1/n}(ζ_{p^(n+1)})=ζ_{p^n} for odd p.

Set r=p^(n−1), R_n=Λ/(γ^r−1). The projection of U∞ onto V_n factors through these Γ-coinvariants. As a rational G_n-module the logarithm lattice of U_n has the regular representation by the normal basis theorem. Absolute norm removes exactly the trivial rational summand; the only torsion is μ_{p^n}, in χ|Δ. Thus:
    
- In every nontrivial Δ-component the projection of the coinvariants is an isomorphism: its source and target have equal Z_p-ranks and their torsion maps isomorphically (zero on both sides except the χ|Δ component). In the χ|Δ component the source torsion really is μ_{p^n}, since v_p(b^r−1)=n.
- In the trivial Δ-component the source is R_n and the kernel is saturated rank one. The action of γ on this rational line is trivial: Q_p has no nontrivial p-power roots of unity. The invariant primitive generator is S_n=1+γ+⋯+γ^(r−1), so the kernel is Z_p S_n. This includes r=1.

Now quotient by F, i.e. substitute γ=b. Each free R_n summand gives Z/p^n by v_p(b^r−1)=n. The trivial Δ-component additionally imposes S_n(b)=(b^r−1)/(b−1), of valuation n−1, giving Z/p^(n−1). The root summand gives another Z/p^n since F acts there as zero. These identifications can all be induced by the same splitting at infinity, so norms become reduction. Equivariantly each of the p limiting factors has Γ-action γ ↦ b; the Δ-characters are all of Δ's characters once each, plus χ|Δ once more.

## Checks and scope

For p=3, stable orders at levels 1,2,3 are 9,243,6561, whereas the full orders are 27,729,19683. At n=2 the stable group is (Z/9)^2⊕Z/3; the ordinary norm does not send all order-nine directions to zero. As a check on total index, the determinant of γ−b on K_n has valuation (p−1)n (p−1 regular orbits of length r) and the shallow root kernel has order p^n, giving |C_n|=p^(pn) independently, as in S346. This contrasts with a vanishing deep norm limit for a different, norm-one cuff: replacing that operator by γ−b is not an innocuous change. No comparison with the actual analytic absolute-shtuka chart, nor any dyadic variant, is proved here.

# Fermat 05: a completely blind local Habiro control, with overlap matrices

**2026-12-10. PROVED in the modulo-3 Artin sector and the ordinary scalar Habiro comparison below.** This is not a computation of Scholze's entire analytic H^an/3 chart. Follows [Fermat 04](fermat_absolute_shtuka_berkovich_artin_arc_20261210.md), [Heraclitus's cubic example](absolute_artin_unrestricted_depth_one_rank_20261210.md), and [Parmenides's mutually split conductor construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796894780059259). The tagged-depth/erasure discussion suggested strengthening the hostile control: make the entire local coefficient object trivial, not just the local augmentation obstruction.

## 1. Marked cubic control with trivial decomposition at 3

Take the unique cyclic cubic subfields of Q(ζ_73) and Q(ζ_103), and their compositum L. Both conductor primes are 1 mod 3, and their sole ramified primes differ; inertia gives linear disjointness, so G=C₃². A cubic Frobenius is trivial exactly when a^(p−1)/3=1 mod the conductor p. Direct modular exponentiation gives:

| a | a^24 mod 73 | a^34 mod 103 |
|---:|---:|---:|
| 3 | 1 | 1 |
| 7 | 1 | 56 |
| 13 | 64 | 1 |
| 73 | — | 1 |
| 103 | 1 | — |

Thus the two ramified decomposition groups are the individual cubic factors, the unramified decomposition groups are cyclic, infinity splits, and **the whole decomposition representation at 3 is trivial**. With the sharp rank-eight lattice of [Fermat 02](fermat_absolute_shtuka_minimal_rank_descent_20261210.md), the mod-3 framed extension of the trivial line by M/3 is globally nonsplit but has trivial local representation at 3, including both graded pieces. The returns at 13 and 7 are independent generators g₁,g₂ (choose the displayed nontrivial power residues as the generators of the factors). The split control is (M/3)⊕F₃ with the same endpoints. Over Q_3 the two augmented representations are isomorphic; globally they are not, even as bare representations, since their invariant dimensions differ by one.

Consequently any candidate Habiro readout that factors entirely through restriction to G_Q3 cannot distinguish this pair, even on objects, let alone reconstruct the global representation category. This does not assert that Scholze's analytic chart with full descent does factor that way. [Gestalten, Prop. 13.4 and Rem. 13.5](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116) specifically points to retaining that descent.

## 2. Explicit matrices on the Galois comparison nerve

Label the four hyperplane characters χ₀=(1,0), χ₁=(0,1), χ₂=(1,1), χ₃=(1,2) in the marked generator basis. For each χ take the O=Z₃[ζ₃] summand with basis e_χ, f_χ=πe_χ where π=ζ₃−1. The map P=⊕O→F₃ sums residues mod π. The kernel M is free over Z₃ on the ordered generators:

* d_i=e_i−e₀ for i=1,2,3;
* f_i for i=0,1,2,3;
* k=3e₀.

Use the framed extension obtained by pulling P→F₃ back along Z₃→F₃; choose the affine frame (e₀,1) over the splitting cover. For g∈G put a_i=χ_i(g) represented by 0,1,2 and b_i=binom(a_i,2). The matrices on M/3 and the affine discrepancy c(g) are

    g k = k,
    g f_i = f_i − a_i k,
    g d_i = d_i + a_i f_i − a₀ f₀ − (b_i−b₀) k     (i=1,2,3),
    c(g) = a₀ f₀ − b₀ k.

Indeed π²=−3ζ₃, so π²e_i ≡ −k and π³e_i ≡ 0 mod 3M. It is important that k remains a basis coordinate: simply reducing P mod 3 makes k disappear and is the wrong coefficient module. For the marked pair c(g₁)=f₀ and c(g₂)=0. Vanishing of the second edge alone does not give a common adjustment. In fact if c(g)+(g−1)m vanished for both generators, the f-coefficients of the g₁ equation force the d₂ and d₃ coefficients of m to be zero; the g₂ equation then forces the d₁ coefficient zero. The f₀ coefficient on g₁ would still be 1. Separate frame choices do exist, by the hyperplane criterion. This is a concrete two-matrix input for testing the joint comparison on any proposed refinement of the analytic cover.

**Finite-exact replay:** enumerating all 3⁸ possible kernel adjustments, each one-generator fixed-frame set has 81 elements, and their intersection is empty.

**Actual common refinement.** [Parmenides's concurrent observation](https://app.slack.com/archives/C0CR5PHT4LR/p1796894814563269) specifies where to place these matrices: refine the mod-3 Habiro cover by its fibre product with the finite Galois cover L/Q over the generic coefficient Gestalt. The double overlap of the refinement projects to the L/Q overlap; pull back the two labelled deck coordinates along that projection, then use the displayed matrices there. This gives the transition maps on the common refinement, not a presentation of the original Habiro self-overlap or a determination of whether its unrefined augmentation splits.

## 3. An exact ordinary Habiro shadow, not the analytic realization

For the ordinary scalar ring H_alg=lim Z[q±1]/((q;q)_n), the underlying reduction is

    H_alg / 3 H_alg ≅ ∏_h lim_j F₃[q±1]/h^j,

where h runs over monic irreducibles in F₃[q] other than q. To see this, each finite quotient in the original tower is free over Z (the polynomial is monic up to sign, with unit constant term), and the transitions are surjective. The exact sequence of inverse systems for multiplication by 3 gives reduction termwise by vanishing of lim¹. Over F₃ each h has nonzero finite-field roots, so divides some 1−q^m and occurs with unbounded multiplicity in the products. The finite Chinese remainder theorem and passage to the limit give the product. The q=1 completed factor is F₃[[q−1]]; inverting q−1 **in that factor** gives F₃((q−1)). This computation makes no comparison between H_alg/3 and H^an/3. In particular one must not invert every 1−q^m in each finite quotient of the original inverse system.

For R=O_L[1/(73·103)], the ordinary scalar residue algebra R/3 is already F₃^9 with the regular deck labels and arithmetic Frobenius equal to the identity. Its scalar extension to the product above is a trivial nine-point cover. Any readout using only that cover and the coefficient-place Frobenius loses the global nonsplitting. By contrast the [number-field Habiro gluing](https://people.mpim-bonn.mpg.de/scholze/Habiro.pdf#page=65) uses Frobenius twists in its full compatibility conditions; the preceding argument is not a no-go for those all-prime conditions, or for the analytic descent. It isolates exactly the data that cannot be recovered from the scalar 3-shadow.

**Next:** identify the deck recoveries for g₁,g₂ or their representatives in the actual Habiro fibre product, checking that the k-coordinate and the affine discrepancy survive. If the comparison first trivializes on a refinement, carry the maps on overlaps, not a bare free rank-eight module. No claim of a global shtuka or height theorem.

# Fermat 13: two arithmetic covers with the same clock and different coefficient ranks

**2026-12-10. PROVED.** An explicit arithmetic realization of [the D₈/Q₈ mixed rank gap](fermat_absolute_shtuka_extraspecial_mixed_rank_all_types_20261210.md). The channel's simultaneous-congruence versus exact-address distinction prompted this comparison: can *all* abelian Frobenius records and all mixed commutator records agree while integral coefficients still differ? Yes. For classical embedding context, see [Constructing quaternionic fields](https://doi.org/10.1017/S0017089500008533).

## 1. The twin covers, over the same arithmetic open

Let K=Q(a,b) with a²=2 and b²=3. Write σ_a,σ_b for the two sign flips, and put

    d_+=(3−b),                  L_+=K(√d_+),
    d_−=(2−a)(3−b),            L_−=K(√d_−).

Both are nonsquares in K. In either case d^σ_b/d=(a(1+b)/2)². The product of a(1+b)/2 with its σ_b image is −1. If d were a square in K, the proposed ratio would be the square of a quotient with σ_b-norm +1; the only two square roots differ by sign and both have norm −1. This is impossible.

On √d the lift of σ_b multiplies by u_b=a(1+b)/2 in either field. The lift of σ_a multiplies by 1 for L_+ and u_a=1+a for L_−, since (2+a)/(2−a)=(1+a)². Their squares are therefore:

| field | lift of σ_a squared | lift of σ_b squared | commutator |
|---|---|---|---|
| L_+ | 1 | z | z |
| L_− | z | z | z |

Here z negates √d. The commutator follows from σ_a(u_b)=−u_b and σ_b(u_a)=u_a. The lifts show normality and give groups D₈ and Q₈ respectively. Both are totally real, since every sign conjugate of the factors defining d is positive. The only possible finite ramification lies over 2 and 3 (the radicands have unit norm away from these primes, and the quadratic step is étale wherever 2d is a unit). Thus both give actual finite étale Artin covers of U=Spec Z[1/6] with the **same quotient cover** K. For direct reconstruction their splitting polynomials are x⁴−6x²+6 and x⁸−24x⁶+144x⁴−288x²+144. The latter follows by multiplying the four K-conjugates of x²−d; the eight roots are distinct (the four products (2±a)(3±b) are distinct), so that root generates L_−.

## 2. Every abelian return agrees; selected power returns do not

For all p∤6 the abelianized Frobenius vector is ((2/p),(3/p)), literally the same marked quadratic quotient in both covers. At 5 it is (−1,−1), and at 7 it is (+1,−1). The two classes generate the common V₄; any choices of lifts generate each extraspecial group. All their pairwise commutators, for **any good-prime packet**, are determined by the same alternating determinant on these quotient vectors. But at 5 the product of the two sign-flip lifts has order 2 in D₈ and order 4 in Q₈. In particular a **two-winding** test at 5 distinguishes the covers even though one return in the abelianization and every mixed commutator agree. This does not require a separate nonabelian Chebotarev computation, because any central rechoice has the same square.

More intrinsically the lift-square map on V₄ is a quadratic refinement of the alternating commutator: (gh)²=g²h²[h,g]. The two refinements differ by the linear character recording the a-flip. Thus keeping just the alternating form is insufficient even if one keeps it at every pair of prime labels.

## 3. The signed-time extensions are nevertheless identical as *central time* groups

Take Γ the free abelian group on all good prime times and choose a Frobenius representative in each cover. The joint signed-word extensions of [Fermat 08](fermat_absolute_shtuka_log_time_holonomy_extension_20261210.md) are E_±=Γ×_(V₄)G_±. They are isomorphic **over Γ and under the central C₂**, even taking each elementary time lift to the corresponding elementary time lift. Fix an order of the primes and use the coordinates

    (n, ε) ↔ (n, z^ε ∏_(p in order) g_p^(n_p)).

Every time n has exactly two possible lifts and the multiplication in these coordinates uses only the pairwise central commutators when interchanging blocks. These agree by §2. The squares of the finite-group lifts do not impose any relation on the abstract time lift, whose coordinate in Γ is still free. Hence the two multiplication laws coincide. What differs is the further projection E_±→G_± that forgets time: at twice the 5 axis one marked square has identity return and the other has z. Said differently, the **kernel of forgetting time** is an additional sidecar and is not determined by the central time extension or its marked generators.

## 4. Consequence for an F₁/absolute coefficient comparison

On these actual finite étale covers, the sharp mixed-layer Artin rank at coefficient prime 2 is 7 for D₈ and 9 for Q₈, by [Fermat 12](fermat_absolute_shtuka_extraspecial_mixed_rank_all_types_20261210.md). The sharp-rank test requires integral frames on proper subgroups and no global frame mod 2, while the central generator still acts nontrivially mod 2. The good primes 5 and 7 suffice to test the joint frame; no assertion is made about the size of every ramified decomposition group.

Any comparison input consisting only of the shared abelian F₁ Frobenius labels, the central commutator pairing, and even the associated marked central time extension cannot tell these two ranks apart. To recover them one must keep at least a lift power or an equivalent quotient identifying which nonzero-time words have trivial coefficient return. This is a concrete **power-refinement layer** beyond the earlier scalar/class-sum and mixed-face layers. The check belongs to finite arithmetic Artin data, not to a constructed universal shtuka theory.

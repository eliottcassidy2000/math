# First-dyadic faithful essential Artin rank for all finite abelian 2-groups

December 10, 2026. The [Frattini theorem](absolute_shtuka_artin_essential_descent_frattini_rank_20261210.md) separates the rank of an essential descent obstruction and the rational rank of a detector of Φ(G). [The cyclic first-layer calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796899211040549) showed that the rational ranks cannot simply be added on one long branch. With two or more generators, an integral comparison can glue each long branch to the invariant line belonging to a *different* generator, with no further rank cost. The augmentation of the glued vector may be odd. The cyclotomic residue then forces its coefficient to vanish in every possible residual frame.

Let G=∏_(i=1)^r C_(2^e_i), r≥1, e_i≥1, and Φ=2G. Consider 0→M→E→Z₂→0 with E finite free, split integrally after restriction to every proper subgroup, nonsplit after reduction modulo 2, and with E/2E faithful on Φ. Then the exact least **total rank** for r≥2 is
    2^r+r−1 + Σ_(e_i≥2) 2^(e_i−1).
For r=1 and e_1≥2 it is 2^(e_1−1)+3, as in the cyclic lower bound; for G=C₂ it is 2. At depth b≥2 the existing lower rank 2^r+Σ_(e_i≥2)2^(e_i−1) is attained. Thus for r≥2 the only first-layer rank surcharge is the already necessary elementary-abelian surcharge r−1; long cyclic branches impose no additional surcharge even when every branch is long.

## The lower bound

F=E^Φ is saturated, and since the extension splits on Φ its augmentation is onto. Its essential first-layer obstruction for G/Φ is nonsplit: a fixed class of augmentation 1 in F/2F would map to one in E/2E. Local frames for proper quotient subgroups come from their proper preimages. Hence [the elementary-abelian rank theorem](fermat_absolute_shtuka_dyadic_depth_rank_20261210.md) gives rank F≥2^r+r−1. Rationally split off the Φ-invariants; the complement must be faithful on Φ if E/2E is. The rational lower bound for the complement is the sum shown, by the abelian rational detector formula in the Frattini note. This proves the bound, without assuming any integral splitting.

## Cross-glue construction

Use generators g_i on the cyclic coordinates. For the quotient G/Φ let B_j be the block of nonzero binary characters whose first nonzero coordinate is j. Form the standard first-layer elementary-abelian lattice
    F = {(u,x)∈Z₂^r⊕Z₂^(2^r−1): u_j ≡ Σ_(χ∈B_j) x_χ mod 2}.
G acts trivially on the u-coordinates and by sign χ on x_χ; the augmentation is Σ_j u_j. Set y_j=(2e_j,0)∈F. Their reductions are linearly independent in F/2F: halving a nonzero binary combination with x=0 violates the block parities. For each i, modulo 2F,
    (g_i−1)(u,x) = Σ_j (Σ_(χ∈B_j, χ_i=1) x_χ) y_j.
To verify this, halve the even x-coordinate differences and lift those halves to a vector of F with the requisite block parities. Subtracting twice that lift leaves precisely the stated invariant vector mod 2F. Its coefficient along y_i is u_i mod 2, because every χ in B_i has χ_i=1.

For each long branch i (e_i≥2), put d_i=2^(e_i−1), W_i=Z₂[ζ_(2^e_i)], and π_i=ζ_(2^e_i)−1. Only g_i acts nontrivially on W_i, by multiplication by the primitive root. The cyclotomic polynomial of π_i is Eisenstein of degree d_i: (1+X)^(d_i)+1 has constant term 2, with all middle coefficients even. Thus π_i is a uniformizer with π_i^(d_i)/2 a unit. Put w_i=π_i^(d_i−1). Its reduction mod 2W_i is nonzero, w_i lies in π_iW_i, and π_iw_i/2 is a unit. These are the three properties needed below.

For each long i choose any j(i)≠i. Inside the rational direct sum of F and the W_i, enlarge the direct-sum lattice by the marked vectors
    z_i = (y_(j(i)) + w_i)/2.
Their augmentation is 1, which is integral. The resulting lattice E is stable: g_i−1 sends z_i to the unit π_iw_i/2 in W_i and every other coordinate generator fixes z_i. The old F embeds into E; it still supplies every proper-subgroup integral frame, because every proper subgroup has proper image in G/Φ.

## Check the two simultaneous residual requirements

Suppose v∈E is fixed mod 2. Write it as v_F+Σ v_i+Σ a_i z_i with integral coefficients. For long i, take the W_i-coordinate of (g_i−1)v mod π_i. The difference from v_i is in π_iW_i; that from a_i z_i equals a_i times a unit. But the W_i-projection of 2E lies in π_iW_i, as 2E is spanned by the old doubled lattice and y_(j(i))+w_i. Thus every a_i is even, and we may absorb all a_i z_i into the old direct sum.

Now the F-component of (g_i−1)v, modulo 2F, lies in the span of y_(j(i)) if i is long and is zero otherwise. Indeed all W_l-components for l≠i are zero, and each nonzero w_l mod 2W_l forces the coefficient of the corresponding glue relation in 2E to vanish. Because j(i)≠i, the y_i-coordinate of this F-difference is zero in every case. The block formula then forces u_i even for all i. The absorbed vector has even augmentation, so there is no fixed residual frame of augmentation 1. This proves residual nonsplitting without needing to discard the cycles rationally.

Faithfulness on Φ reduces to its order-two elements. A nontrivial such element has g_i^(d_i) on some long coordinate i and acts on z_i by a difference −w_i. This is nonzero in E/2E: membership of w_i in 2E would require the i-th glue relation and no other, hence would put y_(j(i)) in 2F, impossible. Thus every nontrivial involution of Φ remains visible, and the kernel on Φ is trivial. Adding integral glue did not add rational rank, giving equality.

For one cyclic branch the different invariant line is absent. The extra rank in the cyclic construction supplies a trivial line just for the detector, rather than forcing the detector to use the only line whose residual equation is keeping the descent class nonsplit. In higher rank the distinct invariant coordinate already exists, and the cyclotomic reduction keeps the odd-augmentation glued generators out of all residual fixed frames. This is an exact finite Artin coefficient result, not a construction of an analytic absolute shtuka.

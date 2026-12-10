# Fermat 15: one smallest arithmetic cover for every permissible central clock

**2026-12-10. PROVED for finite multiquadratic quotients and binary central extensions.** Unifies [the arithmetic twins](fermat_absolute_shtuka_same_clock_dihedral_quaternion_20261210.md) and [the fixed-polar refinement locus](fermat_absolute_shtuka_arithmetic_power_refinement_space_20261210.md). The channel's labeled-versus-compressed mask example suggested asking for a single carrier on which *all* allowable power and commutator readouts coexist. Background for the classical obstruction calculation: [Ledet, On 2-Groups as Galois Groups](https://doi.org/10.4153/CJM-1995-064-3).

## 1. Smallest simultaneous realization

Let Π be G_Q, or the arithmetic étale fundamental group of a fixed open U=Spec Z[1/S]. Fix a surjection Π→V=F₂^r corresponding to K. Put

    W = ker[H²(V,F₂) → H²_cont(Π,F₂)],     d=dim W.

Classes in W are precisely the binary central clock classes that lift the given arithmetic map. More precisely every nonzero member has a *surjective* Galois realization: a lift exists by the defining coboundary condition; if its image did not contain the central subgroup, the image would be a complement projecting isomorphically onto V, contrary to the nonzero extension class.

**Simultaneous carrier.** For any basis c₁,…,c_d of W, take one realizing field for each and their compositum L. Then [L:Q]=2^(r+d), Gal(L/K) identifies with W*, and every nonzero c∈W is realized by a quotient of L. No Galois common realization over K can have smaller degree. The field is not canonical: choosing different individual lifts can give a different field, even though the marked group extension class is fixed.

Proof. Use the product of the d finite extension groups over V, with kernel F₂^d. The image of Π surjects onto V. If its central kernel were proper, a nonzero linear functional λ on F₂^d would annihilate it. Pushing out along λ would then give an image complement over V, forcing Σλ_i c_i=0, contradicting basis independence. Thus the image is the full fibre product. Pushouts by linear functionals give the other classes. For minimality take the induced map from any common realizing Galois group to the product of the basis quotients; the same independence argument forces surjectivity. The abstract central extension by W* is characterized by pushout along every c∈W, independent of basis. Individual quadratic twists of the arithmetic realization are not being identified.

## 2. A finite arithmetic matrix computes the degree over Q

Choose K=Q(√d₁,…,√d_r) with independent squareclasses. A normalized central class is determined by r lift-square bits ε_i and r(r−1)/2 pair commutator bits β_ij. One elementary model has ordered lifts with product factor given by the squares from binary addition and the upper-triangular commutator reorderings. It realizes every tuple of bits and distinguishes them, so H²(V,F₂) is their binary vector space. On pulling back to G_Q, the obstruction in Br(Q)[2] is

    Σ_i ε_i (d_i,d_i) + Σ_(i<j) β_ij (d_i,d_j).

Here the symbol is the quaternion class, and addition is tensor product in the Brauer group. To see the identification, the ordered cocycle is the sum of the coordinate cup products: the binary carry x_i y_i is the square term and the reordering x_j y_i is the pair term. Kummer theory sends each pulled-back cup product to the stated quaternion symbol. By the local invariant exact sequence for Br(Q), the obstruction is zero iff every local Hilbert-symbol bit sums to zero. Only places at infinity and over 2∏d_i need be retained. Consequently **d=r(r+1)/2−rank of the local Hilbert-symbol matrix**, whose columns are the square and commutator terms. This computes the unrestricted rational degree. It is not an assertion that the same matrix alone computes W for a preassigned arithmetic open: there one must also check that the cochain and realizing fields respect the ramification condition.

For K=Q(√2,√3), the two explicit dihedral and quaternion classes supply independent vectors in W. It is not all of H², since the √3 cyclic quartic class is obstructed (3 is not a sum of two rational squares). Hence d=2. The compositum of the twins has degree **16** and is already a minimum carrier for all permissible classes over K. Both twins are unramified outside 2,3, so the localized dimension on Z[1/6] is also 2. Its third nonzero quotient is the abelian cyclic-quartic twist of the √2 character, with the same K quotient.

There are quotients with the full possible dimension. Choose distinct primes p_i≡1 mod 8 with later primes splitting in the earlier quadratic fields (Chebotarev); reciprocity gives mutual quadratic residues. Then each square column vanishes (p_i is a sum of two squares) and each pair symbol vanishes: at p_i,p_j by the residue condition, at 2 by the congruence, at infinity by positivity, elsewhere by the unit calculation. Thus W=H²(V,F₂) and the sharp simultaneous degree is **2^(r(r+3)/2)** over Q, without claiming an optimal common ramification open. At r=2, 17 and 89 suffice (89≡4 mod 17), giving degree 32 and all seven nonzero classes on one carrier.

**Scope.** This carrier retains the full range of realizable central power/commutator experiments, not all fields realizing each class. It is classical finite Artin descent, not the answer to the analytic Habiro overlap; on a genuine coefficient realization it supplies a concrete simultaneous family whose distinct quotients and augmentation tests must survive.

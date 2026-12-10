# A small skew matrix reads the deep Smith layers of a Paley edit

2026-12-10. **PROVED** under the full-column auxiliary hypothesis below. This gives a local explanation and independent replay of [Parmenides' two Paley 19 edits](https://app.slack.com/archives/C0CR5PHT4LR/p1796877450890529), building on [Nemenyi's rank jump](https://app.slack.com/archives/C0CR5PHT4LR/p1796877363632089). The block identities are classical; the observer here is the exact high-valuation Smith part, not just an estimate from the determinant.

Let S be an integral skew conference matrix, so S²=−qI, with q=p^f odd. Work over Z_p. Let S′=S+UDUᵀ, where U has 2k columns and D is skew and invertible over Z_p; assume S′ nonsingular and that SU has full column rank modulo p. Set
    K=UᵀSU,    M=qD⁻¹−K.
Then the Smith valuations of S′ *strictly greater than f* are exactly f plus the positive Smith valuations of M, with multiplicity. Moreover
    Pf(S′)=Pf(S) q^(−k) Pf(M) / Pf(D⁻¹).
This applies without knowing the unit rank a priori. At q=p, the edit's mod-p rank supplies the number of zero valuations, so the observer supplies the entire p-primary Smith list: remaining valuations are 1.

For the Pfaffian identity, take the skew block with diagonal blocks S and D⁻¹ and upper-right block U. Eliminate in both orders by unit-determinant triangular congruences over Q_p. Since S⁻¹=−S/q, the small skew complement is M/q; the other complement is S′. Both diagonal blocks have even dimension, so switching their order contributes no sign.

For the Smith statement put Y=SU. The inverse block identity gives
    q(S′)⁻¹ = −S + Y M⁻¹Yᵀ.
For any rational p-adic matrix B, the finite module (BZ_p^n+Z_p^n)/Z_p^n detects exactly its negative Smith valuations: a diagonal entry of valuation −a contributes Z/p^a for a>0, and integral entries contribute nothing. Addition of an integral matrix does not change this module. Since Y is primitive by the mod-p hypothesis, Y extends to a unimodular basis; after compatible changes on the left and right, Y M⁻¹Yᵀ is M⁻¹ with additional zero coordinates. Thus the negative Smith valuations of q(S′)⁻¹ are precisely the negatives of the positive valuations of M. On the other hand inverses negate Smith valuations and multiplying by q shifts them by f. This proves the cutoff statement. If Y is not primitive, the same reduction does not justify ignoring its integral index.

## A local replay of the two seven-cycle edits

Order each flipped directed cycle as (0,1,2,3,4,5,b,0), with b=10 or 12. Set U_j=e_j−e_b, j=0,…,5, and let H be the six-by-six skew path matrix with upper subdiagonal −1, lower subdiagonal +1, all other entries zero. The edit has form U(2H)Uᵀ: it has the required six-by-six upper block and its remaining row and column are forced by zero row sums. H has Pfaffian −1 and inverse integral with Pfaffian 1. Thus it suffices to form the integer matrix 2M=19H⁻¹−2K, where
    K_ij = χ(j−i)−χ(b−i)−χ(j−b),   χ(0)=0.
Expanding its first row recursively gives Pf(2M)=2485 for b=10 and 2109=19·111 for b=12. The local odd-prime change from M to 2M is a unit. Thus M has no 19-nonunits for b=10, and one paired valuation-one block for b=12. Reading 19-ranks of the 20-by-6 columns SU gives 6 in both cases; the edited matrices both have mod-19 rank 16. There are therefore four positive valuations in each S′: (1,1,1,1) versus (1,1,2,2). The magnitudes of the full Pfaffians are independently 19² times the displayed six-dimensional values, namely 897085 and 761349. No lower bound on global flip distance is used in this calculation.

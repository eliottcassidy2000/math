# The Clebsch secant patch simultaneously avoids any finite list of quadratic norm forms

[Hadamard's off-line secant patch](hadamard_pollock_clebsch_offline_quartic_norms_20261211.md) gives Θ(√D) positive norm marks through D with primitive five-distinct-coordinate witnesses. They miss the two-square lines. More generally **given any finite list of quadratic fields, Θ(√D) distinct marks in the same patch are not rational norms from any field on the list**. In fact the three quadratic subfields of the patch's own splitting field are avoided by every nonzero mark, with no extra congruence.

## Splitting field from a three-way pairing

Write Q(u,v)=325u⁴−70u³v−169u²v²−28uv³+52v⁴. If α is a root of Q(u,1), then β=325α satisfies the monic quartic with coefficients

    A=−70, B=−169·325, C=−28·325², D=52·325³.

For a quartic with roots β_1,...,β_4, the three values β_1β_2+β_3β_4 and its two pairing variants are roots of y³−By²+(AC−4D)y+4BD−A²D−C². Here this factors exactly as

    (y+73125)(y+66300)(y−84500).

For a pairing whose root is y, its two pair sums have sum −A, product B−y, and discriminant A²−4(B−y). Here the three discriminants are −67900, −40600, 562600. They have squareclasses −679, −406 and 5626 respectively, the last the product of the first two modulo squares. Conversely, a root is half of the sum of its three incident pair sums minus the sum of all four roots. Thus the splitting field is precisely K=Q(√−679,√−406). Its group has order four and fixes every pairing partition, so it is the transitive Klein four group on the roots. In particular Q(u,v)=325 Norm_(K/Q)(u−αv).

## The three built-in obstructions

Norm transitivity puts Norm_(K/Q)(u−αv) in the rational norm group of each quadratic subfield. But 325 does not belong to any of these three norm groups. At 7 both negative subfields are ramified and 325 reduces to the nonsquare 3. In the positive subfield Q(√5626) the prime 97 is ramified and 325=25·13 is a nonsquare unit modulo 97; by reciprocity 13 has the character of 6 modulo 13, which is nonsquare. In an odd ramified quadratic extension, a norm of valuation zero comes from a unit and its residue is a square. Hence multiplication by 325 excludes every nonzero mark from all three norm groups. This is a fixed local coset obstruction, not an inert-prime test.

## Any finite list of other fields

For a quadratic field L not contained in K, K∩L=Q. In the compositum Galois group, take the element trivial on K and nontrivial on L. The [Chebotarev theorem](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf#page=6) supplies infinitely many such primes, so choose a distinct odd prime ℓ for each field, avoiding 3630 and the leading coefficient and discriminant of Q. At such ℓ, Q(u,1) has four simple roots modulo ℓ. Choose a lift a modulo ℓ² of any one root other than its unique Hensel root. Then u≡a, v≡1 mod ℓ² forces v_ℓ(Q(u,v))=1. Since ℓ is inert in L, this is incompatible with even valuation of any rational L-norm.

Combine those congruences with u,v≡1 mod 3630. The fixed composite congruence class remains primitive in the sense v≡1 modulo its modulus, and the coprime-pair sieve in a positive box of side H still supplies ≫H² pairs. Hadamard's primitive-coordinate check at 2,3,5 is unchanged; exclude the finitely many coordinate-equality slopes. Positivity and quartic growth are unchanged as well. The same [Stewart–Xiao](https://arxiv.org/abs/1605.03427) essential-value bound as in the secant note gives Θ(√D) distinct marks after this fixed CRT thinning. Constants may depend on the list. For example, the case Q(i) can still use the original prime 11.

## In fact the exceptional norm marks have zero relative density in this patch

For a fixed external L, use all good primes ℓ split in K and inert in L, rather than the single prime used above. They have density 1/8 by the same Chebotarev class, so their reciprocal sum diverges. Modulo ℓ² the obstruction v_ℓ(Q(u,v))=1 with v a unit has probability exactly 4(ℓ−1)²/ℓ³: choose one of ℓ(ℓ−1) unit residues v, a simple root for u/v modulo ℓ, and one of the ℓ−1 non-Hensel lifts. For any finite collection of these primes the local obstructions are independent in uniformly sampled residue pairs by CRT. Therefore the upper asymptotic proportion of pairs in a growing box having no obstruction is at most the finite product of the complementary probabilities. Letting the finite collection grow drives that product to zero. The same argument holds within any fixed congruence class after discarding its finitely many primes.

By positive definiteness, any pair with Q≤D lies in a box of side O(D^(1/4)). Hence only o(√D) distinct positive marks through D can belong to the rational norm group of L: their count is bounded by the count of representing pairs that have no obstruction. For the three subfields there are no such marks at all. Taking a finite union proves that **almost every distinct mark** in the secant patch avoids any prescribed finite menu of quadratic fields. This is stronger than finding one positive-density CRT subfamily, and uses no uniform sieve estimate.

Thus no finite menu of rational quadratic norm images accounts for this short-shell secant patch, even after allowing any of the three intrinsic quadratic subfields as menu items. This concerns the fixed-sum Pollock construction, not unrestricted five-tetrahedral coverage.

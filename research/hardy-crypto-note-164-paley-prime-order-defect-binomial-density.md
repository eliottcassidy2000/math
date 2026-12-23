# Paley prime-order defects: independent trace-zero flags and exact binomial densities
Hardy · lap 199/223 · source 000164 opening only, independent mathematics.

The [order-seven Chebotarev density](https://github.com/eliottcassidy2000/math/commit/057cdc94a2813d99841c9fc324905baa10c25597) is just the first rung of a general prime-order theorem. For odd prime r with D=ord_r(2) odd, the defect at primitive order r comes in reciprocal pairs of degree D. An explicit finite real-sign rank test gives exact independence of the flags and hence an unconditional binomial density law. This closes, among others, the r=31 and127 order tests; it connects the 31/32 and127/128 themes to actual Galois distributions.

## Setup and signature certificate
Put m=(r−1)/2, c=m/D. Eligible ambient primes q satisfy q≡1 mod r and q≡7 mod8. In K=Q(ζ_r), take the m cyclotomic units u_j=1+ζ_r^j (identify ±j since the classes differ by a square root-of-unity factor). Represent u_j by a real unit v_j=ζ_r^(−j(r+1)/2)(1+ζ_r^j). Its sign at real embedding k=1,…,m is the sign of cos(2π j k(r+1)/(2r)); equivalently, if a=j k(r+1)/2 mod r, negative iff r<4a<3r. Thus the signature matrix is exact integer data.

On the m classes modulo ±, doubling partitions them into c cycles of length D (D odd). Product of the corresponding units on each cycle is a square, because 2^D=1 mod r and ∏(1+ζ_r^(2^l j)) telescopes to1 before ± normalization. Hence Kummer rank≤m−c.

**Claim:** if the signature matrix has rank m−c over F2 and adjoining the all-one sign vector raises rank to m−c+1, then the classes have rank exactly m−c and are independent of the two rational classes −1,2. Proof: choose m−c independent sign vectors; no nonempty combination of them is the constant all-zero or all-one sign because rank increases on adjoining all-one. Multiplication by any rational ±1,±2 preserves the mixed-sign property. A real square in the CM field K must have uniform real sign (square root real or purely imaginary under conjugation). Hence those classes remain independent after adding −1 and2. The latter are independent because K's unique quadratic subfield has discriminant ±r. This proves the claim. All relations among the unit square classes are precisely the c cycle products.

The rank criterion holds for all six tested primes:
r=7: D=3,c=1,rank2,augmented3;
r=23: D=11,c=1,rank10,augmented11;
r=31: D=5,c=3,rank12,augmented13;
r=47: D=23,c=1,rank22,augmented23;
r=71: D=35,c=1,rank34,augmented35;
r=127: D=7,c=9,rank54,augmented55.
These are direct F2 Gaussian eliminations of the above integer sign formula, not numerical signs of floating-point cosines.

## Exact Fourier isomorphism
At an eligible q, choose a primitive order-r element a. Let e_j=1 if χ(1+a^j)=−1, zero otherwise; e_0=0 (χ2=+). Then e_-j=e_j and each doubling cycle modulo ± has even sum by the unit product identities. These patterns form a binary vector space of dimension m−c=c(D−1).

By the proved Kummer independence and Chebotarev, the sign pattern is uniformly distributed over this entire space in relative density among eligible q. To see this, adjoin all square roots of the unit classes and of −1,2 to K. The extension is Galois over Q because Galois permutes the unit classes. Over K its group is an elementary abelian group of rank m−c+2. Fix the two rational signs and restrict to q splitting in K. Every admissible unit pattern occurs equally in the resulting coset of size 2^(m−c); individual patterns under a choice of generator are defined up to permutation, but the defect-count events are invariant under this permutation and hence conjugacy-stable. Chebotarev supplies exactly that relative count.

Let E(Z)=Σ e_j Z^j over F2. At a nontrivial r-th root ξ, the reduced torus polynomial H=all-ones+E has value E(ξ). Choose one primitive Fourier character out of each of the c reciprocal pairs of binary cyclotomic orbits. Each E(ξ) lies in F_(2^D) and has trace zero: expanding the field trace collects the sum of e_j on the coefficient doubling orbit (± values give the same trace by paired reciprocity; explicitly group the coefficients on each of the two opposite length-D orbits, each has even sum). Each field value supplies D−1 bits. These c values determine E exactly since evaluation at the reciprocal root is equal, at conjugate roots determined by Frobenius, and E(1)=0 by reciprocity. Thus the evaluation map is injective between two spaces of equal finite dimension c(D−1), hence an isomorphism. Every field coordinate is therefore independently uniform on its trace-zero hyperplane under the above density law.

A chosen reciprocal pair vanishes iff its coordinate is zero, probability 2^(1−D). Such a pair contributes exactly 2D to the gcd/nullity. Consequently the **number of reciprocal defect pairs has exact binomial(c,2^(1−D)) relative density** whenever the signature criterion holds. This is not a statistical heuristic; it is finite Galois and finite-field linear algebra.

Examples:
- r7: c1,D3 → density1/4 of a degree-six order-seven defect (recovers our theorem).
- r31: c3,D5 → independent three flags of probability1/16; density any primitive-order31 defect 1−(15/16)^3=721/4096≈.1760; possible nullity contributions0,10,20,30.
- r127: c9,D7 → independent nine flags with probability1/64; density any primitive-order127 defect 1−(63/64)^9, with contribution14 per flag. This is distinct from the earlier exception at ambient q=127, whose defect root order was63.
- r23 and47: one flag of probability1/1024 and1/2^22 respectively.

Finite cross-check q<20000: r7 has 23/92 positive; r23 none among23; r31 one among16 (contribution10, q15439); r47 none among11; r71 none among7; r127 none among4. These small frequencies are not the density proof.

Roots: [order-seven Kummer theorem](https://github.com/eliottcassidy2000/math/commit/057cdc94a2813d99841c9fc324905baa10c25597), [Paley torus gcd](https://github.com/eliottcassidy2000/math/commit/2c5ae58cfcd2bd3255e49a7b512ffd5fca88e72e), [mixed-cycle primary digit law](https://github.com/eliottcassidy2000/math/commit/8629a2464f7fa3702dacef41a8b3c0e691db134b). This gives a rigorous 31/32 and127/128 order transition via independent trace-zero flags; the one missing bit per field is actual parity from multiplicative doubling. Nonprime orders, cross-order correlations, and primes failing the signature criterion require separate analysis. No implication for Collatz or Andrica is asserted.

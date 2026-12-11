# The full marked sign wedge is nonsingular at every modulus

The [prime-power repair](hardy_full_prime_power_wedge_signed_determinant_20261211.md) extends to arbitrary composite moduli. Take all positive representatives strictly below M/2; put +1, −1 according to the centered product sign, but 0 on product zero and the even tie. This uses the negative-residue bit **with** the address-known zero and tie marks. Its square symmetric completion is nonsingular over Q for every M>2.

A character can disappear on the unit chart because of an imprimitive Euler factor, or because of the second sign-flipping involution at even modulus. The nonunit valuation layers repair *both* failures. Below is also an explicit determinant factorization.

## Conductor chart

Write M=∏q^e. Use the gcd layers a=d u with gcd(a,M)=d and u a unit modulo M/d. Replace each column unit label by its inverse representative with sign corrected. On row/column divisors d,d′ let g=gcd(dd′,M), n=M/g and r=dd′/g. The centered-sign entry reads r·u/v modulo n; r is a unit there. The change to odd-character bases in the two spaces is identical (after the signed column inversion), so preserves absolute determinant.

Fix one ambient odd character χ of primitive conductor f, let h=v_q(f), and let i=v_q(d), j=v_q(d′). Its chart is indexed by all d|M/f, so each prime's local indices are 0≤i,j≤e−h. If f∤n, summing over the kernel of the column reduction kills this entry. If f|n, its coefficient equals
```
φ(M/d′)/φ(n) × χ(r) × s_n(conjugate χ).
```
This follows by summing over all unit lifts of each v; the factor two from the half-system cancels because both the character and sign are odd. In formulas below set c=conjugate χ*(q) when q∤f, and use φ(1)=1. The factor χ(r) gives c^(−max(i+j−e,0)) at such a prime.

Let s_f be the half-sum for the primitive conjugate character. Then the whole χ-block is s_f times the Kronecker product of the following local matrices K_q.

* **Odd q, h>0:** K_q(i,j)=q^i for i+j≤e−h, zero otherwise. The weighted character sum at modulus n incurs no new Euler factor from this prime. The local determinant has absolute value q^(r₀(r₀+1)/2) with r₀=e−h, by reversal.
* **Odd q, h=0:** for i+j<e the entry is q^i(1−c), the missing-conductor Euler factor. For i+j≥e it is φ(q^(e−j)) c^(−(i+j−e)). Replace R_i by R_i−qR_(i−1) in descending order i=e,…,1. All entries with j<e−i now vanish, with reversal pivot q^(i−1)(qc−1); the remaining pivot in row zero is 1. Thus |det K_q|=q^(e(e−1)/2)|qc−1|^e. This remains nonzero even at c=1, when the unit-only Euler factor vanishes.
* **q=2, h>0** (necessarily h≥2): K_2(i,j)=2^i exactly when i+j=e−h and zero otherwise. If the residual 2-valuation exceeds h, the character is fixed by κ while the half-sign switches; if it is smaller than h the character does not descend. The determinant is again the pure reversal product.
* **q=2, h=0:** the entry is zero for i+j≤e−2, equals −2^i c if i+j=e−1, and equals φ(2^(e−j)) c^(−(i+j−e)) if i+j≥e. The middle line is the odd-to-twice-odd sign relation s_(2N)=−c s_N. Apply R_i−c^(−1)R_(i−1) in descending i, then reverse columns. A bidiagonal matrix remains with diagonal 1,2,…,2^e in powers of two (1,2,4,…,2^e). Its determinant has absolute value 2^(e(e+1)/2). When 2 does not divide M there is no local 2-factor.

To justify the common scalar s_f, use the weighted half-sum identities in the [unit wedge theorem](hardy_eighth_wedge_sign_class_number_rank_20261211.md). For odd f the residual may be odd or twice odd, with only the stated middle-line factor −c at 2; for even f the residual 2-conductor must match exactly. In either case the only other change is the product of (1−conjugate χ*(q)) at odd primes present in the residual but absent from f. Since χ* is primitive and odd, s_f is nonzero. All displayed local determinants are nonzero, so every character block is invertible.

## Determinant and checks

If b_χ=∏_(q|M)(e−h+1), the determinant is the product, over all ambient odd χ, of
```
|s_f|^b_χ · product_(q|M) |det K_q|^[b_χ/(e−h+1)].
```
No independence across characters is asserted over F₂; the diagonalization used complex coordinates to prove a rational determinant statement.

Direct fraction-free elimination on the signed array gives |det|=32, 480, 32,256, 29,491,200 at M=12,15,21,30 respectively. I compared the product formula against the exact elimination in sixteen mixed composite moduli through 105 by enumerating unit-group characters and evaluating the product numerically; all log discrepancies were below 2×10⁻¹⁴. The character-block proof, not the numerical comparison, establishes the exact formula. At M=21 the unit sign chart is deficient, but the all-index marked chart is invertible, illustrating the Euler-factor repair.

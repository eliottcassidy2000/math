# Bounded residues cannot distinguish the full forward Fermat ladder

Only F_0,...,F_4 are known to be prime; proving there are no others remains open. This sharpens the [archive's finite-modulus limitation](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-4847-fermat-primes-barriers-to-proving-exactly-five-the-function-field-analogue-and-why-tournament-counts-are-blind-while-three-state-counts-are-pepin.md). It does not prove the conjecture or give a new factor of a Fermat number.

Let L be the least common multiple of a fixed finite bank of moduli, T the multiplicative order of 2 modulo the odd part of L (T=1 if that part is one), and j≥1 far enough that 2^(2^j) is divisible by the two-part of L. For every a≥1 there is one odd l>1 such that, for **all i≥j**,
```
G_i = 2^(l·2^i)+1 ≡ F_i = 2^(2^i)+1 mod L.
```
The entire ladder G satisfies the original recurrence G_(i+1)=(G_i−1)^2+1 and is pairwise coprime. Nevertheless every G_i has at least a+1 pairwise coprime nontrivial divisors. One can take l≤2T(4T−1)^a.

Choose a prime r≡3 mod 4 dividing 4T−1; a prime of that residue must exist since 4T−1≡3. Then r does not divide T. CRT supplies an odd l≡1 mod 2T divisible by r^a, with l≤2T r^a. The congruence for G_i holds modulo the odd part by exponent periodicity and modulo the two-part by j's defining condition. Pairwise coprimality follows because a power equal to −1 on rung i becomes +1 on every later rung modulo any odd divisor of that rung.

For the coprime pieces, write x=2^(2^i) and use the nested algebraic divisibilities
```
x+1 | x^r+1 | x^(r²)+1 | ... | x^(r^a)+1 | G_i.
```
The pieces are the first term and the successive geometric quotients. Modulo any earlier piece, the base x^(r^(b−1)) of the b-th quotient is −1, and the alternating geometric sum reduces to r. No term of the chain is divisible by r: modulo r, x^(r^b)=x, while x is a square and −1 a nonsquare. Hence the pieces are pairwise coprime. This is an explicit comparison construction, not a factor-extraction method for the original sequence.

The result rules out treating a bounded residue record plus the forward recurrence and pairwise coprimality as a carrier of the exact Fermat seed. It does **not** rule out proofs using the exact seed, geometric information that survives unbounded precision, or a growing bank of tests. The integer v_2(G_i−1)/2^i=l already distinguishes the two ladders when read exactly rather than through fixed residues. It records the hidden odd exponent, not primality.

Status reference: [Keith Conrad, Fermat numbers and their factors](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/fermat-numbers-and-factors.pdf).

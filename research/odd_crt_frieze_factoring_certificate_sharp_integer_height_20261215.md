# A sharp height gate for an integer representative of the CRT frieze patch

The [odd wedge factoring certificate](https://github.com/eliottcassidy2000/math/blob/c7062658b47371371d4260f06283a8fbce653b79/research/odd_multiplication_wedge_frieze_factoring_certificate_and_ph_low_20261215.md) uses complementary nontrivial idempotent labels e,e−1 over an odd ring Z/N. Ask for an **integer** representative (a,a+1) of that marked pair, keeping the difference exactly one rather than merely one modulo N. Let H=max(|a|,|a+1|). Then
```
N divides a(a+1),    a(a+1) ≠ 0,    H(H−1) ≥ 2N,
H ≥ ceil((1+sqrt(1+8N))/2).
```
Indeed a(a+1)=H(H−1) for any integer a, and a consecutive product is even while N is odd. The local algebra alone would say only that the product is a nonzero multiple of N; parity is the extra integer constraint.

The bound is attained for infinitely many composite N: take any h≥6 with h≡2 or 3 mod 4 and set N=h(h−1)/2. It is odd and the integer pair (h−1,h) has product 2N. For h even the coprime factors read from this pair are (h−1,h/2), and for h odd they are ((h−1)/2,h). Both are nontrivial. The residue address can swap these factors by reflecting the two labeled shores. At N=15, the pair (5,6) is the minimum. At N=65 the same congruence instead first occurs at (25,26), since the two nontrivial idempotents are 26 and 40 mod 65; so the uniform height lower bound need not be individually attained.

This is an integer-height constraint on a supplied small local frieze patch. It does not say how to find its labels without factoring, does not impose a positive Conway–Coxeter boundary, and does not price arbitrary integer lifts of a modular frame. The [odd-slip shore lattice](https://github.com/eliottcassidy2000/absolute-shtuka/blob/38d4f208d0921980636b064d596dd0f65cf505d0/notes/odd-shallow-integer-approximants-second-height-and-shore-lattice.md) is an analogous distinction between the congruence witness and its real height, not the same minimization.

# The 43 ceiling survives every exact rung; the first rung-sensitive prime is 524287

For the last length-67 tape at landing 4, the [three-clock certificate at 43](https://github.com/eliottcassidy2000/math/blob/d8a11153dd7290be59d82fd894b18860d6c6d2a7/research/collatz-length67-three-clock-sharp-prime-ceiling-43.md) used a relaxed dyadic bank. Its optimal ceiling and three-read lower bound in fact hold **separately at every exact rung k≥7**. At each such rung the full bank through 41 has exactly 64 compatible exponent classes. This is compatibility with the finite bank, not existence of a third join.

## Exact rung counts

Write the raw sum as (ca B/16+co)/3^44 using the [published tape](https://github.com/eliottcassidy2000/math/blob/d1a762132f1696a922355a1e8f7db061e2de3fd1/research/collatz-length67-common-exponent-veto-at-5-and-97.md). The coefficient ca is odd. The constant co is −11476697808956765750208, has valuation 6, and its odd part times 3^44 is 1 modulo 8. Since B/16 has valuation at least 17 at the marked rungs, this tape's 2-adic square test passes at every one. (Integrality at 3 is kept as in the original marked setup.)

By the [exact dyadic rung law](https://github.com/eliottcassidy2000/math/blob/002fabd78610fec5e7a7e48458506d28a7e81891/research/collatz-winning-pair-exact-dyadic-rung-fibers.md), each parity has exactly one exponent class modulo 2^(3k−2) above its fixed relaxed class modulo 2^16. The two relaxed lifts modulo 2^17 of each such class differ only in that additional bit. The integrality and ternary clocks have 2-part 2, and every prime period through 43 has 2-part at most 32. Therefore replacing the relaxed dyadic class by the exact one preserves all of the odd/low-bit compatibility. It commutes with each group of prime tests in the 43 certificate, not just with its entire prefix.

The 128 relaxed classes through 41 come in 64 pairs, indexed by exponent parity and the odd residue modulo 12544888837756365889029. Each lifts to exactly one class modulo that odd number times 2^(3k−2) on each fixed rung k, once its indexed parity chooses the appropriate dyadic lift. Every pair of primes at ceiling 43 still has local witnesses on every rung; the three primes 13,41,43 still jointly veto. In particular the apparent extra freedom of the relaxed dyadic bank was not responsible for the need for three reads.

## The first ordinary prime that can read the lost bit

Let p be odd, p≠3, and let χ=(6/p). The norm-one group containing U has order p−χ. Half a turn of that group is −1. Thus the observable v_e² and every square flag depending on it are periodic with period dividing (p−χ)/2. A flag can see past the fixed 16 dyadic bits only if 2^18 divides p−χ. The only possible smaller primes would be 2^18−1 and 2^18+1, both composite. The first possible prime is p=524287; it is nonsplit and U has order 524288 (verify U^262144=−1 and U^524288=1).

It actually distinguishes two exact rungs on this same tape: on the even branch the flag is nonsquare at k=7 and square at k=8. On the odd branch both pass. Here the flag is read on (A v_e²+B)F in the existing compiler, not on a newly chosen seed.
```
rung   parity    e mod 262144    v_e² mod p    flag input mod p
7      even      261528           281267        53226    nonsquare
7      odd       154645           372048       194484    square
8      even       64920           498461       432347    square
8      odd        89109           413289       410662    square
```

**Replay.** Use the arithmetic setup and CRT replay of the linked 43 note. To get the 64 count, strip the factor 131072 from the prefix modulus and deduplicate by (parity, odd residue). For the large prime use the exact rung representatives 523672,416789,2162072,1924117 from the dyadic note, calculate v_e using the existing `v_mul` and `v_pow`, and apply Euler's criterion to the four flag inputs above. Trial division through 724 verifies primality of 524287.

The transfer from the [shared Gilbreath cone](https://github.com/eliottcassidy2000/math/blob/3ef597c510837950f2734324bc508786f252a625/research/gilbreath-shared-mod3-mod5-top-cones-through-199999.md) is to keep a shared state but only at the resolution its readers see. The [projective Smith witness-bank count](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8b56daf33e7f899c54c097658029c110b4b45053/sources/project04-projective-witness-bank-exact-scalarization-threshold.md) similarly distinguishes a real obstruction from freedom in a private register. This result concerns the last length-67 tape only, not a new reverse-length cutoff.

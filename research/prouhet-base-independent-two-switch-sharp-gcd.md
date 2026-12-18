# Two fixed Prouhet switches work in every radix

The [two-switch gcd result](https://github.com/eliottcassidy2000/abstract-structures/blob/3025a3aec7ab1ecccafeb610f9054c7c8890ef60/abstract-concepts/prouhet-two-switch-families-remove-spurious-bad-primes.md) used one block whose positions depend on the radix. In fact two **radix-independent** blocks suffice, and each occupies the same number of marked sites as the original Thue–Morse switch.

For any retained moment order d≥0, let
```
P(z)=∏_(j=0)^d (1−z^(2^j)),
R(z)=∏_(j=0)^d (1−z^(2^(j+1)−1)).
```
These give two fixed binary switches, and for **every** integer radix b≥2,
```
gcd(|P(b)|,|R(b)|)=(b−1)^(d+1).
```
For any alphabet containing two distinct digits u,v, putting those digits on the opposing sites of the two switches gives jump gcd |u−v|(b−1)^(d+1). In particular there are no spurious primes when u,v are consecutive. Using all digit pairs from an alphabet A, the universal divisor becomes gcd_(u,v in A)(u−v)·(b−1)^(d+1); the exact profiles here retain each color's positional moments separately.

## Proof

Both lists of step lengths are superincreasing. In the odd list, the j-th step is 2^(j+1)−1 and the sum of earlier steps is 2^(j+1)−2−j, which is strictly smaller. Thus each product has 2^(d+1) distinct marked positions, with coefficients ±1. The positive and negative sets define opposite word assignments and their moments through d agree by the zero of order d+1 at z=1. All unmarked positions may be assigned identically in both words.

Let p divide P(b) but not b−1. Then the multiplicative order of b mod p is a nontrivial power of two. It divides no odd step, so p does not divide R(b). Now let p divide b−1. For odd p, every step 2^j is a unit mod p, so (b^(2^j)−1)/(b−1) is a unit mod p and P(b) has precisely valuation (d+1)v_p(b−1). For p=2 every step of R is odd, giving exactly the same argument for R instead of P. Both products are multiples of (b−1)^(d+1), and the two cases prove equality. For multiple colors every difference polynomial has both the fixed coefficient gcd and the monic factor (z−1)^(d+1); division by this monic factor preserves divisibility of all coefficients by the digit gcd. The pair switches realize exactly the resulting value gcd.

## Read budget and mixing consequence

The ordinary Thue–Morse block has length 2^(d+1); the odd-step block fits in length 2^(d+2)−d−2. It needs random matching only at its 2^(d+1) marked positions; the omitted sites are unconstrained, not required to be zero. These two templates can replace the base-dependent pair in the same Fourier argument, giving a repeating slot schedule of length 3·2^(d+1)−d−2 fixed by d alone. For degree one the jumps are (b−1)(b²−1) and (b−1)(b³−1), e.g. 3 and 7 in base two. The intrinsic coset is unchanged, and constants in the mixing bound can still depend on the radix. This is an integer switching result, not a prime-weighted estimate.

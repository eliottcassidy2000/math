# One common perturbation lifts the ternary trade to arbitrary precision

The [sharp span-70 consecutive-prime trade](https://github.com/eliottcassidy2000/math/blob/f20271e9539210bbfb5984e39474611efd7416c6/research/nemenyi-gilbreath-ternary-trade-all-alignment-phases.md) cannot align its three named prime words modulo 27. Can the trade itself survive arbitrarily deep alignment if span can grow? **Yes on admissible integer gap words.** The arithmetic step from these words to consecutive primes is conditional on Dickson's conjecture. Mere dilation by three does not suffice: it erases all the trits.

## Explicit family

Use these three offset words as the base shapes:
```
0,4,6,10,22,24,36,42,66,70
0,4,6,10,22,24,36,60,66,70
0,4,6,10,22,42,54,60,66,70
```
Let g be the vector of successive half-gaps of a base shape. Replace it, in each row, by
```
g_new = b(Mg+y),   y=(1,-1,-2,0,-1,0,0,0,-2).
```
For M>13 divisible by 3 and positive b≡1 mod 3, the new exact apex is 3b, with two trits at (1,4),(4,1) running through (1,0),(0,2),(2,1), and all seven other first-carry trits zero. All words have the same L mod 9 and S_0 mod 9. Corresponding physical offset differences have gcd 18bM; hence the labeled residue words match modulo every divisor of 18bM.

The condition M>13 is a sign certificate, not a search up to a maximum scale. To replay, represent each cell as an affine pair (u,v) for Mu+v. The next absolute difference uses the sign of the first nonzero member of the difference pair. Whenever the leading difference d is nonzero and the constant difference is e, imposing M>−e/d makes this sign choice exact. If d=0 the choice is exact at every M. The following table gives the maxima and the coefficients of the constant perturbation in each ledger:
```
shape  max(0,-e/d)  L constant  S0 constant  S1 constant  apex constant
  1          13        -119         37            8            3
  2          10        -119         46            5            3
  3           7        -119         28           11            3
```
For a signed comparison difference (d,e) use the pair itself for the positive part if its lexicographic sign is positive, otherwise (0,0). Applying the signed unit weights of the [ternary ledger](https://github.com/eliottcassidy2000/math/blob/128542231efa6f1d2cc17b16444e1fca71ccefe7/research/nemenyi-gilbreath-ternary-carry-mod-nine-prime-witness.md) gives the table. The leading coefficients are the old ledgers (L,S0,S1) = (−562,188,31),(−238,116,1),(140,−136,22). Their apex coefficients vanish, and residues of L and S0 are respectively 5 and 8 mod 9 in all three shapes. The constant S0 values are all 1 mod 9. At the marked positions the leading trits are killed by 3|M, leaving the two constant-coefficient trits in the claim. Positivity of all top gaps follows already from M>13.

## The prime wheel and what it cannot certify

For each k≥3 take b=385 and M=3^max(3,k−2). Then b≡1 mod 3 and every small prime 2,5,7,11 divides all physical offsets. Modulo 3 the physical offsets occupy only residues 0 and 2, since the partial sums of y occupy 0 and 1. Thus each word is admissible at every prime; primes above 11 see fewer selected sites than residues. The common precision is at least 3^k and the span 385(70M−10) is O(3^k).

A smaller mod-27 example uses b=1 and M=15: span 1040, exact apex 3. The common allowed start residues for the three words include 1 mod 2, 2 mod 3, 2 mod 5, 4 mod 7 and 1 mod 11. These follow by inserting M=15 and b=1 in the offset formula. This example is also an admissible gap template, not a prime witness.

Fix a common start phase 2 mod 3^k. For each of the three shapes in the infinite family, give each omitted site a distinct fresh prime larger than the span and use CRT to make the omitted site composite on a progression. No chosen site becomes divisible by any of these fresh primes, because its difference from the omitted site is nonzero and smaller than that prime. At primes outside the progression modulus admissibility is unchanged. Dickson's conjecture on the selected linear forms would then realize each shape by actual consecutive primes in the same named phase. This is separate from the unconditional finite sharp-span result and does not address the leading column of Gilbreath's conjecture.

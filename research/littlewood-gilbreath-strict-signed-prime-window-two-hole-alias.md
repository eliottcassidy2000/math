# Two genuine prime windows: five pinned gaps and identical strict signs, different apices

The [signed-triangle inverse](https://github.com/eliottcassidy2000/math/blob/b241846a9f6e0f4fc9c5924f3a2a726a4e005017/research/gilbreath-full-signed-triangle-integral-lift.md) separates sign constraints from parity but allows synthetic inputs. Here there are **two genuine consecutive-prime windows** of eight primes each. Their first three and last two half-gaps are equal, their total spans both equal 88, every signed comparison agrees and is strict, and every corresponding entry of the two parity triangles agrees. The integer half-gap apices are nevertheless 1 and 3.

```
5534923, 5534929, 5534939, 5534951, 5534953, 5534993, 5535007, 5535011
7729063, 7729069, 7729079, 7729091, 7729097, 7729133, 7729147, 7729151
```

The complete half-gap triangles are:
```
3 5 6 1 20 7 2          | 3 5 6 3 18 7 2
2 1 5 19 13 5           | 2 1 3 15 11 5
1 4 14 6 8              | 1 2 12 4 6
3 10 8 2                | 1 10 8 2
7 2 6                   | 9 2 6
5 4                     | 7 4
1                       | 3
```

With the sign of right minus left, the six signed rows on both sides are `++-+--, -++--, ++-+, +--, -+, -`. The two unpinned half-gaps are (1,20) and (3,18). Modulo 2 the two top rows agree, so every later parity row agrees by linearity of adjacent XOR. All primes and every integer in the two intervals were verified by trial division to its square root; in particular no intervening prime was omitted. The pair was discovered by looking up literal consecutive windows among primes below 12 million, indexed by comparison signs, parity, first two and last two half-gaps, and span; the third common half-gap is an additional checked match. The proof is the returned pair itself, not a claim of minimality in that scan.

In the open sign chamber just listed, the apex is the linear form with coefficients (−1,0,−1,2,1,−2,1). Consequently moving two units from the fifth half-gap to the fourth changes the apex by two while preserving both the sum and parity. This explains the difference without postulating independent sign choices.

## Conditional repeatability, separate from the literal witnesses

Keep the same two sets of marked prime offsets and shift both windows by a common integer t. For each unmarked interior integer, pick a prime divisor at the original location and let M be the product of the distinct chosen divisors. Taking t≡0 mod M keeps all those interior sites composite at sufficiently large t. No chosen divisor divides a marked start, because the chosen divisors are all smaller than the marked primes, and the original marked sites are prime. The resulting 16 linear forms in t/M are admissible: at primes dividing M no marked residue vanishes, at primes p≤16 not dividing M there is the common residue t/M=0, and larger primes can't be covered by 16 roots. Dickson's conjecture therefore gives infinitely many simultaneous pairs with these attributes. This conditional statement does not upgrade, or enter the proof of, the two genuine windows above.

These are local windows of odd primes that do not begin at 2. They constrain proof strategies based on local pinning and sign/parity readouts; they are not counterexamples to the prime-2 wall.

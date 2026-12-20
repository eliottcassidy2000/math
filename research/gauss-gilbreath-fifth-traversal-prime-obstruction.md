# A fifth same-turn traversal forces a prime turn

Append 2,…,J to the four-arm word considered in [the Pell chart](https://github.com/eliottcassidy2000/math/blob/f06877144cf526a993575342ee4f39ee9e556721/research/gauss-gilbreath-pell-four-traversal-admissible-ramp.md), but allow any turn J≥3 and cap H≥J. If this five-arm offset tuple is all-prime admissible, **J is even and p=2J+3 is prime with p≡7 or 23 (mod 40)**. The odd Pell turns are therefore all blocked from making this particular fifth traversal.

In half-gap offsets t=x−H put z=8t+1, C=8J²+2, E=8(J²−1). At the five arms the discriminants z, C−z, z−E, C+E−z, z−2E are occupied when they equal (2j+1)² for j in the respective ranges 0..J, 0..J−1, 1..J, 0..J−1, 1..J. These are exact ranges; adjacent arms may share an endpoint. The separate initial point 0 can only fill more residues.

Suppose p≡3 mod 4 divides 2J−3 or 2J+3. Then C=2E, with (C,E)=(20,10) mod p, and the second and fifth discriminants are opposite. If p≤2J−1, the second range contains all square representatives j=0,..,(p−1)/2 and the fifth can miss only the square 1, from j=0. One of the two opposite discriminants is always square or zero. The only possible hole is z=21, where the fourth discriminant is 9 and is filled at j=1. Thus this prime blocks the tuple.

For odd J, the positive 2J−3 is 3 mod 4, hence has such a prime factor no larger than 2J−1. For even J use 2J+3, also 3 mod 4. If it is composite, a prime factor 3 mod 4 is at most (2J+3)/3≤2J−1, again blocking. The remaining case is even J and p=2J+3 prime, hence p≥11. The second arm then misses square discriminants 0 and 4, and the fifth misses 0 and 1; the possible holes are z=20,16,21. At z=16 the first arm reads 16 at j=J−1, and at z=21 the fourth arm again reads 9. At z=20, the first, third, and fourth discriminate 20,10,10, which their respective ranges see whenever square. Thus a hole exists among the five arms precisely when χ(5)=−1 and χ(2)=1, equivalently p≡7 or 23 mod 40 under p≡3 mod 4. The sole remaining hole is H+19/8 in half-gap offsets; it survives the initial point precisely when 8H+19 is not 0 mod p. Other wheel primes may still obstruct.

This only tests the five full same-turn traversals, not shorter prefixes or other charts. Subdividing the archive's [rooted comparisons](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb), [first-hit endpoint cones](https://github.com/eliottcassidy2000/math/commit/0feb088178100a566766539ab948341f1fdef536), and [square-class compatibility](https://github.com/eliottcassidy2000/math/commit/0c5b1740a34a2fa5e6d9c124aa0fe45beaccdc33) prevents losing the one square near the ends of the triangular index ranges.

## The mod-5 join rules out every remaining turn

The prime-turn condition can now be closed. At J≥4 every triangular image in the five arms saturates mod 5, even the 1..J ranges, and the triangular image is T={0,1,3}. Write R=J² mod 5. The five offset images, with H removed, are
```
T, R−T, R−1+T, 2R−1−T, 2R−2+T .
```
For R=0 the first two already fill all residues. For R=4 the first, second and fourth fill them. Thus an admissible turn must have J≡±1 mod 5. But p=2J+3≡7 or 23 mod 40 gives p≡2 or 3 mod 5, hence J≡2 or 0 mod 5. This contradiction excludes every J≥4. J=3 is odd and was already ruled out; the nondegenerate small turn J=2 fills mod 5 directly (the sums relative to H are 0,1,3,4,6,7,9).

Therefore the four-traversal construction is maximal in the full **equal-turn** chart for every nondegenerate J. This does not exclude a partial fifth arm, unequal turns, or the long cyclic constructions in a different chart.

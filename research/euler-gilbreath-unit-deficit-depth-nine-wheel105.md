# A three-prime wheel halves the depth-nine unit-deficit score

For an integer depth-nine capped cone x with apex M−1, interpret x_i+1 as positive half-gaps. If the resulting eleven prime positions have an admissible translate on the wheel 3·5·7, the smaller endpoint deviation is at most **2**, rather than the unrestricted [integer bound of 4](https://github.com/eliottcassidy2000/math/blob/592756230ea1e5a56fcec337d65f8b968a596983/research/euler-gilbreath-unit-deficit-depth-nine-all-caps.md). This holds for every positive cap M. In fact the prime 3 alone gives the upper bound of 2. The extra primes refine which caps can attain it.

For M≥141 there are exactly 24 cap classes mod 105 attaining 2 on the full wheel:
```
2,8,11,14,17,23,26,29,32,41,44,47,53,59,62,68,71,74,83,86,89,92,101,104.
```
Twelve more attain 1: 0,5,20,35,38,50,56,65,77,80,95,98. Among the others, 35 achieve score 0 and 34 do not admit any unit-deficit cone on the wheel. At cap 8 a maximal witness is (4,2,6,1,8,0,8,8,1,2). Neither sufficient wheel admissibility nor the shift by one claims prime adjacency.

## Replay

Use [Cauchy's reverse enumeration](https://github.com/eliottcassidy2000/math/blob/cdff463c0251917fc5a90e0948fee3a308fe04f3/research/cauchy-gilbreath-unit-deficit-exact-balanced-endpoints.md). Check each completed depth-nine base r before updating the maximum. For each p in the wheel, start a bit mask at 1 and a residue at zero. Update the residue by 2(r_i+1) mod p for every base entry, setting each resulting bit. A translate avoids p precisely when the mask is not full. The choices combine by CRT. Reflection preserves this test, negating and translating the prefix offsets. Use an initial score −1 to distinguish empty fibers from score zero.

Run this test for M=1,…,245. The 105 caps from 141 through 245 are one full period; the [stable cap transfer with the wheel](https://github.com/eliottcassidy2000/math/blob/9c2b742d942d4b7af05b178559b8d7bb1e6b25aa/research/hadamard-gilbreath-unit-deficit-depth-nineteen-and-wheel-interface.md) applies because M>140, preserving every signed error and increasing each gap by either zero or the cap change. For digits of the audit: over all checked caps there are respectively 75,880, 24,460 and 17,985 admissible reflected marked histories for wheels 3, 15 and 105. These counts are histories, not distinct base rows or legal starting residues. In each of the three banks the largest score is 2.

This joins the marked loss rule to a genuine prime-position restriction: it applies to consecutive primes above 7 *if* their corresponding half-gap cone satisfies the stipulated cap and unit deficit after subtracting 1, but it does not bound the unmarked gap heights or solve the prime-2 wall.
# A nearby prime forces a growing full-ending multiplier

In the [three-block full-ending, two-hit model](https://github.com/eliottcassidy2000/math/blob/a8a359d3cfc66b7f2e75660fb701ad157b3a0b64/research/gilbreath-two-local-hits-full-ending-primorial-quotient.md), write the full middle and last gaps as mP and nP, where P is the product of the primes through b+1. The second local hit forces n>2m. Let p be the first prime strictly above b+1, and put h=p−b−1. Then
```
n > 2p/(3h−1).
```
In particular, the full-ending optimum divided by P is Ω(b^(19/40)) as b grows. There is no bounded-multiplier full-ending analogue of the small alternating-ending excess. This is a lower bound on synthetic admissible tapes, not a statement about consecutive-prime occurrence.

## Why the near wheel is expensive

When p divides mn, n≥p and the displayed bound is automatic since h≥2 for even b. Otherwise scale by the unit P and recenter at the seam of the two full blocks. The left and right residue sets are {−jm:0≤j≤b} and {jn:0≤j≤b}. Their missing residues are {xm:1≤x≤h} and {−yn:1≤y≤h}. They must have a common hole even before the first alternating block is considered. Thus p divides mx+ny for some 1≤x,y≤h.

Cancel gcd(x,y), which is a unit mod p. We can now insist x,y are coprime. For h≥2, the greatest possible mx+ny in that square is m(h−1)+nh: the upper corner (h,h) is forbidden, and n>m. But this positive divisible integer is at least p. Therefore
```
p ≤ m(h−1)+nh < n(3h−1)/2.
```
For h=2 the entire menu reduces to p dividing one of m+n, m+2n, 2m+n. At width 4096 the prime 4099 alone forces n≥1640; at width 32768 the prime 32771 alone forces n≥13109. These are necessary multipliers, not claims of attainment.

Finally the [Baker–Harman–Pintz short-interval theorem](https://doi.org/10.1112/plms/83.3.532) gives h=O(b^(21/40)) for all sufficiently large b (apply the backward version just above b+1 by twice that interval scale if preferred). The bound follows. More generally any bound h=O(b^θ) immediately gives Ω(b^(1−θ)); the geometric test uses only one prime and is compatible with sharper finite vetoes from several wheels.

The move is to retain the signed seam origin and pass from an interval intersection to primitive lattice coordinates. It is a complementary obstruction to the [sharp doubling in the number of blocks](gilbreath-infinite-mixed-pascal-train-sharp-doubling-rate.md): here there are only three blocks and their *width* grows. The close prime forces growth even though the combinatorial length of the train stays fixed.

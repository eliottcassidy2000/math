# Seven octahedral terms: the exact local index-sum repair for 5m³

Start from [Nemenyi's non-paired octahedral Pell family](https://github.com/eliottcassidy2000/math/blob/d311dc041e27bc05f63276c9fa127399558a13f4/research/nemenyi-pollock-octahedral-nonpaired-five-cube-pell.md) and the [FCC local image](https://github.com/eliottcassidy2000/math/blob/4b2f698cf2ce02014bad52d207dc6ce9de2bc51b/research/shannon-pollock-fcc-hadamard-markoff-local-image.md). Write O(x)=(2x³+x)/3 and G=m(u²+v²+w²)+uvw. The four companions with mean m contribute 4O(m)+2G. The exact FCC local image of G is 2Z₂ at 2, all Z_p at p≥5, and all Z₃ at 3 except valuation-one values when 3 does not divide m.

**Intrinsic obstruction.** For every integer index, O(x)≡x mod 4. Thus *any* seven-term representation of 5m³ has total index ≡5m³ mod 4, independent of pairing or geometry. The total 7m works modulo 4 iff 4 divides m. Otherwise the difference is 2 mod 4; neither moving an index by one nor changing the solids can preserve the mean and repair it.

**Pinned chart.** With reserved indices m−1,m,m+1, the required G is m(m²−19)/6. The exact local conditions for this chart are 4|m and m not in the four classes 1,8,19,26 mod 27. The first is the 2-adic condition. If 3 divides m there is no condition at 3; otherwise the excluded valuation is v₃(m²−19)=2. Checking the six lifts of ±1 mod 9 gives the four listed classes. There are no other finite-prime obstructions.

**Minimal repair for every m≥4.** Keep the four companions averaging m and choose the three reserved indices m−s,m+d,m+s. Set d=0 if 4|m and d=2 otherwise; choose s from {1,3}. The reserved indices are positive and distinct. This corrects the total index to 7m+d. The required G is
```
H_s = m(m²−7−12s²)/6 − [O(m+d)−O(m)]/2.
```
The right side is an even integer: the numerator 5m³ minus the seven-term baseline before dividing by 2 is 0 modulo 4 by the intrinsic identity. Thus it is in the FCC image at 2. At 3 with m a unit, H₃−H₁=−16m is a unit, so at least one choice of s makes H_s a unit and therefore soluble. When 3 divides m both are locally soluble at 3. All remaining primes are automatic. This proves that the least absolute total-index displacement from 7m permitting a solution at every finite prime is exactly 0 or 2 as asserted, with an explicit single chart that realizes the repair.

This does not assert that all these local solutions are global integer representations. It separates a genuine total-index invariant from a removable chart-specific restriction, just as the [tetrahedral unit shift](https://github.com/eliottcassidy2000/math/blob/16cc5a42ee232b610388d19b2aa22ee5420da546/research/shannon-pollock-unit-singleton-repairs-pinned-cube.md) separates the fixed-singleton restriction from the total index.
